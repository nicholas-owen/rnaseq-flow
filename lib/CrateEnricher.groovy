import groovy.json.JsonOutput
import groovy.json.JsonSlurper

import java.security.MessageDigest

/**
 * Completes the Workflow Run RO-Crate that nf-prov writes, from the run
 * manifest and the published files.
 *
 * Why this exists, and why it is Groovy in lib/ rather than a script the user
 * runs:
 *
 * nf-prov writes ro-crate-metadata.json roughly 1.6 seconds AFTER the entry
 * workflow's onComplete: handler returns, measured on a clean run, so no
 * Nextflow hook ever sees the file. The only thing that runs later than every
 * hook is a JVM shutdown hook, which main.nf registers from onComplete:. That
 * hook calls enrich() here.
 *
 * It is Groovy rather than Python because the host running Nextflow is only
 * guaranteed to have Java. Every tool the pipeline uses lives in a container;
 * adding a python3 dependency on the launching machine to finish a metadata
 * file would be a poor trade.
 *
 * What it adds, none of which nf-prov can express:
 *
 *   - sha256, contentSize and dateModified on every published file. The plugin
 *     records none, leaving a crate that names files a reader cannot verify.
 *   - hasPart on directory-valued outputs (deseq2_output and friends), which
 *     the plugin leaves as a bare name, so the result tables are described.
 *   - every contributor as a Person behind Role entities carrying CRediT URIs.
 *     The plugin's config holds one agent and no roles.
 *   - the project as a ResearchProject with its RAiD, the funder, the grant and
 *     the rights holder.
 *
 * Two term choices the RO-Crate 1.1 context forces. It has no checksum term and
 * schema.org has no checksum property, so @context is extended with one
 * pointing at SPDX; the alternative, a PropertyValue entity per file, costs
 * several hundred entities to say the same thing. `rightsHolder` is not in the
 * context either, so `copyrightHolder` is used.
 *
 * Idempotent: a second pass over an already-enriched crate changes nothing.
 */
class CrateEnricher {

    static final String SPDX_CHECKSUM = 'http://spdx.org/rdf/terms#checksumValue'
    static final String CREDIT = 'https://credit.niso.org/contributor-roles/'
    static final String CRATE = 'ro-crate-metadata.json'
    /** Where the workflow files nf-prov drops at the crate root are moved to. */
    static final String WORKFLOW_DIR = '.crate'

    /**
     * @return a one-line summary for the console, or null when there was no
     *         crate to enrich (the plugin disabled, or it failed to write one).
     */
    static String enrich(String outdir, String manifestPath, Map params = [:]) {
        def crateFile = new File(outdir, CRATE)
        if (!crateFile.exists()) return null

        def doc = new JsonSlurper().parse(crateFile)
        // A missing manifest costs the licence, the DOI, the contributors and
        // the project, which all come from it. Everything structural -- the
        // checksums, the workflow files moved into .crate/, the input
        // references, the expanded result folders -- needs only the crate and
        // the params, so it still happens. Returning null here instead, which
        // is what this did until 2026-11-16, meant a run with no manifest
        // published nf-prov's raw crate and said nothing about it.
        def manifestFile = new File(manifestPath)
        def manifest = manifestFile.exists() ? new JsonSlurper().parse(manifestFile) : [:]
        def graph = doc['@graph']
        // Before the index below, which keeps one entry per @id and would
        // otherwise leave a duplicate's twin untouched by every pass here.
        def dupFirst = mergeDuplicates(doc, graph)
        def byId = [:]
        graph.each { e -> byId[e['@id']] = e }

        extendContext(doc, 'sha256', SPDX_CHECKSUM)

        def root = byId['./']
        def attribution = manifest['attribution'] ?: [:]
        if (root != null) {
            // Ensure the CRediT vocabulary itself is described, since the role
            // terms added below point at it.
            def set = entity(graph, byId, CREDIT, 'DefinedTermSet')
            set['name'] = 'CRediT, Contributor Roles Taxonomy (ANSI/NISO Z39.104-2022)'
        }
        normaliseLocalPaths(doc, graph, byId, outdir)

        if (root != null) {
            // Licence and citation come from the manifest so the crate has one
            // source rather than repeating them in the plugin's own config.
            if (attribution['license'])
                root['license'] = 'https://spdx.org/licenses/' + attribution['license']
            if (attribution['doi'])
                root['identifier'] = 'https://doi.org/' + attribution['doi']
        }

        def freed = externaliseInputs(doc, graph, byId, outdir, params)
        int moved = relocateWorkflowFiles(doc, graph, byId, outdir, WORKFLOW_DIR)
        int hashed = addIntegrity(graph, outdir)
        def expanded = expandDirectories(graph, byId, outdir)
        int people = addPeople(graph, byId, root, attribution)
        boolean project = addProject(graph, byId, root, manifest['project'])

        // Again, because rewriteId() rewrites any @id in the document, so a
        // pass above can give two entities the same id, or put the same
        // reference in one list twice.
        def dupLast = mergeDuplicates(doc, graph)
        int dupMerged = dupFirst[0] + dupLast[0]
        int dupRefs = dupFirst[1] + dupLast[1]
        int dupConflicts = dupFirst[2] + dupLast[2]

        crateFile.setText(JsonOutput.prettyPrint(JsonOutput.toJson(doc)) + '\n', 'UTF-8')

        return "RO-Crate: ${graph.size()} entities, ${hashed} files hashed, " +
               "${expanded[0]} result folders expanded (${expanded[1]} files), " +
               "${people} contributor(s)${project ? ', project' : ''}" +
               (freed[0] ? ", ${freed[0]} input copies removed (${mib(freed[1])})" : '') +
               (moved ? ", ${moved} workflow files moved to ${WORKFLOW_DIR}/" : '') +
               (dupMerged ? ", ${dupMerged} duplicate entities merged" : '') +
               (dupRefs ? ", ${dupRefs} repeated references dropped" : '') +
               (dupConflicts ? ", ${dupConflicts} property conflicts kept as the first value" : '')
    }

    // ---- crate helpers -----------------------------------------------------

    private static void extendContext(doc, String term, String uri) {
        def ctx = doc['@context']
        if (ctx instanceof String) ctx = [ctx]
        def extra = ctx.find { it instanceof Map }
        if (extra == null) {
            extra = [:]
            ctx << extra
        }
        extra[term] = uri
        doc['@context'] = ctx
    }

    private static Map entity(graph, Map byId, String id, String type) {
        def e = byId[id]
        if (e == null) {
            e = ['@id': id]
            if (type) e['@type'] = type
            graph << e
            byId[id] = e
        }
        else if (type && !e.containsKey('@type')) {
            e['@type'] = type
        }
        return e
    }

    /** Add a reference without duplicating it, keeping a single value scalar. */
    private static void link(Map entity, String prop, String targetId) {
        def ref = ['@id': targetId]
        def cur = entity[prop]
        if (cur == null) {
            entity[prop] = ref
        }
        else if (cur instanceof Map) {
            if (cur['@id'] != targetId) entity[prop] = [cur, ref]
        }
        else if (cur instanceof List) {
            if (!cur.any { it instanceof Map && it['@id'] == targetId }) cur << ref
        }
    }

    private static void unlink(Map entity, String prop, String targetId) {
        def cur = entity[prop]
        if (cur instanceof Map && cur['@id'] == targetId) {
            entity.remove(prop)
        }
        else if (cur instanceof List) {
            def kept = cur.findAll { !(it instanceof Map && it['@id'] == targetId) }
            if (kept.size() == 1) entity[prop] = kept[0]
            else if (kept) entity[prop] = kept
            else entity.remove(prop)
        }
    }

    private static boolean isLocal(String id) {
        return !(id.startsWith('http://') || id.startsWith('https://')
                 || id.startsWith('file:') || id.startsWith('#'))
    }

    private static List typesOf(e) {
        def t = e['@type']
        return (t instanceof List) ? t : [t]
    }

    /**
     * One entity per @id, and one reference per list.
     *
     * A file that is both a parameter and an input of a step is listed twice by
     * nf-prov: once carrying its name, once carrying "Input file specified by
     * params.<name>". RO-Crate allows one entity per @id, so a strict reader
     * may refuse the crate or drop one of the two. Measured on the yeast
     * cohort, where the samplesheet, the GTF and the transcript FASTA were each
     * listed twice, and each referenced twice from the root's hasPart and from
     * the run's CreateAction.
     *
     * It also matters inside this class. enrich() indexes the graph by @id, and
     * the later entry wins, so with a duplicate present every pass after it
     * edited one of the pair and left the other as nf-prov wrote it, with no
     * checksum and no externalisation.
     *
     * Properties merge into the first entry, which keeps its place in the
     * graph. Where both carry one property with different values the first
     * wins, except @type, where the two are combined. Those are counted rather
     * than passed over in silence: a conflict means an assumption here is
     * wrong, and the count is reported with the rest of the summary.
     *
     * Returns [entities merged, lists that lost a repeated reference,
     * property conflicts].
     */
    private static List mergeDuplicates(doc, List graph) {
        def seen = [:]
        def kept = []
        int merged = 0
        int conflicts = 0
        graph.each { e ->
            def id = e['@id']
            def first = seen[id]
            if (first == null) {
                seen[id] = e
                kept << e
                return
            }
            merged++
            e.each { k, v ->
                if (k == '@id') return
                if (!first.containsKey(k)) { first[k] = v; return }
                if (first[k] == v) return
                if (k == '@type') { first[k] = (typesOf(first) + typesOf(e)).unique(); return }
                conflicts++
            }
        }
        if (merged) {
            graph.clear()
            graph.addAll(kept)
        }
        return [merged, dedupeReferences(doc), conflicts]
    }

    /**
     * Drop repeated references from every list in the document, keeping the
     * first of each and the order of the rest.
     *
     * Only lists whose every member is a bare {"@id": "..."} are touched, which
     * is what a reference list looks like. A list of values, or of entities
     * written inline, is left alone.
     *
     * Returns how many lists changed.
     */
    private static int dedupeReferences(node) {
        int trimmed = 0
        if (node instanceof Map) {
            node.each { k, v -> trimmed += dedupeReferences(v) }
        }
        else if (node instanceof List) {
            boolean allRefs = !node.isEmpty() &&
                              node.every { it instanceof Map && it.size() == 1 && it['@id'] != null }
            if (allRefs) {
                def ids = new LinkedHashSet()
                def out = []
                node.each { r -> if (ids.add(r['@id'])) out << r }
                if (out.size() != node.size()) {
                    node.clear()
                    node.addAll(out)
                    trimmed++
                }
            }
            else {
                node.each { trimmed += dedupeReferences(it) }
            }
        }
        return trimmed
    }

    /**
     * Fix entity ids recorded relative to the launch directory rather than to
     * the crate root.
     *
     * nf-prov records files it writes through storeDir with a path that
     * includes the output directory, so a crate rooted at results_star refers
     * to "results_star/pipeline_info/run_manifest.json". From inside the crate
     * that path does not exist, and the entity dangles. Observed for the run
     * manifest; this corrects any entity with the same shape.
     */
    private static void normaliseLocalPaths(doc, graph, Map byId, String outdir) {
        String prefix = new File(outdir).name + '/'
        graph.toList().each { e ->
            String id = e['@id']
            if (!(id instanceof String) || !isLocal(id)) return
            if (!id.startsWith(prefix)) return
            if (new File(outdir, id).exists()) return
            String fixed = id.substring(prefix.length())
            if (!new File(outdir, fixed).exists()) return
            rewriteId(doc, id, fixed)
            byId.remove(id)
            byId[fixed] = e
        }
    }

    // ---- input copies ------------------------------------------------------

    /**
     * Point each copied input at the file it was copied from, and delete the
     * copy.
     *
     * nf-prov copies every file-valued parameter into the crate directory. No
     * specification asks for it: RO-Crate 1.1 allows a data entity to be an
     * external reference, and the Workflow Run Crate profile requires nothing
     * about inputs being present. Only the Workflow RO-Crate profile mandates
     * anything, and only for the main workflow ("The Crate MUST contain a data
     * entity ... as the Main Workflow"), which is why main.nf is left alone
     * here along with the other workflow files.
     *
     * The plugin already treats directory-valued inputs this way: the aligner
     * index appears as an absolute file: URI and is not copied. This does the
     * same for the file-valued ones, which is where the cost is. A human GTF is
     * tens of megabytes duplicated into every results directory.
     *
     * Conservative by construction. A copy is removed only when the crate says
     * it is an input, the parameter it names resolves to a file that still
     * exists, and that file is outside the output directory. Anything else is
     * left exactly as it is.
     */
    private static List externaliseInputs(doc, graph, Map byId, String outdir, Map params) {
        if (!params) return [0, 0L]
        def outRoot = new File(outdir).canonicalFile
        int removed = 0
        long bytes = 0L

        graph.toList().each { e ->
            String id = e['@id']
            if (!(id instanceof String) || !isLocal(id)) return
            if (!typesOf(e).contains('File')) return

            // nf-prov labels these "Input file specified by params.<name>",
            // which names the parameter holding the original path.
            def m = (e['description'] ?: '') =~ /^Input file specified by params\.([A-Za-z0-9_]+)/
            if (!m) return
            def source = params[m[0][1]]
            if (!source) return

            def src = new File(source.toString())
            if (!src.isAbsolute()) src = new File(System.getProperty('user.dir'), source.toString())
            src = src.canonicalFile
            if (!src.isFile()) return
            if (src.path.startsWith(outRoot.path + File.separator)) return

            def copy = new File(outdir, id)
            String newId = 'file://' + src.path
            rewriteId(doc, id, newId)
            byId.remove(id)
            byId[newId] = e

            if (copy.isFile() && copy.canonicalFile != src) {
                bytes += copy.length()
                if (copy.delete()) removed++
            }
        }
        return [removed, bytes]
    }

    /**
     * Move the workflow files nf-prov drops at the crate root into a subfolder,
     * so the results directory is results rather than results plus a copy of
     * the pipeline.
     *
     * The folder is dot-prefixed, so it stays out of the way of anyone reading
     * the results. It is still ordinary crate content: cp -r, rsync and tar all
     * carry it, and ro-crate-metadata.json at the root is the entry point, so
     * nothing has to find the folder by listing.
     *
     * ro-crate-metadata.json cannot come with them: RO-Crate 1.1 requires it to
     * carry that exact name at the root of the crate, and the crate root has to
     * remain the output directory or every result file would sit outside the
     * crate and could not be a relative data entity. So the root keeps one
     * file instead of five.
     *
     * Moving the workflow itself is allowed. Workflow RO-Crate 1.0 requires the
     * crate to *contain* the main workflow and `mainEntity` to point at it; it
     * says nothing about where in the crate it lives.
     *
     * Runs after externaliseInputs(), so by this point the only local file
     * entities left at the root are the workflow files. Anything a task
     * produced is excluded regardless, as a guard.
     */
    private static int relocateWorkflowFiles(doc, graph, Map byId, String outdir, String subdir) {
        def produced = [] as Set
        graph.each { e ->
            if (e['@type'] != 'CreateAction') return
            def results = e['result']
            if (results instanceof Map) results = [results]
            (results ?: []).each { r -> if (r instanceof Map) produced << r['@id'] }
        }

        int moved = 0
        graph.toList().each { e ->
            String id = e['@id']
            if (!(id instanceof String) || !isLocal(id)) return
            if (!typesOf(e).contains('File')) return
            if (id.contains('/') || id == CRATE) return
            if (produced.contains(id)) return

            def src = new File(outdir, id)
            if (!src.isFile()) return
            def destDir = new File(outdir, subdir)
            destDir.mkdirs()
            def dest = new File(destDir, id)
            if (!src.renameTo(dest)) return

            String fixed = subdir + '/' + id
            rewriteId(doc, id, fixed)
            byId.remove(id)
            byId[fixed] = e
            moved++
        }
        return moved
    }

    /** Replace every occurrence of an @id, including references to it. */
    private static void rewriteId(node, String oldId, String newId) {
        if (node instanceof Map) {
            node.each { k, v ->
                if (v instanceof String && v == oldId && (k == '@id')) node[k] = newId
                else rewriteId(v, oldId, newId)
            }
        }
        else if (node instanceof List) {
            node.each { rewriteId(it, oldId, newId) }
        }
    }

    private static String mib(long bytes) {
        return bytes >= (1L << 20) ? String.format('%.1f MB', bytes / (1024.0 * 1024.0))
                                   : String.format('%d kB', (long) (bytes / 1024))
    }

    // ---- integrity ---------------------------------------------------------

    static String sha256(File f) {
        def md = MessageDigest.getInstance('SHA-256')
        f.withInputStream { ins ->
            byte[] buf = new byte[1 << 20]
            int n
            while ((n = ins.read(buf)) != -1) md.update(buf, 0, n)
        }
        return md.digest().encodeHex().toString()
    }

    private static void integrity(Map e, File f) {
        e['sha256'] = sha256(f)
        e['contentSize'] = String.valueOf(f.length())
        e['dateModified'] = new Date(f.lastModified())
            .format("yyyy-MM-dd'T'HH:mm:ss'Z'", TimeZone.getTimeZone('UTC'))
    }

    private static int addIntegrity(graph, String outdir) {
        int n = 0
        graph.toList().each { e ->
            if (!typesOf(e).contains('File')) return
            String id = e['@id']
            if (!isLocal(id)) return
            def f = new File(outdir, id)
            if (f.isFile()) {
                integrity(e, f)
                n++
            }
        }
        return n
    }

    /**
     * Directory-valued outputs arrive as a Dataset carrying only a name, so the
     * result tables inside them are undescribed. Give each one hasPart and a
     * File entity per file.
     */
    private static List expandDirectories(graph, Map byId, String outdir) {
        int dirs = 0, files = 0
        graph.toList().each { e ->
            if (e['@type'] != 'Dataset' || e['@id'] == './') return
            String id = e['@id'].replaceAll('/$', '')
            if (!isLocal(id)) return
            def dir = new File(outdir, id)
            if (!dir.isDirectory()) return

            def parts = []
            dir.eachFileRecurse { f ->
                if (!f.isFile()) return
                String rel = new File(outdir).toPath().relativize(f.toPath())
                    .toString().replace('\\', '/')
                def child = entity(graph, byId, rel, 'File')
                if (!child.containsKey('name')) child['name'] = f.name
                integrity(child, f)
                parts << ['@id': rel]
                files++
            }
            if (parts) {
                e['hasPart'] = parts.sort { it['@id'] }
                dirs++
            }
        }
        return [dirs, files]
    }

    // ---- credit ------------------------------------------------------------

    /**
     * Contributors as Person entities behind Role entities carrying CRediT
     * URIs. The Role indirection is the schema.org pattern: the property points
     * at a Role, which repeats the property to reach the Person. It attaches a
     * role without inventing a vocabulary, and the CRediT URI is what makes it
     * machine-readable rather than a label.
     */
    private static int addPeople(graph, Map byId, Map root, Map attribution) {
        if (root == null) return 0
        int n = 0
        def contributors = attribution['contributors'] ?: []
        contributors.eachWithIndex { c, i ->
            String name = c['name']
            if (!name) return
            // Someone recorded only because they happened to be the login gets
            // an entity so the run is attributable, but no roles.
            String pid = c['orcid'] ?: "#contributor-${i + 1}"
            def person = entity(graph, byId, pid, 'Person')
            person['name'] = name
            n++

            String aff = c['affiliation']
            if (aff?.startsWith('https://ror.org/')) {
                def org = entity(graph, byId, aff, 'Organization')
                if (!org.containsKey('name')) org['name'] = aff
                link(person, 'affiliation', aff)
            }

            if (c['facility']) {
                String fid = (aff ?: '#facility') + '#' +
                             c['facility'].toLowerCase().replace(' ', '-')
                def fac = entity(graph, byId, fid, 'Organization')
                fac['name'] = c['facility']
                if (c['facility_id']) fac['identifier'] = c['facility_id']
                if (aff?.startsWith('https://ror.org/'))
                    link(fac, 'parentOrganization', aff)
                link(person, 'memberOf', fid)
            }

            def tokens = c['role_tokens'] ?: []
            if (!tokens) {
                link(root, 'author', pid)
                return
            }
            // nf-prov's own agent is already a direct author. Leaving it there
            // once the person has Roles makes root.author a mix of Person and
            // Role, which a consumer expecting authors has to pick apart. The
            // Role reaches the Person anyway.
            unlink(root, 'author', pid)
            tokens.each { tok ->
                String rid = "#role-${i + 1}-${tok}"
                String termId = CREDIT + tok + '/'
                def role = entity(graph, byId, rid, 'Role')
                role['roleName'] = ['@id': termId]
                role['name'] = tok.replace('-', ' ')
                link(role, 'author', pid)
                link(root, 'author', rid)
                // Describe the role itself, so the crate does not reference a
                // URI it says nothing about. RO-Crate expects a referenced
                // contextual entity to be described in the crate.
                def term = entity(graph, byId, termId, 'DefinedTerm')
                term['name'] = tok.replace('-', ' ')
                term['termCode'] = tok
                term['inDefinedTermSet'] = ['@id': CREDIT]
            }
        }
        return n
    }

    private static boolean addProject(graph, Map byId, Map root, Map project) {
        if (root == null || !project) return false
        String pid = project['raid'] ?: '#project'
        def proj = entity(graph, byId, pid, 'ResearchProject')
        if (project['name']) proj['name'] = project['name']
        if (project['raid']) proj['identifier'] = project['raid']
        // The project is the organisation on whose behalf the work was done,
        // which is what sourceOrganization means. ResearchProject is an
        // Organization subtype, so the reference is type-correct.
        link(root, 'sourceOrganization', pid)

        def funder = project['funder'] ?: [:]
        if (funder['ror'] || funder['name']) {
            String fid = funder['ror'] ?: '#funder'
            def f = entity(graph, byId, fid, 'Organization')
            if (funder['name']) f['name'] = funder['name']
            // RO-Crate's guidance puts the funder on the root as well as on the
            // project, so a reader need not traverse to find it.
            link(root, 'funder', fid)
            link(proj, 'funder', fid)
            if (project['grant']) {
                String gid = '#grant-' + project['grant'].replace('/', '-')
                def g = entity(graph, byId, gid, 'Grant')
                g['identifier'] = project['grant']
                link(g, 'funder', fid)
                link(proj, 'funding', gid)
            }
        }

        def holder = project['rights_holder'] ?: [:]
        String hid = holder['orcid'] ?: holder['ror']
        if (hid) {
            def h = entity(graph, byId, hid, holder['orcid'] ? 'Person' : 'Organization')
            if (holder['name']) h['name'] = holder['name']
            link(root, 'copyrightHolder', hid)
        }
        else if (holder['name']) {
            def h = entity(graph, byId, '#rights-holder', 'Organization')
            h['name'] = holder['name']
            link(root, 'copyrightHolder', '#rights-holder')
        }
        return true
    }
}
