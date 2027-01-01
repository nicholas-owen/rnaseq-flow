process SALMON_INDEX {
    label 'process_medium'
    container 'quay.io/biocontainers/salmon:1.10.1--h7e5ed60_0'

    input:
    path genome_fasta
    path transcript_fasta

    output:
    path "salmon_index", emit: index
    path "versions.yml", emit: versions

    script:
    def args = task.ext.args ?: ''
    // Decoy-aware Salmon index: the genome sequence names become decoys.
    //
    // Each file gets the reader its own name calls for, and the gentrome is
    // written uncompressed. The two were previously joined with `cat` as they
    // came, which is only valid when both are gzipped or both are plain.
    // GFFREAD always gzips its transcriptome, so a plain --genome_fasta gave a
    // gzip member followed by text: a gzip reader takes the member and
    // discards the rest as trailing garbage, so the genome vanished from the
    // gentrome while decoys.txt still named every sequence in it.
    //
    // Uncompressed costs about 2.5 GB more scratch on a human build, against a
    // step that already needs far more than that, and it leaves one path
    // rather than two that have to agree.
    def genome_reader = genome_fasta.name.endsWith('.gz') ? 'zcat' : 'cat'
    def tx_reader     = transcript_fasta.name.endsWith('.gz') ? 'zcat' : 'cat'
    """
    mkdir salmon_index

    # The decoy list is the genome's sequence names.
    ${genome_reader} ${genome_fasta} | grep "^>" | cut -d " " -f 1 | sed 's/>//g' > decoys.txt

    # gentrome = transcriptome followed by genome, which is the order salmon
    # requires: the decoys come last.
    ${tx_reader} ${transcript_fasta} > gentrome.fa
    ${genome_reader} ${genome_fasta} >> gentrome.fa

    # Every decoy has to be in the gentrome. When it is not, salmon either
    # refuses the pair or builds an index with no decoys at all, and a
    # decoy-free index looks perfectly healthy while mapping reads that belong
    # to the genome onto transcripts. Checked here because nothing downstream
    # can see it.
    sort -u decoys.txt > decoys_sorted.txt
    grep "^>" gentrome.fa | cut -d " " -f 1 | sed 's/^>//' | sort -u > gentrome_names.txt
    missing=\$(comm -23 decoys_sorted.txt gentrome_names.txt | wc -l)
    if [ "\$missing" -gt 0 ]; then
        echo "[SALMON_INDEX] \$missing of \$(wc -l < decoys_sorted.txt) decoy sequences are missing" >&2
        echo "from the gentrome. The genome and the transcriptome did not both reach it." >&2
        comm -23 decoys_sorted.txt gentrome_names.txt | head -5 >&2
        exit 1
    fi

    salmon index \\
        -t gentrome.fa \\
        -d decoys.txt \\
        -p $task.cpus \\
        -i salmon_index \\
        $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        salmon: \$(salmon --version | sed -e "s/salmon //g")
    END_VERSIONS
    """

    stub:
    """
    mkdir salmon_index
    touch versions.yml
    """
}
