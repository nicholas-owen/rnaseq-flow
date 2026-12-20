#!/usr/bin/env python3

import sys
import gzip
import hashlib

# Transcripts used for the gene body coverage curve. geneBody_coverage.py walks
# one transcript at a time: on the 646,577 in human Ensembl 116 it managed 33,700
# in 35 minutes, which puts one sample at 11 hours or more. An annotation up to
# GENEBODY_ALL transcripts is used whole; a larger one is cut to GENEBODY_SAMPLE.
GENEBODY_ALL = 10000
GENEBODY_SAMPLE = 5000

def _open(path):
    """Open a GTF transparently, whether or not it is gzip-compressed."""
    with open(path, 'rb') as probe:
        is_gz = probe.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if is_gz else open(path, 'r')

def parse_gtf(gtf_file):
    transcripts = {}
    with _open(gtf_file) as f:
        for line in f:
            if line.startswith('#'): continue
            parts = line.strip().split('\t')
            if len(parts) < 9: continue
            if parts[2] != 'exon': continue
            
            chrom = parts[0]
            start = int(parts[3]) - 1 # 0-based
            end = int(parts[4])
            strand = parts[6]
            
            attributes = parts[8]
            attr_dict = {}
            for attr in attributes.split(';'):
                if not attr.strip(): continue
                key_val = attr.strip().split(' ')
                if len(key_val) >= 2:
                    key = key_val[0]
                    val = key_val[1].strip('"')
                    attr_dict[key] = val
            
            tid = attr_dict.get('transcript_id')
            gid = attr_dict.get('gene_id')
            
            if tid:
                if tid not in transcripts:
                    transcripts[tid] = {
                        'chrom': chrom,
                        'strand': strand,
                        'exons': [],
                        'test_gene_id': gid,
                        # Ensembl writes gene_biotype, GENCODE gene_type.
                        'biotype': attr_dict.get('gene_biotype') or attr_dict.get('gene_type'),
                        # Looked up in the raw text: a line carries several tag
                        # entries and attr_dict keeps only the last.
                        'canonical': '"Ensembl_canonical"' in attributes
                    }
                transcripts[tid]['exons'].append((start, end))

    return transcripts

def genebody_subset(transcripts):
    """The transcripts for the gene body coverage curve, in the order given.

    One per gene: the Ensembl canonical transcript, or the longest where the GTF
    does not mark one, as Ensembl 102 does not. Protein-coding genes only, when
    the GTF names any. Genes are then ranked by a hash of their id, so every
    sample and every run uses the same set, whatever order the GTF is in.
    """
    if len(transcripts) <= GENEBODY_ALL:
        return transcripts

    coding = any(t['biotype'] == 'protein_coding' for t in transcripts.values())
    best = {}
    for tid, info in transcripts.items():
        if coding and info['biotype'] != 'protein_coding':
            continue
        gene = info['test_gene_id'] or tid
        rank = (info['canonical'], sum(end - start for start, end in info['exons']))
        if gene not in best or rank > best[gene][0]:
            best[gene] = (rank, tid)

    genes = sorted(best, key=lambda g: hashlib.md5(g.encode()).hexdigest())
    keep = {best[g][1] for g in genes[:GENEBODY_SAMPLE]}
    return {tid: info for tid, info in transcripts.items() if tid in keep}

def write_bed12(transcripts, out=sys.stdout):
    for tid, info in transcripts.items():
        chrom = info['chrom']
        strand = info['strand']
        exons = sorted(info['exons'])
        
        if not exons: continue
        
        tx_start = exons[0][0]
        tx_end = exons[-1][1]
        
        block_count = len(exons)
        block_sizes = []
        block_starts = []
        
        for start, end in exons:
            block_sizes.append(str(end - start))
            block_starts.append(str(start - tx_start))
            
        print(f"{chrom}\t{tx_start}\t{tx_end}\t{tid}\t0\t{strand}\t{tx_start}\t{tx_end}\t0\t{block_count}\t{','.join(block_sizes)},\t{','.join(block_starts)},", file=out)

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: gtf2bed12.py <gtf_file> [genebody_bed]")
        sys.exit(1)
        
    data = parse_gtf(sys.argv[1])
    write_bed12(data)
    if len(sys.argv) > 2:
        with open(sys.argv[2], 'w') as out:
            write_bed12(genebody_subset(data), out)
