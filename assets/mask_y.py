#!/usr/bin/env python3
"""Mask the ends of a human Y chromosome that are shared with X.

X and Y carry the same sequence there (the pseudoautosomal regions), so a read fits
both and featureCounts drops it: CD99 and SLC25A6, for example, are counted as zero.
With Y masked, those reads count towards X. Ensembl did this itself up to release 109
and stopped at 110, which is why indexes built from recent releases lose those genes.

Only the GRCh38 Y is changed, recognised by its name and length. Positions do not
move, so the same GTF still applies. Everything else is copied as it is.

  mask_y.py GENOME[.gz] MASKED.fa RECORD.yml
"""
import gzip
import sys

NAMES = (b"Y", b"chrY", b"NC_000024.10", b"CM000686.2")
LENGTH = 57227415                                   # GRCh38, every patch
SHARED = [(10001, 2781479), (56887903, 57217415)]   # 1-based, both ends included


def mask(lines):
    """The lines of a Y chromosome, masked if need be, and what was done."""
    widths = {len(line.rstrip()) for line in lines[:-1]}
    seq = bytearray(b"".join(line.rstrip() for line in lines))
    if len(seq) != LENGTH:
        return lines, "not masked, because Y is not the GRCh38 one"
    # Every line but the last has to be the same length, or the width taken below
    # would rewrite the chromosome at the wrong one. Refusing beats returning a
    # genome that looks masked and is not.
    #
    # An empty set is the one-line case, where there is no line but the last and
    # so nothing to disagree. `> 1` rather than `!= 1` lets that through, and the
    # width falls back to the whole sequence, so a Y that arrived on one line
    # leaves on one line.
    if len(widths) > 1:
        return lines, "not masked, because the FASTA line width varies"
    if all(seq.count(b"N", a - 1, b) == b - a + 1 for a, b in SHARED):
        return lines, "already masked in the genome supplied"
    for a, b in SHARED:
        seq[a - 1:b] = b"N" * (b - a + 1)
    width = widths.pop() if widths else len(seq)
    return [bytes(seq[i:i + width]) + b"\n" for i in range(0, len(seq), width)], "masked"


def main():
    source, target, record = sys.argv[1:]
    with open(source, "rb") as fh:
        opener = gzip.open if fh.read(2) == b"\x1f\x8b" else open
    done, held = "no Y chromosome", None
    with opener(source, "rb") as fh, open(target, "wb") as out:
        for line in fh:
            if line[:1] == b">":
                if held is not None:
                    held, done = mask(held)
                    out.writelines(held)
                held = [] if line[1:].split()[0] in NAMES else None
                out.write(line)
            elif held is not None:
                held.append(line)
            else:
                out.write(line)
        if held is not None:
            held, done = mask(held)
            out.writelines(held)
    with open(record, "w") as out:
        out.write(f"y_shared_regions: {done}\n")
    print(f"Regions of Y shared with X: {done}")


if __name__ == "__main__":
    main()
