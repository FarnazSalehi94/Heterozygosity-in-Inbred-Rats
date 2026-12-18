#!/usr/bin/env python3
"""Project reference BED windows onto aligned blocks of an assembly-to-reference chain."""
import argparse
from collections import defaultdict


def project(windows, chain):
    anchors = defaultdict(list)
    with open(windows) as f:
        for line in f:
            chrom, start, end = line.split()[:3]
            anchors[chrom].append((int(start), int(end)))
    with open(chain) as f:
        for line in f:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == 'chain':
                _, _, target, _, target_strand, t, _, query, size, strand, q, _, _ = fields
                if target_strand != '+' or strand not in ('+', '-'):
                    raise ValueError(f'Unexpected chain strand: {line}')
                t, q, size = int(t), int(q), int(size)
                local = anchors.get(query, ())
                continue
            if not local:
                continue
            width = int(fields[0])
            qlo, qhi = (q, q + width) if strand == '+' else (size - q - width, size - q)
            for a, b in local:
                lo, hi = max(qlo, a), min(qhi, b)
                if lo < hi:
                    start, end = (lo - qlo, hi - qlo) if strand == '+' else (qhi - hi, qhi - lo)
                    yield target, t + start, t + end
            if len(fields) == 3:
                t += width + int(fields[1])
                q += width + int(fields[2])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('windows')
    parser.add_argument('chain')
    args = parser.parse_args()
    for row in project(args.windows, args.chain):
        print(*row, sep='\t')
