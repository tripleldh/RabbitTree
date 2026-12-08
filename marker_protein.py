"""Translate the codon-phased 31-marker DNA alignment into amino acids.

Codons are the profile columns whose reference CDS phase is 1, 2, 3 in a row
(`phase_mask.npy` marks reliable phase 1 and 2 columns, so a codon starts where
the mask reads True, True, False). A codon with a gap, an ambiguity code or a
stop is written as '-'. No tree, taxonomy or target score is consulted.
"""
import argparse
import json
from pathlib import Path

import numpy as np

AMINO = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'  # TCAG order


def codon_table():
    table = np.full(65, ord('-'), dtype=np.uint8)
    order = {'T': 0, 'C': 1, 'A': 2, 'G': 3}
    for i, a in enumerate('ACGT'):
        for j, b in enumerate('ACGT'):
            for k, c in enumerate('ACGT'):
                amino = AMINO[16 * order[a] + 4 * order[b] + order[c]]
                table[16 * i + 4 * j + k] = ord('-' if amino == '*' else amino)
    return table


def read_rows(path):
    names, rows = [], []
    with open(path) as stream:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line[0] == '>':
                names.append(line[1:].split()[0])
                rows.append([])
            else:
                rows[-1].append(line)
    return names, [''.join(parts) for parts in rows]


def translate(markers, phase_mask, output):
    """Write the protein alignment; returns a small summary dictionary."""
    names, rows = read_rows(markers)
    mask = np.load(phase_mask)
    if len(set(map(len, rows))) != 1 or len(rows[0]) != mask.size:
        raise ValueError('Marker alignment and phase mask have different column counts')
    text = np.frombuffer(''.join(rows).upper().encode(), dtype=np.uint8).reshape(len(names), -1)
    code = np.full(256, 4, dtype=np.uint8)
    for i, c in enumerate(b'ACGT'):
        code[c] = i
    start = np.flatnonzero(mask[:-2] & mask[1:-1] & ~mask[2:])
    if not start.size:
        raise ValueError('The phase mask contains no complete codon')
    first, second, third = code[text[:, start]], code[text[:, start + 1]], code[text[:, start + 2]]
    index = np.where((first < 4) & (second < 4) & (third < 4),
                     16 * first.astype(np.int64) + 4 * second + third, 64)
    protein = codon_table()[index]
    with open(output, 'w') as stream:
        for name, row in zip(names, protein):
            stream.write('>' + name + '\n' + row.tobytes().decode() + '\n')
    return dict(taxa=len(names), codons=int(start.size), missing_fraction=float((protein == ord('-')).mean()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--markers', type=Path, required=True, help='pipeline/markers.fna')
    p.add_argument('--phase-mask', type=Path, required=True, help='pipeline/phase_mask.npy')
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    print(json.dumps(translate(args.markers, args.phase_mask, args.output)))


if __name__ == '__main__':
    main()
