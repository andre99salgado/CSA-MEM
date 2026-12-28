#!/usr/bin/env python3
"""
Aligns the data sets of the thesis before and after using CSA-MEM, and also after cutting all the sequences at random places.

Examples:
    python3 thesis_datasets.py                                     (with MAFFT, around 10 minutes)
    python3 thesis_datasets.py --aligner clustalw                  (with ClustalW, as in the thesis, around 20 minutes)
    python3 thesis_datasets.py --aligner clustalw --random 0 viruses Mammals
"""

import argparse
import os
import random
import re
from concurrent.futures import ThreadPoolExecutor

from common import (REPOSITORY, RESULTS, Execution, Rotation, cut_at_random_places, find_program, get_alignment_statistics,
                    read_fasta, show_table, write_fasta)

DATASETS = ['Primates', 'Mammals', 'Set3', 'viruses']


def align(aligner, filename):
    """Returns the score (only for ClustalW), the number of columns, the mean identity and the number of conserved columns"""
    base = os.path.splitext(filename)[0] + '.' + aligner
    if aligner == 'mafft':
        Execution([find_program('mafft'), '--thread', '1', '--quiet', '--nuc', filename], base + '.fasta')
        score = 0
    else:
        execution = Execution([find_program('clustalw2', 'clustalw'), '-INFILE=' + filename, '-ALIGN', '-TYPE=DNA', '-OUTPUT=FASTA',
                               '-OUTFILE=' + base + '.fasta', '-NEWTREE=' + base + '.dnd'])
        score = int(re.findall(r'Alignment Score (-?\d+)', execution.output)[-1])
    return (score,) + get_alignment_statistics(base + '.fasta')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('datasets', nargs='*', metavar='dataset', help='one or more of: %s (default: all)' % ', '.join(DATASETS))
    parser.add_argument('--aligner', choices=['mafft', 'clustalw'], default='mafft', help='default: mafft')
    parser.add_argument('--random', type=int, default=3, metavar='N', help='number of times that the sequences are cut at random places (default: 3)')
    parser.add_argument('--jobs', type=int, default=4, metavar='N', help='number of alignments at the same time; each one can use up to 3 GB (default: 4)')
    arguments = parser.parse_args()
    for name in arguments.datasets:
        if name not in DATASETS:
            parser.error('unknown data set "%s"' % name)

    os.makedirs(RESULTS, exist_ok=True)
    tasks = []
    for name in arguments.datasets or DATASETS:
        original = os.path.join(REPOSITORY, 'datasets', name + '.txt')
        base = os.path.join(RESULTS, name)
        sequences = [('s%02d' % i, letters) for i, (_, letters) in enumerate(read_fasta(original))]
        write_fasta(base + '.original.fasta', sequences)
        tasks.append((name, 'as downloaded', base + '.original.fasta'))
        Rotation(base + '.original.fasta', base + '.csa-mem.fasta')
        tasks.append((name, 'after CSA-MEM', base + '.csa-mem.fasta'))
        for seed in range(1, arguments.random + 1):
            filename = '%s.random%d.fasta' % (base, seed)
            write_fasta(filename, cut_at_random_places(sequences, random.Random(seed)))
            tasks.append((name, 'random starts', filename))
            Rotation(filename, base + '.random.csa-mem.fasta')  # the result must always be the same, wherever the sequences are cut
            if read_fasta(base + '.random.csa-mem.fasta') != read_fasta(base + '.csa-mem.fasta'):
                print('WARNING: csa-mem gave a different result for <%s>' % filename)

    with ThreadPoolExecutor(arguments.jobs) as executor:
        results = list(executor.map(lambda task: align(arguments.aligner, task[2]), tasks))
    groups = {}
    for (name, version, _), result in zip(tasks, results):
        groups.setdefault((name, version), []).append(result)
    header = ['Data set', 'Version', 'Score', 'Columns', 'Identity (%)', 'Conserved columns']
    rows = []
    for (name, version), values in groups.items():
        score, columns, identity, conserved = [sum(value[i] for value in values) / len(values) for i in range(4)]
        if version == 'random starts':
            version += ' (average of %d)' % len(values)
        rows.append([name, version, round(score) if score else '-', round(columns), identity, round(conserved)])
    show_table('Alignments with %s' % arguments.aligner, header, rows, 'thesis_datasets_%s.tsv' % arguments.aligner)


if __name__ == '__main__':
    main()
