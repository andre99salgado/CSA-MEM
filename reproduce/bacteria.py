#!/usr/bin/env python3
"""
Rotates 35 complete chromosomes of Escherichia coli from GenBank (176 million base pairs), with the automatic start and with the start of the
gene dnaA, which is the usual one in bacteria, and compares the results with the annotated positions of this gene.

Example:
    python3 bacteria.py            (around 3 minutes, plus the time to download 230 MB)
"""

import argparse
import os

from common import RESULTS, Rotation, download_from_genbank, download_genomes, read_accessions, read_features, show_table, write_fasta


def main():
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    name = 'escherichia_coli'
    accessions = read_accessions(name)
    download_from_genbank(accessions, 'fasta', 5)
    tables = download_from_genbank(accessions, 'ft', 5)
    genomes = download_genomes(name)
    os.makedirs(RESULTS, exist_ok=True)
    base = os.path.join(RESULTS, name)
    write_fasta(base + '.fasta', genomes)

    places = []  # start and strand of dnaA in each genome
    for accession in accessions:
        features = [feature for feature in read_features(tables[accession]) if feature.gene == 'dnaA' and feature.kind in ('gene', 'CDS')]
        places.append((features[0].start, features[0].strand) if features else None)

    rows = []
    for title, options in [('automatic', ()), ('dnaA', ('-s', 'dnaA'))]:
        rotation = Rotation(base + '.fasta', '%s.starts-at-%s.fasta' % (base, title), options)
        num_right = sum(place == (position, strand) for place, position, strand in zip(places, rotation.starts, rotation.strands))
        num_annotated = len(places) - places.count(None)
        rows.append([title, len(genomes), sum(len(letters) for _, letters in genomes), rotation.is_uncertain.count(True),
                     '%d of %d' % (num_right, num_annotated) if options else '-', rotation.time, rotation.memory])
    show_table('Chromosomes of Escherichia coli', ['Start', 'Genomes', 'Base pairs', 'Marked (?)', 'At the annotated start of dnaA', 'Time (s)', 'Memory (MB)'],
               rows, 'bacteria.tsv')


if __name__ == '__main__':
    main()
