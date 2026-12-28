#!/usr/bin/env python3
"""
Rotates 10 sets of complete mitochondrial genomes from GenBank, and also all their 639 different genomes in a single file, and uses the positions
of their annotated genes, that CSA-MEM does not know, to check if all the genomes of each set were cut at the same place.

It also repeats it after cutting the genomes at random places and converting half of them to the opposite strand (the results must be equally
good) and, with the option --gene, checks if the start of a gene chosen by the user is right in all the genomes.

Examples:
    python3 mitochondrial_genomes.py                               (around 3 minutes, plus the time of the downloads)
    python3 mitochondrial_genomes.py --gene tRNA-Phe --gene COX1   (also checks these genes, around 80 seconds for each one)
    python3 mitochondrial_genomes.py --align sarcopterygii         (also aligns one set with MAFFT, which can take more than 20 minutes)
"""

import argparse
import os
import random
import re
import statistics

from common import (RESULTS, Execution, Rotation, cut_at_random_places, download_from_genbank, download_genomes, find_program,
                    get_alignment_statistics, read_accessions, read_features, reverse_complement, show_table, write_fasta)

DATASETS = ['suina', 'apes6', 'animals10', 'mammals22', 'hominoidea', 'haplorrhini', 'eutheria', 'mammalia', 'tetrapoda', 'sarcopterygii',
            'all_in_one']
INCLUDED_GENES = ['tRNA-Phe', 'COX1']  # the ones that CSA-MEM finds by their names, the others are taken from the first genome of each set
GENES = ['tRNA-Phe', '12S', '16S', 'ND1', 'ND2', 'COX1', 'COX2', 'ATP8', 'ATP6', 'COX3', 'ND3', 'ND4', 'ND5', 'ND6', 'CYTB']
MAX_CUT_DIFFERENCE = 150  # the sizes of the genes and of the spaces between them are not exactly the same in all the species
MAX_GENE_DIFFERENCE = 15  # in some species the genes start a few codons before or after


def get_standard_name(product):
    """The same gene has many different names in GenBank"""
    text = product.lower()
    trna = re.search(r'trna-([a-z]{3})', text)
    if trna:
        return 'tRNA-' + trna.group(1).capitalize()
    if re.search(r'16s|l-rrna|large subunit|rrnl|large ribosomal', text):
        return '16S'
    if re.search(r'12s|s-rrna|small subunit|rrns|small ribosomal', text):
        return '12S'
    if 'cytochrome b' in text or 'cob' in text or 'cytb' in text:
        return 'CYTB'
    if 'atp' in text:
        return 'ATP8' if '8' in text else 'ATP6'
    if 'nadh' in text or text.startswith('nd'):
        number = re.search(r'4l|\d', text)
        return 'ND' + number.group(0).upper() if number else product
    if 'oxidase' in text or re.match(r'co[xi]', text):
        numbers = re.findall(r'\b(iii|ii|i|1|2|3)\b', re.sub(r'(cox?)(\d|i+)', r'\1 \2', text))
        return 'COX' + {'i': '1', 'ii': '2', 'iii': '3'}.get(numbers[-1], numbers[-1]) if numbers else product
    return product


def read_genes(filename):
    """Returns a list with the name, start, strand and size of all the annotated genes"""
    return [(get_standard_name(feature.product), feature.start, feature.strand, abs(feature.end - feature.start) + 1)
            for feature in read_features(filename) if feature.kind in ('CDS', 'tRNA', 'rRNA') and feature.product]


def get_offset(position, strand, gene_start, size):
    """Distance from the new first position to the start of a gene (negative if the gene is behind), following the chosen strand of the genome"""
    offset = ((gene_start - position) * strand) % size
    return offset if offset <= size // 2 else offset - size


def count_same_place(genomes, genes, rotation):
    """Counts the genomes that have annotated genes, and the ones where these genes are in the usual strand and at the usual distances from the cut"""
    offsets = []
    for (_, letters), annotated, position, strand in zip(genomes, genes, rotation.starts, rotation.strands):
        places = {}
        for name, start, gene_strand, _ in annotated:
            if name in GENES:
                places.setdefault((name, gene_strand * strand), []).append(get_offset(position, strand, start, len(letters)))
        if places:
            offsets.append(places)
    usual = {}
    for key in set(key for places in offsets for key in places):
        values = [places[key][0] for places in offsets if key in places]
        if len(values) > len(offsets) / 2:
            usual[key] = statistics.median(values)
    num_right = 0
    for places in offsets:  # some species have some genes in other places, or larger spaces between them, so only two of the genes have to be right
        num_right += sum(any(abs(offset - usual[key]) <= MAX_CUT_DIFFERENCE for offset in places[key]) for key in places if key in usual) >= 2
    return '%d of %d' % (num_right, len(offsets))


def count_gene_starts(genomes, genes, rotation, gene):
    """Counts the genomes where this gene is annotated, and the ones where it starts at the new first position"""
    num_annotated, num_exact, num_close, num_unmarked = 0, 0, 0, 0
    for (_, letters), annotated, position, strand, is_uncertain in zip(genomes, genes, rotation.starts, rotation.strands, rotation.is_uncertain):
        offsets = [get_offset(position, strand, start, len(letters)) for name, start, gene_strand, _ in annotated if name == gene and gene_strand == strand]
        if not any(name == gene for name, _, _, _ in annotated):
            continue
        num_annotated += 1
        difference = min([abs(offset) for offset in offsets] or [len(letters)])
        if difference == 0:
            num_exact += 1
        elif difference <= MAX_GENE_DIFFERENCE:
            num_close += 1
        elif not is_uncertain:
            num_unmarked += 1
    return num_annotated, num_exact, num_close, num_annotated - num_exact - num_close, num_unmarked


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('datasets', nargs='*', metavar='set', help='one or more of: %s (by default, all of them)' % ', '.join(DATASETS))
    parser.add_argument('--gene', action='append', default=[], choices=GENES, metavar='GENE', help='also starts all the genomes at this gene: %s' % ', '.join(GENES))
    parser.add_argument('--align', action='append', default=[], choices=DATASETS, metavar='SET', help='aligns this set with MAFFT, before and after using csa-mem')
    parser.add_argument('--threads', type=int, default=4, help='number of threads of MAFFT (default: 4)')
    arguments = parser.parse_args()
    for name in arguments.datasets:
        if name not in DATASETS:
            parser.error('unknown set "%s"' % name)
    datasets = arguments.datasets or DATASETS

    accessions = list(dict.fromkeys(accession for name in datasets + arguments.align for accession in read_accessions(name)))
    download_from_genbank(accessions, 'fasta')
    tables = download_from_genbank(accessions, 'ft')
    os.makedirs(RESULTS, exist_ok=True)

    rows, gene_rows = [], []
    for name in datasets:
        genomes = download_genomes(name)
        genes = [read_genes(tables[accession]) for accession, _ in genomes]
        base = os.path.join(RESULTS, name)
        write_fasta(base + '.fasta', genomes)
        rotation = Rotation(base + '.fasta', base + '.csa-mem.fasta')
        same_place = count_same_place(genomes, genes, rotation)

        # The same genomes with other starts and strands (their genes are now at other positions)
        rng = random.Random(name)
        starts = [rng.randrange(len(letters)) for _, letters in genomes]
        flips = [rng.random() < 0.5 for _ in genomes]
        changed = [(accession, letters[start:] + letters[:start]) for (accession, letters), start in zip(genomes, starts)]
        changed = [(accession, reverse_complement(letters) if flip else letters) for (accession, letters), flip in zip(changed, flips)]
        write_fasta(base + '.random.fasta', changed)
        random_rotation = Rotation(base + '.random.fasta', base + '.random.csa-mem.fasta')
        for i, (_, letters) in enumerate(genomes):  # convert the positions to the ones of the original genomes
            position = random_rotation.starts[i]
            if flips[i]:
                position = len(letters) + 1 - position
                random_rotation.strands[i] = -random_rotation.strands[i]
            random_rotation.starts[i] = (position - 1 + starts[i]) % len(letters) + 1
        rows.append([name, len(genomes), rotation.strands.count(-1), same_place, rotation.is_uncertain.count(True),
                     count_same_place(genomes, genes, random_rotation), rotation.time, rotation.memory])

        for gene in arguments.gene:
            start_option = gene
            if gene not in INCLUDED_GENES:
                places = [(start, strand, size) for gene_name, start, strand, size in genes[0] if gene_name == gene]
                if not places:
                    print('The gene %s is not annotated in the first genome of the set %s' % (gene, name))
                    continue
                start, strand, size = places[0]
                text = genomes[0][1] * 2  # the gene can go from the end to the beginning of the sequence
                if strand == 1:
                    letters = text[start - 1:start - 1 + size]
                else:
                    end = len(genomes[0][1]) + start
                    letters = reverse_complement(text[end - size:end])
                start_option = '%s.%s.fasta' % (base, gene)
                write_fasta(start_option, [(gene, letters)])
            rotation = Rotation(base + '.fasta', '%s.starts-at-%s.fasta' % (base, gene), ['-s', start_option])
            num_annotated, num_exact, num_close, num_far, num_unmarked = count_gene_starts(genomes, genes, rotation, gene)
            gene_rows.append([name, gene, num_annotated, num_exact, num_close, num_far, num_unmarked, rotation.is_uncertain.count(True), rotation.time])

    show_table('Automatic start', ['Set', 'Genomes', 'Opposite strand', 'Same place', 'Marked (?)', 'Same place (random starts and strands)', 'Time (s)', 'Memory (MB)'],
               rows, 'mitochondrial_genomes.tsv')
    if gene_rows:
        show_table('Chosen gene', ['Set', 'Gene', 'Annotated', 'Exact start', 'Up to %d bp' % MAX_GENE_DIFFERENCE, 'Farther', 'Farther and not marked', 'Marked (?)', 'Time (s)'],
                   gene_rows, 'mitochondrial_genes.tsv')

    rows = []
    for name in arguments.align:
        base = os.path.join(RESULTS, name)
        genomes = download_genomes(name)
        write_fasta(base + '.fasta', genomes)
        Rotation(base + '.fasta', base + '.csa-mem.fasta')
        for version, filename in [('as deposited', base + '.fasta'), ('after CSA-MEM', base + '.csa-mem.fasta')]:
            aligned = filename.replace('.fasta', '.mafft.fasta')
            execution = Execution([find_program('mafft'), '--thread', str(arguments.threads), '--quiet', '--nuc', filename], aligned)
            columns, identity, conserved = get_alignment_statistics(aligned)
            rows.append([name, version, len(genomes), columns, identity, conserved, execution.time])
    if rows:
        show_table('Alignments with MAFFT', ['Set', 'Version', 'Genomes', 'Columns', 'Identity (%)', 'Conserved columns', 'Time (s)'], rows, 'mitochondrial_alignments.tsv')


if __name__ == '__main__':
    main()
