#!/usr/bin/env python3
"""
Simulates the evolution of families of mitochondrial genomes, where the right answers are known, to see how different they can be.

Each family starts with one real genome. Its letters are changed, added and removed along a random tree, either at similar rates in all the
genome, or much slower in some of its regions, as in the real genomes. Then, all the genomes are cut at random places and rotated with
csa-mem. The result of a genome is right if it starts at the same place as the first genome of the family (up to 10 letters away).

Example:
    python3 simulated_genomes.py           (around 2 minutes)
"""

import argparse
import math
import os
import random
import tempfile
from concurrent.futures import ProcessPoolExecutor

from common import REPOSITORY, RESULTS, Rotation, read_fasta, show_table, write_fasta

REGION_SIZE = 60  # all the letters of each region change at the same rate
MAX_PLACE_DIFFERENCE = 10
# Shape of the gamma distribution of the rates of the regions, and mean number of changes of each letter between the first genome and the others
RATES = [('similar in all the regions', 5, [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]),
         ('some regions are conserved', 0.6, [0.2, 0.5, 1, 2, 4, 8])]


def evolve(genome, rates, changes, rng):
    """The genome is a list of pairs: each letter, and its position in the original genome (or None if it was added later)"""
    result = []
    i = 0
    while i < len(genome):
        letter, origin = genome[i]
        amount = changes * (1 if origin is None else rates[origin])
        chance = rng.random()
        if chance < 0.04 * amount:  # remove some letters
            i += 1 + int(rng.expovariate(0.3))
            continue
        if chance < 0.08 * amount:  # add some letters
            result += [(rng.choice('ACGT'), None) for _ in range(1 + int(rng.expovariate(0.3)))]
        if rng.random() < 0.75 * (1 - math.exp(-4 * amount / 3)):  # model of Jukes and Cantor
            letter = rng.choice([other for other in 'ACGT' if other != letter])
        result.append((letter, origin))
        i += 1
    return result


def simulate_family(shape, changes, num_genomes, rng):
    ancestor = rng.choice(read_fasta(os.path.join(REPOSITORY, 'datasets', 'Mammals.txt')))[1]
    ancestor = [(letter if letter in 'ACGT' else 'A', i) for i, letter in enumerate(ancestor)]
    rates = []
    while len(rates) < len(ancestor):
        rates += [rng.gammavariate(shape, 1 / shape)] * REGION_SIZE
    groups = [evolve(ancestor, rates, changes / 4, rng) for _ in range(max(2, num_genomes // 4))]  # the genomes of each group have a common ancestor
    genomes = [evolve(groups[i % len(groups)], rates, changes / 4, rng) for i in range(num_genomes)]
    starts = [rng.randrange(len(genome)) for genome in genomes]
    return [genome[start:] + genome[:start] for genome, start in zip(genomes, starts)]


def get_different_letters(first, second):
    """Percentage of different letters, among the ones that came from the same letter of the original genome"""
    letters = {origin: letter for letter, origin in first if origin is not None}
    pairs = [(letters[origin], letter) for letter, origin in second if origin in letters]
    return 100 * sum(a != b for a, b in pairs) / len(pairs)


def is_same_place(first, second):
    """Checks if the first letters of both genomes came from the same place of the original genome"""
    places = {origin: i for i, (_, origin) in enumerate(second[:3000]) if origin is not None}
    differences = [abs(i - places[origin]) for i, (_, origin) in enumerate(first[:3000]) if origin in places]
    return min(differences[:5], default=len(first)) <= MAX_PLACE_DIFFERENCE


def test_family(task):
    """Returns the mean percentage of different letters, and the number of genomes that are right, right (?), wrong (?) and wrong"""
    shape, changes, num_genomes, seed = task
    genomes = simulate_family(shape, changes, num_genomes, random.Random('%s %s %d %d' % (shape, changes, num_genomes, seed)))
    different = sum(get_different_letters(genomes[0], genome) for genome in genomes[1:]) / (num_genomes - 1)
    with tempfile.TemporaryDirectory() as folder:
        filename = os.path.join(folder, 'family.fasta')
        write_fasta(filename, [('genome%d' % i, ''.join(letter for letter, _ in genome)) for i, genome in enumerate(genomes)])
        rotation = Rotation(filename, os.path.join(folder, 'rotated.fasta'), can_fail=True)
    if not rotation.starts:
        return different, None
    rotated = [genome[start - 1:] + genome[:start - 1] for genome, start in zip(genomes, rotation.starts)]
    counts = [0, 0, 0, 0]
    for genome, strand, is_uncertain in list(zip(rotated, rotation.strands, rotation.is_uncertain))[1:]:
        is_right = strand == 1 and is_same_place(rotated[0], genome)
        counts[(1 if is_uncertain else 0) if is_right else (2 if is_uncertain else 3)] += 1
    return different, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--families', type=int, default=30, metavar='N', help='number of families of each row of the table (default: 30)')
    parser.add_argument('--genomes', type=int, default=15, metavar='N', help='number of genomes of each family (default: 15)')
    parser.add_argument('--jobs', type=int, default=os.cpu_count(), metavar='N', help='number of families at the same time (default: number of processors)')
    arguments = parser.parse_args()
    if arguments.families < 1 or arguments.genomes < 2 or arguments.jobs < 1:
        parser.error('these numbers are too small')
    os.makedirs(RESULTS, exist_ok=True)
    rows, tasks = [], []
    for title, shape, values in RATES:
        for changes in values:
            rows.append([title])
            tasks += [(shape, changes, arguments.genomes, seed) for seed in range(arguments.families)]
    with ProcessPoolExecutor(arguments.jobs) as executor:
        results = list(executor.map(test_family, tasks))
    num_tested = arguments.genomes - 1  # the first genome of each family is always right
    for i, row in enumerate(rows):
        families = results[i * arguments.families:(i + 1) * arguments.families]
        counts = [numbers for _, numbers in families if numbers]
        row += [sum(different for different, _ in families) / len(families), len(families) * num_tested]
        row += [sum(numbers[k] for numbers in counts) for k in range(4)] + [(len(families) - len(counts)) * num_tested]
    header = ['Rate of changes', 'Different letters (%)', 'Genomes', 'Right', 'Right but marked (?)', 'Wrong and marked (?)', 'Wrong and not marked',
              'Without common blocks']
    show_table('Simulated families with %d genomes' % arguments.genomes, header, rows, 'simulated_genomes.tsv')


if __name__ == '__main__':
    main()
