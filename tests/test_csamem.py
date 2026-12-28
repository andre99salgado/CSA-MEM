#!/usr/bin/env python3
"""
Tests csa-mem with the examples of the thesis and with random families of circular sequences, using the automatic and the chosen start.

Usage: python3 test_csamem.py [program] [number_of_tests] [first_test]

NOTE: each random test only depends on its number, so a test that fails can be repeated alone:
      python3 test_csamem.py ./csa-mem 1 <test_number>
"""

import gzip
import os
import random
import re
import subprocess
import sys
import tempfile

GENES_FOLDER = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'genes')
COMPLEMENTS = str.maketrans('ACGTURYKMBDHVacgturykmbdhv', 'TGCAAYRMKVHDBtgcaayrmkvhdb')
REVERSED_NAME = ' (reverse complement)'


class TestError(Exception):
    pass


def check(condition, message):
    if not condition:
        raise TestError(message)


# ------------------------------------------------------------------
# Sequences and files
# ------------------------------------------------------------------

def reverse_complement(text):
    return text[::-1].translate(COMPLEMENTS)


def rotate(text, start):
    return text[start:] + text[:start]


def normalize(text):
    """The same letters that are used to find the matches: everything that is not ACGT becomes an N, that never matches"""
    return ''.join(c if c in 'ACGT' else 'N' for c in text.upper())


def smallest_rotation(text):
    return min(rotate(text, i) for i in range(len(text)))


def random_text(size, rng, letters='ACGT'):
    return ''.join(rng.choice(letters) for _ in range(size))


def write_fasta(filename, sequences, rng):
    """Writes the sequences using random line sizes, line endings and empty lines"""
    newline = rng.choice(['\n', '\n', '\r\n'])
    width = rng.choice([7, 60, 80, 100000])
    text = ''
    for name, letters in sequences:
        lines = [letters[i:i + width] for i in range(0, len(letters), width)]
        text += '>' + name + newline + newline.join(lines) + newline
        if rng.random() < 0.2:
            text += newline
    if rng.random() < 0.3:
        text = text.rstrip('\r\n')  # no newline at the end of the file
    with open(filename, 'w', newline='') as file:
        file.write(text)


def read_fasta(filename):
    sequences = []
    with open(filename) as file:
        for line in file.read().split('\n'):
            if line.startswith('>'):
                sequences.append([line[1:], ''])
            elif line:
                sequences[-1][1] += line
    return sequences


# ------------------------------------------------------------------
# Execution of the program
# ------------------------------------------------------------------

class Result:
    """Output of the program, with all the positions starting at 0 and in the chosen strand of each sequence"""

    def __init__(self, sequences, stdout, has_blocks=True):
        lines = stdout.split('New first position of each sequence:\n')[1].split('\n')[:len(sequences)]
        self.is_reversed = [REVERSED_NAME not in line and '(-)' in line for line in lines]
        self.is_uncertain = ['(?)' in line for line in lines]
        self.strands = [reverse_complement(letters) if r else letters
                        for (_, letters), r in zip(sequences, self.is_reversed)]
        self.starts = [self.convert(int(line.split('\t')[0]), i) for i, line in enumerate(lines)]
        self.rotated = read_fasta('out.fasta')
        if not has_blocks:
            return
        self.min_size = int(stdout.split('MEMs with at least ')[-1].split()[0])
        with open('out.blocks') as file:
            rows = [line.split('\t') for line in file.read().split('\n')[:-1]]
        self.block_names = rows[0][1:]
        self.blocks = [(int(row[0]), [self.convert(int(x), i) for i, x in enumerate(row[1:])]) for row in rows[1:]]

    def convert(self, position, i):
        return len(self.strands[i]) - position if self.is_reversed[i] else position - 1


def execute(program, arguments):
    """Returns the exit code and the text printed by the program"""
    process = subprocess.run([program, *arguments], stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, errors='replace')
    check(process.stderr == '', 'error messages: ' + process.stderr[-1500:])
    return process.returncode, process.stdout


def run(program, filenames, options=(), has_blocks=True, expected_errors=('No blocks common to all the sequences',)):
    """Returns the text printed by the program, or None if it stopped with one of the expected errors"""
    for filename in ('out.fasta', 'out.blocks'):
        if os.path.exists(filename):
            os.remove(filename)
    arguments = ['-o', 'out.fasta'] + (['-b', 'out.blocks'] if has_blocks else []) + list(options) + list(filenames)
    code, stdout = execute(program, arguments)
    if code == 0:
        return stdout
    check(code == 255 and any('ERROR: ' + error in stdout for error in expected_errors), 'failed with code %d: %s' % (code, stdout[-500:]))
    check(not os.path.exists('out.fasta'), 'there is an output file, but there was an error')
    return None


def check_rotations(sequences, result):
    """Checks if each sequence of the output file is the original one starting at the new position"""
    names = [name + (REVERSED_NAME if r else '') for (name, _), r in zip(sequences, result.is_reversed)]
    check([name for name, _ in result.rotated] == names, 'wrong names in the output file')
    for i, strand in enumerate(result.strands):
        check(result.rotated[i][1] == rotate(strand, result.starts[i]),
              'sequence %d of the output is not the original one starting at the new position' % i)


def check_result(sequences, result):
    """Checks what must always be true with the automatic start, whatever the sequences are"""
    check_rotations(sequences, result)
    check(result.block_names == [name for name, _ in result.rotated], 'wrong names in the blocks file')
    check(not result.is_reversed[0], 'the reference was reversed')
    check(result.blocks and result.blocks[0][1] == result.starts, 'the sequences do not start at the first block')
    previous_ends = [0] * len(sequences)
    for size, positions in result.blocks:
        check(size >= result.min_size, 'block smaller than the minimum size')
        words = set()
        for i, strand in enumerate(result.strands):
            words.add(normalize((strand + strand)[positions[i]:positions[i] + size]))
            offset = (positions[i] - result.starts[i]) % len(strand)
            check(offset >= previous_ends[i] and offset + size <= len(strand), 'blocks out of order or overlapping')
            previous_ends[i] = offset + size
        check(len(words) == 1 and 'N' not in words.pop(), 'block that is not an exact match')


# ------------------------------------------------------------------
# Examples of the thesis
# ------------------------------------------------------------------

def build_sequences(layouts, blocks, rng):
    """
    Builds one sequence for each layout, which is a list with names of blocks and sizes of the spaces between them.
    The spaces are random and never have the same letter next to a block, so the blocks are the only significant matches.
    Returns the sequences and the position of each block inside each one of them.
    """
    sequences, positions = [], []
    for i, layout in enumerate(layouts):
        text, places = '', {}
        for item in layout:
            if isinstance(item, str):
                places[item] = len(text)
                text += blocks[item]
            else:
                text += 'ACG'[i] + random_text(item - 2, rng) + 'ACG'[i]
        sequences.append(('sequence%d' % (i + 1), text))
        positions.append(places)
    return sequences, positions


def test_example(program, title, layouts, sizes, expected, first):
    """Checks if the chosen chain has exactly the expected blocks, and if the sequences are cut at the right one"""
    for seed in range(20):
        rng = random.Random(seed)
        blocks = {name: random_text(size, rng) for name, size in sizes.items()}
        sequences, places = build_sequences(layouts, blocks, rng)
        starts = [rng.randrange(len(text)) for _, text in sequences]
        rotated = [(name, rotate(text, start)) for (name, text), start in zip(sequences, starts)]
        write_fasta('in.fasta', rotated, rng)
        stdout = run(program, ['in.fasta'])
        check(stdout is not None, title + ': nothing found')
        result = Result(rotated, stdout)
        check_result(rotated, result)
        # Get the names of the blocks that include the ones that were found, which can be smaller because of matches that exist only by chance
        chain = ''
        for size, positions in result.blocks:
            for name in blocks:
                offsets = [(position + start) % len(text) - place[name]
                           for position, start, (_, text), place in zip(positions, starts, sequences, places)]
                if min(offsets) == max(offsets) and offsets[0] >= 0 and offsets[0] + size <= sizes[name] and name not in chain:
                    chain += name
        check(chain[:1] == first, '%s: the first block of %s is not %s' % (title, chain, first))
        check(sorted(chain) == sorted(expected), '%s: found %s instead of %s' % (title, chain, expected))
    print('OK: ' + title)


def test_thesis_examples(program):
    # Figure 3.12: the only common part of the reference ACGTT and the queries CGTT and GT is GT
    sequences = [('S', 'ACGTT'), ('q1', 'CGTT'), ('q2', 'GT')]
    write_fasta('in.fasta', sequences, random.Random(0))
    result = Result(sequences, run(program, ['in.fasta'], ['-l', '2']))
    check_result(sequences, result)
    check(result.blocks == [(2, [2, 1, 0])], 'Figure 3.12: the common block should be GT')
    print('OK: common MEMs (Figure 3.12)')

    sizes = dict.fromkeys('ABCDFGH', 40)
    # Figure 3.13: the distance between B and F is the same in all the sequences, so they are cut at A
    test_example(program, 'consistent distances (Figure 3.13)', [
        ['A', 20, 'B', 30, 'C', 60, 'D', 90, 'F', 20, 'G', 20, 'H', 300],
        ['A', 20, 'B', 90, 'D', 60, 'C', 30, 'F', 20, 'G', 20, 'H', 700],
        ['A', 20, 'B', 260, 'F', 20, 'G', 20, 'H', 200, 'D', 400, 'C', 200]], sizes, 'ABFGH', 'A')
    # Figure 3.14: that distance is not the same anymore, so now they are cut at F
    test_example(program, 'inconsistent distances (Figure 3.14)', [
        ['A', 20, 'B', 30, 'C', 60, 'D', 90, 'F', 20, 'G', 20, 'H', 300],
        ['A', 20, 'B', 900, 'D', 60, 'C', 30, 'F', 20, 'G', 20, 'H', 700],
        ['A', 20, 'B', 500, 'F', 20, 'G', 20, 'H', 200, 'D', 400, 'C', 200]], sizes, 'FGHAB', 'F')
    # Figure 3.17: the block D is heavier than C and is part of the heaviest subsequence of the 1st query (ABDE), but it is after E in
    # the 2nd one. So the heaviest *common* subsequence is ABCE, with a weight of 23 (all the sizes were multiplied by 10)
    test_example(program, 'heaviest common increasing subsequence (Figure 3.17)', [
        ['A', 50, 'B', 50, 'C', 50, 'D', 50, 'E', 400],
        ['A', 50, 'B', 50, 'D', 50, 'C', 50, 'E', 300],
        ['A', 50, 'B', 50, 'C', 100, 'E', 90, 'D', 200]], {'A': 100, 'B': 50, 'C': 50, 'D': 60, 'E': 30}, 'ABCE', 'A')


# ------------------------------------------------------------------
# Random families
# ------------------------------------------------------------------

def evolve(ancestor, rate, letters, rng):
    """Returns a copy of the ancestor with random changes, and the position of the ancestor that corresponds to each letter"""
    text, origins = [], []
    for position, letter in enumerate(ancestor):
        x = rng.random()
        if x < rate * 0.05:
            continue  # deletion
        if x < rate * 0.1:  # insertion
            for _ in range(rng.randrange(1, 9)):
                text.append(rng.choice(letters))
                origins.append(position)
        text.append(rng.choice(letters) if rng.random() < rate else letter)
        origins.append(position)
    if not text:
        return letters[0], [0]
    return ''.join(text), origins


class Family:
    """Random family of circular sequences, that start at any position and can be in the opposite strand"""

    def __init__(self, rng, is_normal):
        self.rng = rng
        self.is_normal = is_normal  # the other families are small, repetitive or strange
        if is_normal:
            letters = 'ACGT'
            ancestor = random_text(rng.randrange(1000, 6000), rng)
            rate = rng.choice([0, 0.01, 0.03, 0.1])
        else:
            letters = rng.choice(['A', 'AC', 'ACGT', 'ACGT', 'ACGTN', 'ACGTacgtRYn'])
            ancestor = random_text(rng.randrange(1, rng.choice([3, 10, 60, 400]) + 1), rng, letters)
            if rng.random() < 0.2:
                ancestor = (ancestor[:1 + len(ancestor) // rng.randrange(2, 9)] * 20)[:400]
            rate = rng.choice([0, 0, 0.02, 0.1, 0.3, 1])
        self.ancestor_size = len(ancestor)
        self.sequences, self.origins, self.is_flipped = [], [], []
        for i in range(rng.randrange(2, 9)):
            text, positions = evolve(ancestor, rate, letters, rng)
            start = rng.randrange(len(text))
            text, positions = rotate(text, start), positions[start:] + positions[:start]
            flip = (rng.random() < 0.3)
            if flip:
                text, positions = reverse_complement(text), positions[::-1]
            self.sequences.append(('s%d x>y' % i, text))
            self.origins.append(positions)
            self.is_flipped.append(flip)

    def save(self):
        """Writes the sequences in one or two files, and returns their names"""
        if self.rng.random() < 0.7:
            write_fasta('in.fasta', self.sequences, self.rng)
            return ['in.fasta']
        middle = self.rng.randrange(1, len(self.sequences))
        write_fasta('in.fasta', self.sequences[:middle], self.rng)
        write_fasta('in2.fasta', self.sequences[middle:], self.rng)
        return ['in.fasta', 'in2.fasta']

    def save_rotated(self):
        """Writes the same sequences starting at other positions, and returns the new first position of the first one"""
        starts = [self.rng.randrange(len(text)) for _, text in self.sequences]
        write_fasta('in.fasta', [(name, rotate(text, start)) for (name, text), start in zip(self.sequences, starts)], self.rng)
        return starts[0]

    def get_origin(self, result, i, position):
        """Returns the position of the ancestor that corresponds to a position in the chosen strand of a sequence"""
        return self.origins[i][-1 - position] if result.is_reversed[i] else self.origins[i][position]

    def check_homology(self, result, statistics):
        """Checks if all the sequences have the same strand and start at the same position of the ancestor"""
        first = self.get_origin(result, 0, result.starts[0])
        is_opposite = (result.is_reversed[0] != self.is_flipped[0])
        for i in range(1, len(self.sequences)):
            check((result.is_reversed[i] != self.is_flipped[i]) == is_opposite, 'wrong strand in sequence %d' % i)
            if result.is_uncertain[i]:
                statistics['uncertain positions'] += 1
                continue
            difference = abs(self.get_origin(result, i, result.starts[i]) - first)
            difference = min(difference, self.ancestor_size - difference)
            check(difference <= 10, 'sequence %d was cut %d bp away from the right place' % (i, difference))
            statistics['right positions'] += 1


def check_same_output(result):
    """The result cannot depend on where the sequences start in the input file"""
    check([normalize(text) for _, text in read_fasta('out.fasta')] == [normalize(text) for _, text in result.rotated],
          'different result after rotating the input')


def test_automatic_start(program, number, statistics):
    rng = random.Random(number)
    family = Family(rng, number % 2 == 0)
    options = ['-l', str(rng.randrange(1, 12))] if not family.is_normal and rng.random() < 0.5 else []
    stdout = run(program, family.save(), options)
    if stdout is None:
        check(not family.is_normal, 'nothing found')
        statistics['without common blocks'] += 1
        return
    result = Result(family.sequences, stdout)
    check_result(family.sequences, result)
    if family.is_normal:
        family.check_homology(result, statistics)
    family.save_rotated()
    check(run(program, ['in.fasta'], options) is not None, 'nothing found after rotating the input')
    check_same_output(result)
    statistics['rotated'] += 1


# ------------------------------------------------------------------
# Chosen start
# ------------------------------------------------------------------

AMBIGUITY_CODES = {'A': 'RWMDHVN', 'C': 'YSMBHVN', 'G': 'RSKBDVN', 'T': 'YWKBDHN'}


def test_chosen_position(program, number, statistics):
    rng = random.Random(number)
    family = Family(rng, number % 2 == 0)
    first = family.sequences[0][1]
    position = rng.randrange(len(first))
    result = Result(family.sequences, run(program, family.save(), ['-s', str(position + 1)], False, ()), False)
    check_rotations(family.sequences, result)
    check(result.starts[0] == position and not result.is_reversed[0], 'the first sequence does not start at the chosen position')
    if family.is_normal:
        family.check_homology(result, statistics)
    if min(first.count(letter) for letter in 'ACGT') > 20:  # the smallest sequences can have several equal rotations
        start = family.save_rotated()
        run(program, ['in.fasta'], ['-s', str((position - start) % len(first) + 1)], False, ())
        check_same_output(result)
    statistics['rotated'] += 1


def test_chosen_gene(program, number, statistics):
    rng = random.Random(number)
    family = Family(rng, number % 2 == 0)
    first = family.sequences[0][1]
    position = rng.randrange(len(first))
    is_opposite = (rng.random() < 0.5)
    strand = reverse_complement(first) if is_opposite else first
    gene = rotate(strand, position)
    if rng.random() < 0.5:  # letters written in the command line, with some ambiguity codes
        gene = gene[:rng.randrange(20, 60)]
        rate = 0
        letters = ''.join(rng.choice(AMBIGUITY_CODES[c]) if c in 'ACGT' and rng.random() < 0.1 else c for c in gene)
        options = ['-s', letters]
    else:  # file with the gene, that can be a bit different, and maybe with another unrelated gene
        gene = gene[:rng.randrange(100, 900)]
        rate = rng.choice([0, 0.05, 0.1])
        genes = [('gene', evolve(gene, rate, 'ACGT', rng)[0])]
        if rng.random() < 0.3:
            genes.insert(rng.randrange(2), ('unrelated', random_text(rng.randrange(100, 900), rng)))
        write_fasta('gene.fasta', genes, rng)
        options = ['-s', 'gene.fasta']
    errors = ('The gene chosen as the start', 'The sequence of the start must have at least 8 letters', 'The start "')
    stdout = run(program, family.save(), options, False, errors)
    if stdout is None:
        check(not family.is_normal, 'gene not found')
        statistics['without the gene'] += 1
        return
    result = Result(family.sequences, stdout, False)
    check_rotations(family.sequences, result)
    if family.is_normal:
        check(result.is_reversed[0] == is_opposite, 'the gene was found in the wrong strand')
        difference = abs(result.starts[0] - position)
        difference = min(difference, len(first) - difference)
        check(difference <= (20 if rate != 0 else 0), 'the first sequence starts %d bp away from the gene' % difference)
        family.check_homology(result, statistics)
        family.save_rotated()
        run(program, ['in.fasta'], options, False, ())
        check_same_output(result)
    statistics['rotated'] += 1


def test_rearranged_genomes(program, seeds):
    """The gene must be found even if that part of the genome is in another place, or in the opposite strand of the rest of it"""
    for seed in seeds:
        rng = random.Random(seed)
        gene = random_text(rng.randrange(70, 2000), rng)
        num_before = rng.randrange(rng.choice([3000, 60]))  # many rearrangements begin exactly where a gene starts, or very close to it
        segment = random_text(num_before, rng) + gene + random_text(rng.randrange(3000), rng)
        parts = [segment] + [random_text(rng.randrange(6000, 9000), rng) for _ in range(3)]
        sequences = [('original', ''.join(parts))]
        for name, layout in [('inverted', [reverse_complement(segment), parts[1], parts[2], parts[3]]),
                             ('translocated', [parts[1], segment, parts[2], parts[3]]),
                             ('translocated and inverted', [parts[1], parts[2], reverse_complement(segment), parts[3]])]:
            text = ''.join(part if part in (segment, reverse_complement(segment)) else evolve(part, 0.1, 'ACGT', rng)[0] for part in layout)
            text = rotate(text, rng.randrange(len(text)))
            sequences.append((name, reverse_complement(text) if rng.random() < 0.5 else text))
        write_fasta('in.fasta', sequences, rng)
        write_fasta('gene.fasta', [('gene', gene)], rng)
        for option in ('gene.fasta', str(sequences[0][1].index(gene) + 1)):
            result = Result(sequences, run(program, ['in.fasta'], ['-s', option], False, ()), False)
            check_rotations(sequences, result)
            for i, (name, _) in enumerate(sequences):
                if option != 'gene.fasta' and name == 'inverted' and len(segment) <= 1500:
                    continue  # when the start is only a position, a small region that is different but is still in the same place is just a variable region
                check(result.rotated[i][1].startswith(gene[:70]), 'rearranged genomes, test %d: the gene was not found in the %s one' % (seed, name))
                check(not result.is_uncertain[i], 'rearranged genomes, test %d: the start of the %s one should be reliable' % (seed, name))
    print('OK: gene in another place or strand')


def test_different_genomes(program, seeds):
    """If the genomes are not similar to the first one, the gene must be found using its other versions"""
    for seed in seeds:
        rng = random.Random(seed)
        versions = [random_text(rng.randrange(200, 1500), rng) for _ in range(5)]
        sequences, places = [], []
        for i, version in enumerate(versions):
            gene, origins = evolve(version, rng.choice([0, 0.05, 0.1]), 'ACGT', rng)
            text = gene + random_text(rng.randrange(5000, 9000), rng)
            place = rng.randrange(len(text))
            sequences.append(('s%d' % i, rotate(text, -place)))
            places.append((place + origins.count(origins[0]) - 1) % len(text))  # without the letters that were added before the first one
            if rng.random() < 0.5:
                sequences[-1] = ('s%d' % i, reverse_complement(sequences[-1][1]))
        write_fasta('in.fasta', sequences, rng)
        write_fasta('gene.fasta', rng.sample([('version%d' % i, version) for i, version in enumerate(versions)], len(versions)), rng)
        result = Result(sequences, run(program, ['in.fasta'], ['-s', 'gene.fasta'], False, ()), False)
        check_rotations(sequences, result)
        for i, (start, place, (_, text)) in enumerate(zip(result.starts, places, sequences)):
            check(result.strands[i] in (text, reverse_complement(text)) and not result.is_uncertain[i], 'different genomes, test %d: the start should be reliable' % seed)
            difference = min(abs(start - place), len(text) - abs(start - place))
            check(difference <= 20, 'different genomes, test %d: the genome %d was cut %d bp away from the gene' % (seed, i, difference))
    print('OK: versions of the same gene in different genomes')


def test_motif(program, seeds):
    """A small sequence that exists only once in each genome, like the origin of replication of many circular viruses"""
    pattern = '[ACGT]A[ACGT]TATTAC'
    num_wrong = 0  # in around 1 of each 1000 unrelated sequences, there is another place that is similar to the first one only by chance
    for seed in seeds:
        rng = random.Random(seed)
        sequences = []
        while len(sequences) < 6:
            text = 'TAGTATTAC' + random_text(rng.randrange(1500, 4000), rng)
            copies = [len(re.findall('(?=%s)' % pattern, strand + strand[:8])) for strand in (text, reverse_complement(text))]
            if copies == [1, 0]:
                sequences.append(('s%d' % len(sequences), rotate(text, rng.randrange(len(text)))))
        write_fasta('in.fasta', sequences, rng)
        result = Result(sequences, run(program, ['in.fasta'], ['-s', 'NANTATTAC'], False, ()), False)
        check_rotations(sequences, result)
        check(result.rotated[0][1].startswith('TAGTATTAC'), 'motif, test %d: the first sequence does not start at the motif' % seed)
        num_wrong += sum(not text.startswith('TAGTATTAC') for _, text in result.rotated)
    check(num_wrong <= 1 + len(seeds) // 50, 'motif: %d sequences do not start at the motif' % num_wrong)
    print('OK: small motif in different genomes')


def test_included_genes(program):
    """The genes included in the program must be the ones of the FASTA files, and must be found by their names"""
    num_versions = 0
    for gene in ('dnaA', 'COX1', 'tRNA-Phe'):
        for name, letters in read_fasta(os.path.join(GENES_FOLDER, gene + '.fasta')):
            rng = random.Random(name)
            text = letters + random_text(3000, rng)
            sequences = [('a', rotate(text, rng.randrange(len(text)))), ('b', rotate(text, rng.randrange(len(text))))]
            write_fasta('in.fasta', sequences, rng)
            stdout = run(program, ['in.fasta'], ['-s', rng.choice([gene, gene.lower(), gene.upper()])], False, ())
            similarity = 100 * sum(c in 'ACGT' for c in letters) / len(letters)  # the unknown letters of the genomes are never equal
            check('"%s"' % name in stdout and '%.1f%% similar' % similarity in stdout,
                  '"%s" was not found in the program (run "python3 genes/update_genes.py" if the files were changed)' % name)
            check([text for _, text in read_fasta('out.fasta')] == [text, text], '%s: the sequences do not start at the gene' % name)
            num_versions += 1
    print('OK: %d versions of the genes included in the program' % num_versions)


# ------------------------------------------------------------------
# Options
# ------------------------------------------------------------------

def test_options(program):
    rng = random.Random(0)
    genome = random_text(3000, rng)
    write_fasta('in.fasta', [('a', genome), ('b', rotate(genome, 1000))], rng)
    write_fasta('one.fasta', [('a', genome)], rng)
    write_fasta('small.fasta', [('a', 'ACGTACG')], rng)
    write_fasta('repeated.fasta', [('a', genome[:200] + genome), ('b', genome)], rng)
    with open('empty.fasta', 'w'):
        pass
    with open('compressed.fasta.gz', 'wb') as file:
        file.write(gzip.compress(b'>a\nACGT\n'))
    for option in ('-v', '--version'):
        code, stdout = execute(program, [option])
        check(code == 0 and stdout.startswith('CSA-MEM v'), 'wrong version: ' + stdout)
    for option in ('-h', '--help'):
        code, stdout = execute(program, [option])
        check(code == 0 and 'Usage:' in stdout, 'wrong help: ' + stdout)
    code, stdout = execute(program, ['in.fasta'])
    check(code == 0 and [text for _, text in read_fasta('in-rotated.fasta')][0] == read_fasta('in-rotated.fasta')[1][1], 'wrong default output file')
    for arguments, message in [
            ([], 'Usage:'),
            (['-x', 'in.fasta'], 'Unknown option'),
            (['in.fasta', '-o'], 'No value for option'),
            (['missing.fasta'], 'ERROR: '),
            (['empty.fasta'], 'No valid sequences'),
            (['compressed.fasta.gz'], 'Compressed files are not supported'),
            (['one.fasta'], 'At least two sequences'),
            (['-l', '0', 'in.fasta'], 'Invalid minimum MEM size'),
            (['-o', 'in.fasta', 'in.fasta'], 'is also an input file'),
            (['-o', 'x.fasta', '-b', 'x.fasta', 'in.fasta'], 'cannot be the same'),
            (['-o', 'missing/x.fasta', 'in.fasta'], 'Cannot create the output file'),
            (['-s', '0', 'in.fasta'], 'The first position of the sequences is 1'),
            (['-s', '3001', 'in.fasta'], 'The first sequence only has 3000 bp'),
            (['-s', 'missing.fasta', 'in.fasta'], 'not a position, nor an included gene'),
            (['-s', 'empty.fasta', 'in.fasta'], 'No valid sequences'),
            (['-s', 'CYTB', 'in.fasta'], 'not a position, nor an included gene'),
            (['-s', 'ACGTACG', 'in.fasta'], 'nor a DNA sequence with at least 8 letters'),
            (['-s', 'small.fasta', 'in.fasta'], 'must have at least 8 letters'),
            (['-s', random_text(300, rng), 'in.fasta'], 'was not found in the first sequence'),
            (['-s', genome[:200], 'repeated.fasta'], 'exists more than once'),
            (['-s', '1', '-b', 'x.blocks', 'in.fasta'], 'are not used when the start is already chosen'),
            (['-s', 'one.fasta', '-o', 'one.fasta', 'in.fasta'], 'cannot be the same')]:
        code, stdout = execute(program, arguments)
        check(code == 255 and message in stdout, '%s should fail with "%s": %s' % (' '.join(arguments)[:80], message, stdout[-300:]))
    check(read_fasta('one.fasta')[0][1] == genome and not os.path.exists('x.fasta'), 'a file was changed after an error')
    print('OK: options and error messages')


def main():
    program = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else './csa-mem')
    num_tests = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    first_test = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    original_folder = os.getcwd()
    with tempfile.TemporaryDirectory() as folder:
        os.chdir(folder)
        try:
            test_options(program)
            test_thesis_examples(program)
            test_included_genes(program)
            seeds = range(first_test, first_test + (num_tests + 29) // 30)  # these tests are slower
            test_rearranged_genomes(program, seeds)
            test_different_genomes(program, seeds)
            test_motif(program, seeds)
            for title, test, error_name in [('automatic start', test_automatic_start, 'without common blocks'),
                                            ('chosen position', test_chosen_position, None),
                                            ('chosen gene', test_chosen_gene, 'without the gene')]:
                statistics = dict.fromkeys(['rotated', 'right positions', 'uncertain positions'] + ([error_name] if error_name else []), 0)
                for number in range(first_test, first_test + num_tests):
                    try:
                        test(program, number, statistics)
                    except TestError as error:
                        raise TestError('%s, random test %d: %s' % (title, number, error))
                print('OK: %s in %d random families (%s)' % (title, num_tests, ', '.join('%d %s' % (n, s) for s, n in statistics.items())))
        except TestError as error:
            print('FAILED: %s' % error)
            return 1
        finally:
            os.chdir(original_folder)
    return 0


if __name__ == '__main__':
    sys.exit(main())
