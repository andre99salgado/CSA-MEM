#!/usr/bin/env python3
"""
Tests slaMEM with small random files and options, comparing its output files with the matches found by a brute force search.

Usage: python3 test_slamem.py [program] [number_of_tests] [first_test]

NOTE: each test only depends on its number, so a test that fails can be repeated alone:
      python3 test_slamem.py ./slaMEM 1 <test_number>
"""

import os
import random
import subprocess
import sys
import tempfile
from math import gcd
from types import SimpleNamespace

COMPLEMENTS = str.maketrans('ACGT', 'TGCA')


class TestError(Exception):
    pass


def check(condition, message):
    if not condition:
        raise TestError(message)


# ------------------------------------------------------------------
# Brute force search
# ------------------------------------------------------------------

def linear_matches(ref, query, min_size):
    """Returns all the maximal exact matches: (position in the reference, position in the query, size)"""
    n, m = len(ref), len(query)
    matches = set()
    for i in range(n):
        for j in range(m):
            if ref[i] != query[j] or (i > 0 and j > 0 and ref[i - 1] == query[j - 1]):
                continue
            size = 1
            while i + size < n and j + size < m and ref[i + size] == query[j + size]:
                size += 1
            if size >= min_size:
                matches.add((i, j, size))
    return matches


def circular_matches(ref, query, min_size):
    """The same, but the matches can continue from the end to the beginning of both sequences"""
    n, m = len(ref), len(query)
    max_size = min(n, m)  # larger matches go around one of the sequences more than once, so they are truncated
    matches = set()
    for i in range(n):
        for j in range(m):
            if ref[i] != query[j] or ref[i - 1] == query[j - 1]:
                continue
            size = 1
            while ref[(i + size) % n] == query[(j + size) % m]:
                size += 1
            if min(size, max_size) >= min_size:
                matches.add((i, j, min(size, max_size)))
        # The matches that never end do not have a beginning either, so they are reported at the first position of the query
        if max_size >= min_size and all(ref[(i + k) % n] == query[k % m] for k in range(n * m // gcd(n, m))):
            matches.add((i, 0, max_size))
    return matches


def count_occurrences(text, pattern, is_circular):
    if not is_circular:
        return sum(text.startswith(pattern, i) for i in range(len(text)))
    n = len(text)
    return sum(all(text[(i + k) % n] == letter for k, letter in enumerate(pattern)) for i in range(n))


def common_parts(match, common_positions, ref_size, query_size, min_size):
    """Returns the parts of the match that only have common positions of the reference"""
    ref_id, i, j, size = match
    start = 0
    for k in range(size + 1):
        if k == size or (i + k) % ref_size not in common_positions:
            if k - start >= min_size:
                yield ref_id, (i + start) % ref_size, (j + start) % query_size, k - start
            start = k + 1


def expected_output(refs, queries, options):
    """Returns what the output file should have: the names of the queries, and the sorted list of matches of each one"""
    find_matches = circular_matches if options.circular else linear_matches
    merged_refs = 'N'.join(ref.letters for ref in refs)
    results = []
    common = [set(range(len(ref.letters))) for ref in refs]
    for query in queries:
        covered = [set() for _ in refs]  # positions of each reference that are inside matches of this query
        for is_reverse in (False, True)[:1 + options.both_strands]:
            letters = reverse_complement(query.letters) if is_reverse else query.letters
            matches = []
            for ref_id, ref in enumerate(refs):
                for i, j, size in find_matches(ref.letters, letters, options.min_size):
                    word = (letters + letters)[j:j + size]
                    if options.unique and count_occurrences(merged_refs, word, options.circular) != 1:
                        continue
                    covered[ref_id].update((i + k) % len(ref.letters) for k in range(size))
                    matches.append((ref_id, i, j, size))
            results.append((query, query.name + (' Reverse' if is_reverse else ''), matches))
        common = [positions & others for positions, others in zip(common, covered)]
    output = []
    for query, name, matches in results:
        if options.same_file and len(refs) > 1:  # do not match each sequence with itself
            matches = [match for match in matches if refs[match[0]].number != query.number]
        if options.only_common:
            matches = [part for match in matches for part in common_parts(
                match, common[match[0]], len(refs[match[0]].letters), len(query.letters), options.min_size)]
        output.append((name, sorted(matches)))
    return output


# ------------------------------------------------------------------
# Sequences and files
# ------------------------------------------------------------------

def reverse_complement(text):
    return text[::-1].translate(COMPLEMENTS)


def rotate(text, start):
    return text[start:] + text[:start]


def random_sequence(others, letters, max_size, rng):
    """Returns a new sequence, that most of the times is similar to one of the other sequences"""
    kind = rng.random() if others else 1
    if kind < 0.15:
        text = rng.choice(others)
        text = rotate(text, rng.randrange(len(text)))
    elif kind < 0.3:
        text = rng.choice(others) * rng.randrange(1, 4)
    elif kind < 0.6:
        text = list(rng.choice(others))
        for _ in range(rng.randrange(1, 4)):
            text[rng.randrange(len(text))] = rng.choice(letters)
        text = rotate(''.join(text), rng.randrange(len(text)))
    else:
        text = ''.join(rng.choice(letters) for _ in range(rng.randrange(1, max_size + 1)))
    if rng.random() < 0.1:
        text = reverse_complement(text)
    others.append(text)
    return text


def write_fasta(filename, sequences, rng):
    """Writes the sequences using random line sizes, line endings, empty lines, lowercase letters and codes of unknown letters"""
    newline = rng.choice(['\n', '\n', '\r\n'])
    width = rng.choice([1, 7, 60, 1000])
    text = ''
    for sequence in sequences:
        letters = ''.join(rng.choice('RYKMnN') if c == 'N' else c.lower() if rng.random() < 0.2 else c for c in sequence.letters)
        text += '>' + sequence.name + newline
        text += newline.join(letters[i:i + width] for i in range(0, len(letters), width)) + newline
        if rng.random() < 0.2:
            text += newline
    if rng.random() < 0.3:
        text = text.rstrip('\r\n')  # no newline at the end of the file
    with open(filename, 'w', newline='') as file:
        file.write(text)


def read_matches(filename, refs):
    output = []
    with open(filename) as file:
        for line in file.read().split('\n')[:-1]:
            if line.startswith('>'):
                output.append((line[1:], []))
                continue
            fields = line.split('\t')
            ref_id = 0
            if len(refs) > 1:  # there is one more column with the name of the reference
                ref_id = [ref.name for ref in refs].index(fields.pop(0)[1:])
            output[-1][1].append((ref_id, int(fields[0]) - 1, int(fields[1]) - 1, int(fields[2])))
    return [(name, sorted(matches)) for name, matches in output]


# ------------------------------------------------------------------
# Tests
# ------------------------------------------------------------------

def run(program, arguments):
    process = subprocess.run([program, *arguments], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                             universal_newlines=True, errors='replace')
    check(process.stderr == '', 'error messages: ' + process.stderr[-1500:])
    return process


def random_options(rng):
    options = SimpleNamespace()
    options.min_size = rng.randrange(1, 7)
    options.circular = (rng.random() < 0.6)
    options.both_strands = (rng.random() < 0.4)
    options.unique = (rng.random() < 0.3)
    options.only_common = (rng.random() < 0.4)
    options.same_file = (rng.random() < 0.15)
    options.discard_ns = (rng.random() < 0.2)
    options.min_sequence_size = rng.randrange(1, 20) if rng.random() < 0.25 else 0
    options.ref_name = rng.choice(['ref0', 'x0', 'x1', 'f1 x']) if rng.random() < 0.2 else ''
    return options


def get_arguments(options):
    arguments = ['-l', str(options.min_size), '-o', 'out.txt', '-z', 'none.txt']
    arguments += ['-q'] * options.circular + ['-b'] * options.both_strands + ['-mam'] * options.unique
    arguments += ['-k'] * options.only_common + ['-e'] * options.same_file + ['-n'] * options.discard_ns
    if options.min_sequence_size:
        arguments += ['-m', str(options.min_sequence_size)]
    if options.ref_name:
        arguments += ['-r', options.ref_name]
    return arguments


def filter_sequences(sequences, options, name=''):
    """Returns only the sequences (and letters) that the program should use"""
    filtered = []
    for number, sequence in enumerate(sequences):
        letters = sequence.letters.replace('N', '') if options.discard_ns else sequence.letters
        if letters and len(letters) >= options.min_sequence_size and name in sequence.name:
            filtered.append(SimpleNamespace(name=sequence.name, letters=letters, number=number))
    return filtered


def test_random_files(program, number, statistics):
    rng = random.Random(number)
    letters = rng.choice(['A', 'AC', 'AC', 'ACGT', 'ACGT', 'ACGTN', 'AN'])
    max_size = rng.choice([3, 10, 30, 80])
    options = random_options(rng)
    texts = []
    num_refs = rng.randrange(1, 5)
    if options.circular and not options.ref_name and not options.min_sequence_size:
        num_refs = 1  # more than one reference is always an error in circular mode
    refs = [SimpleNamespace(name='ref%d x%d' % (i, i % 2), letters=random_sequence(texts, letters, max_size, rng))
            for i in range(num_refs)]
    queries = [SimpleNamespace(name='query%d some name' % i, letters=random_sequence(texts, letters, max_size, rng))
               for i in range(rng.randrange(1, 5))]
    write_fasta('ref.fasta', refs, rng)
    write_fasta('query.fasta', queries, rng)
    filenames = ['ref.fasta', 'query.fasta']
    if options.same_file:
        queries = refs
        filenames.pop()
    arguments = get_arguments(options)
    arguments = arguments + filenames if rng.random() < 0.5 and not options.ref_name else filenames + arguments
    refs = filter_sequences(refs, options, options.ref_name)
    queries = filter_sequences(queries, options)

    for filename in ('out.txt', 'none.txt'):
        if os.path.exists(filename):
            os.remove(filename)
    process = run(program, arguments)
    description = 'options "%s": ' % ' '.join(arguments)
    if not refs or not queries or (options.circular and len(refs) != 1):
        check(process.returncode == 255 and '> ERROR: ' in process.stdout, description + 'it should be an error')
        check(not os.path.exists('out.txt'), description + 'there is an output file, but there was an error')
        statistics['errors'] += 1
        return
    check(process.returncode == 0, description + 'failed with code %d' % process.returncode)

    expected = expected_output(refs, queries, options)
    found = read_matches('out.txt', refs)
    check([name for name, _ in found] == [name for name, _ in expected], description + 'wrong names of the queries')
    for (name, matches), (_, expected_matches) in zip(found, expected):
        if matches != expected_matches:
            missing = sorted(set(expected_matches) - set(matches))[:3]
            wrong = sorted(set(matches) - set(expected_matches))[:3]
            check(False, '%swrong matches in "%s" (missing = %s ; wrong = %s)' % (description, name, missing, wrong))
    with open('none.txt') as file:
        without_matches = file.read().split('\n')[:-1]
    names = [name for name, matches in expected if matches]
    check(without_matches == [query.name for query in queries if query.name not in names and query.name + ' Reverse' not in names],
          description + 'wrong list of queries without matches')
    statistics['circular' if options.circular else 'linear'] += 1
    statistics['matches'] += sum(len(matches) for _, matches in expected)


def test_image(program):
    """Creates an image from the circular matches of both strands"""
    rng = random.Random(0)
    ref = ''.join(rng.choice('ACGT') for _ in range(3000))
    queries = [rotate(ref, 1000), reverse_complement(rotate(ref, 2000)), rotate(ref, 500)[:1500]]
    write_fasta('ref.fasta', [SimpleNamespace(name='ref', letters=ref)], rng)
    write_fasta('query.fasta', [SimpleNamespace(name='query%d' % i, letters=text) for i, text in enumerate(queries)], rng)
    process = run(program, ['-q', '-b', 'ref.fasta', 'query.fasta'])
    check(process.returncode == 0 and os.path.exists('ref-mems.txt'), 'cannot create the default output file')
    process = run(program, ['-v', 'ref-mems.txt', 'ref.fasta', 'query.fasta'])
    check(process.returncode == 0 and os.path.exists('ref-mems.bmp'), 'cannot create the image')
    with open('ref-mems.bmp', 'rb') as file:
        image = file.read()
    check(image[:2] == b'BM' and int.from_bytes(image[2:6], 'little') == len(image), 'invalid image')


def main():
    program = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else './slaMEM')
    num_tests = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
    first_test = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    statistics = dict.fromkeys(['linear', 'circular', 'errors', 'matches'], 0)
    original_folder = os.getcwd()
    with tempfile.TemporaryDirectory() as folder:
        os.chdir(folder)
        try:
            test_image(program)
            for number in range(first_test, first_test + num_tests):
                try:
                    test_random_files(program, number, statistics)
                except TestError as error:
                    raise TestError('random test %d: %s' % (number, error))
        except TestError as error:
            print('FAILED: %s' % error)
            return 1
        finally:
            os.chdir(original_folder)
    print('OK: %d random files (%d linear, %d circular, %d with expected errors ; %d matches)' % (
        num_tests, statistics['linear'], statistics['circular'], statistics['errors'], statistics['matches']))
    return 0


if __name__ == '__main__':
    sys.exit(main())
