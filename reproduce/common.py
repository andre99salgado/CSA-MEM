"""
Functions shared by the scripts of this folder. They only need Python 3 (version 3.7 or later) on Linux or macOS.
"""

import os
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request

FOLDER = os.path.dirname(os.path.abspath(__file__))
REPOSITORY = os.path.dirname(FOLDER)
RESULTS = os.path.join(FOLDER, 'results')  # the files created by the scripts
DOWNLOADS = os.path.join(FOLDER, 'downloads')  # the downloaded genomes, that are only downloaded once

GENBANK_URL = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
COMPLEMENTS = str.maketrans('ACGTURYKMBDHV', 'TGCAAYRMKVHDB')


def stop(message):
    sys.exit('ERROR: ' + message)


def find_program(*names):
    """Returns the path of the first of these programs that exists in this repository or in the system"""
    for name in names:
        for path in (os.path.join(REPOSITORY, name), shutil.which(name)):
            if path and os.path.isfile(path) and os.access(path, os.X_OK):
                return path
    stop('the program "%s" was not found (see how to install it in the file README.md of this folder)' % names[0])


# ------------------------------------------------------------------
# Sequences
# ------------------------------------------------------------------

def read_fasta(filename):
    """Returns a list of (name, letters)"""
    sequences = []
    with open(filename, encoding='latin-1') as file:
        for line in file:
            line = line.strip()
            if line.startswith('>'):
                sequences.append((line[1:], []))
            elif line:
                sequences[-1][1].append(line.upper())
    return [(name, ''.join(lines)) for name, lines in sequences]


def write_fasta(filename, sequences):
    with open(filename, 'w') as file:
        for name, letters in sequences:
            file.write('>%s\n' % name)
            for i in range(0, len(letters), 80):
                file.write(letters[i:i + 80] + '\n')


def reverse_complement(letters):
    return letters[::-1].translate(COMPLEMENTS)


def cut_at_random_places(sequences, rng, change_strand=False):
    """Gives a random start to all the sequences and, if chosen, also converts around half of them to the opposite strand"""
    result = []
    for name, letters in sequences:
        start = rng.randrange(len(letters))
        letters = letters[start:] + letters[:start]
        if change_strand and rng.random() < 0.5:
            letters = reverse_complement(letters)
        result.append((name, letters))
    return result


# ------------------------------------------------------------------
# GenBank
# ------------------------------------------------------------------

def read_accessions(name):
    with open(os.path.join(FOLDER, 'accessions', name + '.txt')) as file:
        return file.read().split()


def download_from_genbank(accessions, record_type, batch_size=50):
    """
    Downloads the records that do not exist yet in the folder of the downloads, and returns the filename of each one.
    The type is 'fasta' for the sequence, or 'ft' for the table with the positions of the genes.
    """
    os.makedirs(DOWNLOADS, exist_ok=True)
    filenames = {accession: os.path.join(DOWNLOADS, accession + '.' + record_type) for accession in accessions}
    missing = [accession for accession in accessions if not os.path.exists(filenames[accession])]
    for i in range(0, len(missing), batch_size):
        batch = missing[i:i + batch_size]
        print('Downloading from GenBank: %d of %d records (%s)' % (i + len(batch), len(missing), record_type), file=sys.stderr)
        parameters = {'db': 'nuccore', 'id': ','.join(batch), 'rettype': record_type, 'retmode': 'text'}
        for attempt in range(1, 5):
            try:
                with urllib.request.urlopen(GENBANK_URL, urllib.parse.urlencode(parameters).encode(), timeout=300) as answer:
                    text = answer.read().decode('latin-1')
                records = split_records(text)
                if all(accession in records for accession in batch):
                    break
                problem = 'some records are missing in the answer'
            except OSError as error:
                problem = str(error)
            if attempt == 4:
                stop('the download failed (%s), please try again later' % problem)
            time.sleep(5 * attempt)
        for accession in batch:
            temporary = filenames[accession] + '.part'
            with open(temporary, 'w', encoding='latin-1') as file:
                file.write(records[accession])
            os.replace(temporary, filenames[accession])  # so that a file is never incomplete
        time.sleep(0.5)  # GenBank does not allow more than 3 requests per second
    return filenames


def split_records(text):
    """Separates the records of the answer by accession number"""
    records = {}
    for record in ('\n' + text).split('\n>')[1:]:
        title = record.split('\n', 1)[0]
        name = title.split()[1] if title.startswith('Feature ') else title.split()[0]
        parts = [part for part in name.split('|') if '.' in part] or [name]
        records[parts[-1]] = '>' + record.strip('\n') + '\n'
    return records


def download_genomes(name):
    """Returns all the sequences of one of the lists of accession numbers, using only these numbers as names"""
    accessions = read_accessions(name)
    filenames = download_from_genbank(accessions, 'fasta')
    return [(accession, read_fasta(filenames[accession])[0][1]) for accession in accessions]


class Feature:
    """Annotated gene, with positions that start at 1 (if it is in the opposite strand, the start is larger than the end)"""

    def __init__(self, start, end, kind):
        self.start, self.end, self.kind = start, end, kind
        self.gene, self.product = '', ''

    @property
    def strand(self):
        return 1 if self.start <= self.end else -1


def read_features(filename):
    features = []
    with open(filename, encoding='latin-1') as file:
        for line in file:
            fields = line.rstrip('\n').split('\t')
            if len(fields) >= 3 and fields[0] and fields[2]:
                features.append(Feature(int(fields[0].strip('<>^')), int(fields[1].strip('<>^')), fields[2]))
            elif len(fields) >= 5 and features:
                if fields[3] == 'gene':
                    features[-1].gene = fields[4]
                elif fields[3] == 'product' and not features[-1].product:
                    features[-1].product = fields[4]
    return features


# ------------------------------------------------------------------
# Execution of other programs
# ------------------------------------------------------------------

def read_maximum_memory(process_id):
    """Returns the maximum memory that a running process has used so far, in MB (only on Linux)"""
    try:
        with open('/proc/%d/status' % process_id) as file:
            return max([int(line.split()[1]) / 1024 for line in file if line.startswith('VmHWM')] or [0])
    except OSError:
        return 0


class Execution:
    """Runs a program, and saves its output, time (in seconds) and maximum memory (in MB)"""

    def __init__(self, command, output_filename=None, can_fail=False):
        with tempfile.TemporaryFile() as output, tempfile.TemporaryFile() as errors:
            start = time.time()
            process = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=output, stderr=errors)
            self.memory = 0
            while process.poll() is None:
                self.memory = max(self.memory, read_maximum_memory(process.pid))
                time.sleep(0.005)
            self.time = time.time() - start
            output.seek(0)
            self.output = output.read()
            errors.seek(0)
            if process.returncode != 0 and not can_fail:
                message = (self.output[-1000:] + errors.read()[-1000:]).decode('latin-1')
                stop('the command "%s" failed:\n%s' % (' '.join(command), message))
        if output_filename:
            with open(output_filename, 'wb') as file:
                file.write(self.output)
        self.output = self.output.decode('latin-1')


class Rotation:
    """Runs csa-mem, and reads the new first position, strand and mark of each sequence (there are none if it did not find any common blocks)"""

    def __init__(self, filename, output_filename, options=(), can_fail=False):
        execution = Execution([find_program('csa-mem'), *options, '-o', output_filename, filename], can_fail=can_fail)
        self.time, self.memory = execution.time, execution.memory
        self.starts, self.strands, self.is_uncertain = [], [], []
        if can_fail and 'No blocks common to all the sequences' in execution.output:
            return
        for line in execution.output.split('New first position of each sequence:\n')[1].split('\n'):
            fields = line.split('\t')
            if len(fields) != 2 or not fields[0].strip().isdigit():
                break
            self.starts.append(int(fields[0]))
            marks = fields[1].split(' ')
            self.strands.append(-1 if '(-)' in marks else 1)
            self.is_uncertain.append('(?)' in marks)


# ------------------------------------------------------------------
# Results
# ------------------------------------------------------------------

def get_alignment_statistics(filename):
    """Returns the number of columns, the mean identity (in relation to the smallest sequence of each pair) and the number of conserved columns"""
    sequences = [letters for _, letters in read_fasta(filename)]
    if len(set(len(letters) for letters in sequences)) != 1:
        stop('the sequences of the alignment <%s> do not have the same size' % filename)
    num_equal_pairs, num_conserved = 0, 0
    for column in zip(*sequences):
        for letter in set(column):
            if letter != '-':
                count = column.count(letter)
                num_equal_pairs += count * (count - 1) // 2
                if count == len(sequences):
                    num_conserved += 1
    sizes = sorted(len(letters) - letters.count('-') for letters in sequences)
    num_pairs = sum(size * (len(sizes) - 1 - i) for i, size in enumerate(sizes))
    return len(sequences[0]), 100.0 * num_equal_pairs / num_pairs, num_conserved


def show_table(title, header, rows, filename):
    """Prints a table and saves it in the folder of the results"""
    texts = [header] + [[('%.1f' % cell if isinstance(cell, float) else str(cell)) for cell in row] for row in rows]
    widths = [max(len(row[i]) for row in texts) for i in range(len(header))]
    print('\n' + title)
    for row in texts:
        print('  '.join(text.ljust(width) if i == 0 else text.rjust(width) for i, (text, width) in enumerate(zip(row, widths))))
    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(RESULTS, filename), 'w') as file:
        file.writelines('\t'.join(row) + '\n' for row in texts)
    print('(saved in %s)' % os.path.relpath(os.path.join(RESULTS, filename)))
