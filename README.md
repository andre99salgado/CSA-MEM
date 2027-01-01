# CSA-MEM

[![tests](https://github.com/andre99salgado/CSA-MEM/actions/workflows/test.yml/badge.svg)](https://github.com/andre99salgado/CSA-MEM/actions/workflows/test.yml)

CSA-MEM prepares **circular** DNA sequences (mitochondria, plasmids, bacterial chromosomes, circular viruses, etc.) for multiple sequence alignment: it rotates them so that all of them start at the same place.

![The regions of three circular genomes are in different columns when each genome is cut at a different place, and in the same columns after CSA-MEM](docs/images/overview.svg)

A circular sequence has no beginning, so it has to be cut somewhere to be saved in a FASTA file, and not everyone cuts it at the same place. But programs like MAFFT, ClustalW or MUSCLE expect that all the sequences start at the same place, and create bad alignments when they do not. CSA-MEM creates a new FASTA file where all the sequences start at the same place, and are in the same strand. This new file can be aligned with any of those programs.

- **No annotations are needed.** The place is chosen automatically, using the exact matches that exist in all the sequences. You can also [choose it](#choosing-the-start): a position, or a gene like *dnaA*.
- **It is fast.** 639 mitochondrial genomes take 47 seconds, and 35 chromosomes of *Escherichia coli* (176 million base pairs) take one minute. Both need less than 100 MB of memory.
- **It tells you when it is not sure.** The sequences that should be checked are marked in the results.

## Installation

CSA-MEM works on Linux and macOS (on Windows, use WSL). There are two ways to install it.

### With conda

The package is in [Bioconda](https://bioconda.github.io), and nothing has to be compiled:

```bash
conda install -c conda-forge -c bioconda csa-mem
```

### From the source code

It only needs a C compiler and `make`:

```bash
git clone https://github.com/andre99salgado/CSA-MEM.git
cd CSA-MEM
make
sudo make install
```

The last command is optional. It copies the program to `/usr/local/bin`, so that you can use `csa-mem` in any folder. If you do not have administrator permissions, use `make install PREFIX=$HOME/.local` instead. If you prefer not to install it, write `./csa-mem` instead of `csa-mem` in the examples below.

## Quick start

This example uses a file of this repository. If you installed CSA-MEM with conda, [download the repository](https://github.com/andre99salgado/CSA-MEM/archive/refs/heads/main.zip) first, and run the commands inside its folder:

```bash
csa-mem datasets/Primates.txt
mafft --auto datasets/Primates-rotated.fasta > Primates-aligned.fasta
```

The first command rotates the 16 mitochondrial genomes of the first file, and shows the position of each original sequence that is now its first one:

```
[...]
> New first position of each sequence:
      2352	NC_001643
      2354	NC_001644
      2355	NC_001646
      2935	NC_001807
[...]
> Saving rotated sequences to <datasets/Primates-rotated.fasta> ... OK
> Done! (16 sequences)
```

The second command aligns the new file with [MAFFT](https://mafft.cbrc.jp/alignment/software/), but you can use any other program. To do both steps with a single command, use `./run_circular.sh datasets/Primates.txt`.

Your sequences can be all in the same FASTA file or in several ones (`csa-mem -o all.fasta genome1.fasta genome2.fasta`). Each sequence must be a complete circular molecule, and all of them must be of the same kind: for example, do not put chromosomes and plasmids in the same file.

## Choosing the start

The place chosen automatically is the best one for the alignment, but it can be in the middle of a gene. With the option `-s`, you decide where all the sequences start:

| Command | Start of all the sequences |
| --- | --- |
| `csa-mem -s 1 genomes.fasta` | where the first sequence already starts |
| `csa-mem -s 577 genomes.fasta` | position 577 of the first sequence |
| `csa-mem -s dnaA genomes.fasta` | gene *dnaA*, for bacterial chromosomes |
| `csa-mem -s tRNA-Phe genomes.fasta` | gene of the tRNA-Phe, for mitochondria of vertebrates |
| `csa-mem -s COX1 genomes.fasta` | gene *COX1*, for mitochondria of any animals |
| `csa-mem -s gene.fasta genomes.fasta` | the gene of this file, which can have versions of several species |
| `csa-mem -s NANTATTAC genomes.fasta` | these letters (at least 8), like the origin of replication of many circular viruses |

The gene does not have to be equal to the one of your sequences, because it is found even with 40% of different letters. If it is in the opposite strand, all the sequences are converted to that strand. The genes *dnaA*, *COX1* and tRNA-Phe are already included in the program, with [versions from many species](genes/README.md).

With this option, each sequence is only compared with the first one, so it also works when there is nothing common to all of them.

## Options

| Option | Description |
| --- | --- |
| `-o <file>` | Name of the output file. By default, it is the name of the first input file, but ending in `-rotated.fasta`. |
| `-s <start>` | Place where all the sequences should start (see [above](#choosing-the-start)). |
| `-b <file>` | Also saves the matches that exist in all the sequences and were used to choose the place, one per line: its size, and its position in each one of the original sequences (starting at 1). It cannot be used together with `-s`. |
| `-l <size>` | Minimum size of the matches. By default, it is calculated from the size of the sequences. A smaller value can find more matches in very different sequences, but it is slower, and most of those matches only exist by chance. |
| `-h`, `-v` | Show the help or the version. |

## Understanding the results

Some sequences can have a mark after their names in the list of new positions:

- `(-)`: the sequence was in the opposite strand, so its reverse complement was saved. In the output file, `(reverse complement)` was added to its name.
- `(?)`: the position is less certain, because that part of the sequence is not similar enough to the others, or is inside a repeat. Check these sequences: some of them might not be related to the others.

The first sequence is the reference. It keeps its strand (except if the chosen gene is in the opposite one), and the others are converted to the same strand. The result does not depend on where the sequences were cut in the input files.

## Results

These are the alignments of MAFFT 7.526 before and after using CSA-MEM. A better alignment usually has fewer columns, because it needs fewer gaps, and more conserved columns, which are the ones that have the same letter in all the sequences:

| Data set | Sequences | Columns before | Columns after | Conserved before | Conserved after |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mitochondria of 12 mammals | 12 | 19,917 | 19,364 | 6,657 | 6,671 |
| Mitochondria of 16 primates | 16 | 18,253 | 17,668 | 7,132 | 7,161 |
| The same 16 primates and 3 distant animals | 19 | 26,172 | 22,243 | 2,882 | 3,535 |
| Mitochondria of vertebrates (Sarcopterygii) | 136 | 42,687 | 32,669 | 554 | 3,115 |
| Circular viruses, most of them unrelated | 9 | 4,423 | 4,424 | 355 | 350 |

How much is gained depends on the original files. Most of the mammals and primates already started at the same gene, and all the viruses did, so there was little or nothing to improve there. If the 16 primates are cut at random places, their alignments have around 31,400 columns and only 1,300 conserved ones, and CSA-MEM recovers exactly the same alignment of the table.

The positions were also compared with the genes annotated in GenBank. In 639 mitochondrial genomes, from mammals to fishes, the automatic start was at the same place in all the annotated ones (638). In 35 chromosomes of *Escherichia coli*, the option `-s dnaA` always found the right start of this gene. All these tests, and the comparison with other programs, are in the folder [reproduce](reproduce/README.md).

## Common problems

- **`No blocks common to all the sequences were found`**: the sequences are too different, or some of them are not related to the others. Remove the ones that do not belong there, or use the option `-s` (for example, `-s 1`).
- **Many sequences have the mark `(?)`**: choose a start inside a more conserved region with the option `-s`, like the gene of the 16S rRNA.
- **`The gene chosen as the start was not found in the first sequence`**: use the same gene from a closer species, or choose a position.
- **`Compressed files are not supported`**: decompress the file first (`gunzip -k genomes.fasta.gz`).

If you find another problem, please [open an issue](https://github.com/andre99salgado/CSA-MEM/issues) with the command and the files that you used.

## Limitations

- For the automatic start, there must be exact matches common to all the sequences. In [simulated families](reproduce/README.md#simulated-genomes) of 15 mitochondrial genomes, all the positions were right with up to 26% of different letters, or even with 50% when some regions were more conserved than others, as in the real genomes. With more differences or more genomes some positions were wrong, but almost all of these had the mark `(?)`.
- The sequences are only rotated. If some of them have large inversions or translocations, those parts will still be in a different order, and a regular alignment program will not align them.

## How it works

![The four steps of CSA-MEM: find the exact matches, keep the common blocks, find the heaviest chain, and cut all the sequences](docs/images/steps.svg)

1. The circular FM-Index of the first sequence is used to find all the maximal exact matches (MEMs) between it and each one of the others, including the ones that go from the end to the beginning of the sequences.
2. The parts of the first sequence that have matches in all the others are the *common blocks*.
3. The heaviest chain of common blocks that are in the same circular order, and at similar distances, in all the sequences is found.
4. All the sequences are cut at the beginning of that chain.

Each algorithm is explained with figures and examples in [docs/how-it-works.md](docs/how-it-works.md). The matches are found with a new version of [slaMEM](https://github.com/fjdf/slaMEM) that supports circular sequences. It is also compiled by `make` and can be used alone, as explained in [docs/slamem.md](docs/slamem.md).

## Folders

| Folder | Contents |
| --- | --- |
| [src](src) | Source code of `csa-mem` and `slaMEM` |
| [tests](tests) | Automatic tests. To run them, use `make test` (it needs Python 3 and takes about one minute) |
| [datasets](datasets/README.md) | Sequences used in the thesis and in the paper |
| [reproduce](reproduce/README.md) | Scripts that repeat all the results |
| [genes](genes/README.md) | Genes that can be used as the start |
| [docs](docs) | More documentation |
| [bioconda](bioconda/README.md) | Bioconda recipe, and how to publish a new version |
| [legacy](legacy/README.md) | Old files that are not used anymore |

What changed since the version of the thesis is in [CHANGELOG.md](CHANGELOG.md).

## Citation

If you use CSA-MEM, please cite:

> Salgado, A., Fernandes, F., Freitas, A.T. (2023). CSA-MEM: Enhancing Circular DNA Multiple Alignment Through Text Indexing Algorithms. In: *Bioinformatics Research and Applications. ISBRA 2023*. Lecture Notes in Computer Science, vol 14248, pp. 509–517. Springer, Singapore. https://doi.org/10.1007/978-981-99-7074-2_41

And, if you use `slaMEM` alone:

> Fernandes, F., Freitas, A.T. (2014). slaMEM: efficient retrieval of maximal exact matches using a sampled LCP array. *Bioinformatics*, 30(4), 464–471. https://doi.org/10.1093/bioinformatics/btt706

## Authors and acknowledgements

CSA-MEM was developed by André Salgado in an MSc thesis at Instituto Superior Técnico, Universidade de Lisboa, supervised by Ana Teresa Freitas and with the mentorship of Francisco Fernandes, the author of slaMEM. It was supported by Fundação para a Ciência e a Tecnologia (FCT), with the projects PRELUNA (PTDC/CCIINF/4703/2021) and UIDB/50021/2020.

## License

[GNU General Public License v3.0](LICENSE)
