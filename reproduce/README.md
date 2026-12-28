# Reproducing the results

These scripts repeat all the results of the [main page](../README.md#results). They download the genomes from GenBank, run `csa-mem`, and show the results in tables, that are also saved in the folder `results`.

## Preparation

First, compile the program in the main folder (`make`). The scripts need Python 3.7 or later, without any other packages. [MAFFT](https://mafft.cbrc.jp/alignment/software/) and [ClustalW](https://bioconda.github.io/recipes/clustalw/README.html) are only needed for the alignments. With conda, everything can be installed with:

```bash
conda env create -f reproduce/environment.yml
conda activate csa-mem
make
```

## Scripts

| Command | What it does | Time |
| --- | --- | --- |
| `python3 reproduce/thesis_datasets.py` | Aligns the data sets of the thesis with MAFFT, before and after using CSA-MEM, and with random starts | 12 minutes |
| `python3 reproduce/thesis_datasets.py --aligner clustalw --random 2` | The same with ClustalW, that was used in the thesis | 16 minutes |
| `python3 reproduce/mitochondrial_genomes.py --gene tRNA-Phe --gene COX1 --gene CYTB --gene ND6` | Checks the positions of 639 mitochondrial genomes with their annotated genes | 9 minutes |
| `python3 reproduce/mitochondrial_genomes.py suina --align sarcopterygii` | Aligns the largest set of mitochondrial genomes with MAFFT | 15 minutes |
| `python3 reproduce/bacteria.py` | Checks the positions of 35 chromosomes of *Escherichia coli* | 3 minutes |
| `python3 reproduce/simulated_genomes.py` | Checks the positions of families of simulated genomes, that are more and more different | 1 minute |

The times are from a computer with 20 threads, and do not include the first download of the genomes (15 MB for the mitochondria and 230 MB for the bacteria). The alignments use up to 10 GB of memory. All the scripts have more options (`--help`).

The folder [expected](expected) has the tables that we obtained with version 1.0.0. The positions chosen by CSA-MEM must be exactly the same. The alignments can have small differences with other versions of MAFFT and ClustalW.

## Data sets of the thesis

*As downloaded* are the original files of the folder [datasets](../datasets/README.md). With *random starts*, all the sequences were cut at random places, and CSA-MEM always creates the same file from all of them. Identity is the mean percentage of equal letters between all the pairs of sequences, and the conserved columns are the ones with the same letter in all the sequences.

With MAFFT 7.526 (`--nuc`):

| Data set | Version | Columns | Identity (%) | Conserved columns |
| --- | --- | ---: | ---: | ---: |
| Primates | as downloaded | 18,253 | 76.6 | 7,132 |
| Primates | after CSA-MEM | 17,668 | 77.0 | 7,161 |
| Primates | random starts (average of 3) | 31,430 | 54.1 | 1,288 |
| Mammals | as downloaded | 19,917 | 71.2 | 6,657 |
| Mammals | after CSA-MEM | 19,364 | 71.7 | 6,671 |
| Mammals | random starts (average of 3) | 32,838 | 49.9 | 1,356 |
| Set3 | as downloaded | 26,172 | 69.3 | 2,882 |
| Set3 | after CSA-MEM | 22,243 | 70.6 | 3,535 |
| Set3 | random starts (average of 3) | 36,490 | 48.8 | 638 |
| viruses | as downloaded | 4,423 | 50.5 | 355 |
| viruses | after CSA-MEM | 4,424 | 50.5 | 350 |
| viruses | random starts (average of 3) | 6,304 | 37.8 | 121 |

With ClustalW 2.1, including its alignment scores:

| Data set | Version | Score | Columns | Identity (%) | Conserved columns |
| --- | --- | ---: | ---: | ---: | ---: |
| Primates | as downloaded | 10,415,938 | 18,032 | 76.5 | 7,123 |
| Primates | after CSA-MEM | 10,475,982 | 17,446 | 77.0 | 7,155 |
| Primates | random starts (average of 2) | 7,050,480 | 32,470 | 51.8 | 850 |
| Mammals | as downloaded | 5,066,485 | 19,221 | 71.1 | 6,636 |
| Mammals | after CSA-MEM | 5,069,191 | 18,619 | 71.6 | 6,625 |
| Mammals | random starts (average of 2) | 3,464,205 | 30,720 | 49.4 | 1,274 |
| Set3 | as downloaded | 12,942,208 | 19,964 | 69.4 | 2,447 |
| Set3 | after CSA-MEM | 13,093,150 | 20,141 | 70.4 | 3,149 |
| Set3 | random starts (average of 2) | 8,906,990 | 33,234 | 47.8 | 306 |
| viruses | as downloaded | 273,862 | 3,966 | 51.3 | 357 |
| viruses | after CSA-MEM | 273,914 | 3,967 | 51.2 | 348 |
| viruses | random starts (average of 2) | 195,884 | 5,200 | 37.5 | 129 |

## Comparison with other programs

The thesis compared the scores that ClustalW gives to the alignments of the sequences rotated by several programs. We did not run the other programs again, so their values, and the ones of the first version of CSA-MEM, are the ones of the thesis:

| Data set | CSA-MEM 1.0.0 | CSA-MEM (thesis) | CSA | Cyclope | MARS |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primates | **10,475,982** | 10,474,101 | 10,471,600 | 10,472,551 | 10,468,302 |
| Mammals | **5,069,191** | 5,067,971 | 5,049,488 | 5,020,605 | 5,033,469 |
| Set3 | 13,093,150 | 13,116,753 | 12,942,609 | **13,132,115** | 13,031,632 |
| viruses | 273,914 | 273,560 | 248,401 | **276,949** | 257,741 |

The differences between the programs are small: less than 1.5% in the mitochondria. What makes a large difference is using sequences that start at different places, as shown by the random starts in the tables above.

## Mitochondrial genomes

These 10 sets have 639 different genomes, from sets of similar species (`suina`) to very different ones (`sarcopterygii`, with mammals, birds, reptiles, amphibians and fishes). The set `all_in_one` has all of them in a single file. The lists of accession numbers, in the folder [accessions](accessions), come from the tests of [PandiA](https://github.com/grenaud/pandia) ([preprint](https://doi.org/10.64898/2026.12.17.774946)).

CSA-MEM does not use any annotations, so the annotated genes of GenBank show if its results are right. A genome is in the *same place* as the others of its set if at least two of its genes are at the usual distance from the new start (up to 150 letters, because the sizes of the genes and of the spaces between them are not the same in all the species). It was also repeated after changing the starts and the strands of the genomes at random.

| Set | Genomes | Opposite strand | Same place | Marked (?) | Same place (random starts and strands) | Time (s) | Memory (MB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| suina | 8 | 0 | 8 of 8 | 0 | 8 of 8 | 0.6 | 4.8 |
| apes6 | 6 | 0 | 6 of 6 | 0 | 6 of 6 | 0.2 | 4.5 |
| animals10 | 10 | 1 | 10 of 10 | 0 | 10 of 10 | 0.5 | 4.7 |
| mammals22 | 22 | 0 | 21 of 21 | 0 | 21 of 21 | 1.1 | 6.2 |
| hominoidea | 18 | 0 | 18 of 18 | 0 | 18 of 18 | 0.7 | 5.7 |
| haplorrhini | 134 | 0 | 134 of 134 | 0 | 134 of 134 | 7.4 | 16.5 |
| eutheria | 115 | 0 | 115 of 115 | 0 | 115 of 115 | 6.9 | 15.2 |
| mammalia | 111 | 3 | 111 of 111 | 0 | 111 of 111 | 7.5 | 14.2 |
| tetrapoda | 123 | 0 | 123 of 123 | 4 | 123 of 123 | 8.2 | 14.4 |
| sarcopterygii | 136 | 2 | 136 of 136 | 1 | 136 of 136 | 9.1 | 15.3 |
| all_in_one | 639 | 6 | 638 of 638 | 23 | 638 of 638 | 46.6 | 27.4 |

With `-s`, the position chosen in each genome is compared with the annotated start of the gene:

| Gene | Files | Genomes | Exact start | Up to 15 letters away | Farther | Farther and not marked | Marked (?) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| tRNA-Phe | 10 sets | 682 | 635 | 41 | 6 | 5 | 2 |
| tRNA-Phe | all_in_one | 638 | 601 | 33 | 4 | 4 | 0 |
| COX1 | 10 sets | 682 | 541 | 141 | 0 | 0 | 0 |
| COX1 | all_in_one | 638 | 618 | 20 | 0 | 0 | 0 |
| CYTB | 10 sets | 682 | 605 | 74 | 3 | 3 | 0 |
| CYTB | all_in_one | 638 | 571 | 65 | 2 | 2 | 0 |
| ND6 | 10 sets | 680 | 546 | 53 | 81 | 1 | 120 |
| ND6 | all_in_one | 636 | 524 | 38 | 74 | 1 | 110 |

In the *ND6*, almost all the ones that are farther were marked. In many of these species, this gene is in another part of the genome. In the 10 sets, the 5 positions of the tRNA-Phe that are farther and not marked were checked one by one: in 2 genomes the annotation is wrong, and the other 3 have a second copy of this gene, or of a part of it.

This is the alignment of the largest set with MAFFT, before and after using CSA-MEM:

| Set | Version | Genomes | Columns | Identity (%) | Conserved columns | Time (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| sarcopterygii | as deposited | 136 | 42,687 | 62.6 | 554 | 541.9 |
| sarcopterygii | after CSA-MEM | 136 | 32,669 | 64.7 | 3,115 | 352.0 |

## Bacteria

35 complete chromosomes of *Escherichia coli*:

| Start | Genomes | Base pairs | Marked (?) | At the annotated start of dnaA | Time (s) | Memory (MB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| automatic | 35 | 176,163,993 | 0 | - | 56.7 | 98.3 |
| dnaA | 35 | 176,163,993 | 0 | 35 of 35 | 84.7 | 89.3 |

## Simulated genomes

Here, the evolution of the mitochondrial genomes is simulated, and so the right answers are known. Each row has 30 families with 15 genomes. In some families, all the regions of the genome change at similar rates, and in the others some regions are much more conserved, as in the real genomes. The *different letters* are the mean percentage of differences between the first genome and the others:

| Rate of changes | Different letters (%) | Genomes | Right | Right but marked (?) | Wrong and marked (?) | Wrong and not marked | Without common blocks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| similar in all the regions | 8.0 | 420 | 420 | 0 | 0 | 0 | 0 |
| similar in all the regions | 14.8 | 420 | 420 | 0 | 0 | 0 | 0 |
| similar in all the regions | 20.8 | 420 | 420 | 0 | 0 | 0 | 0 |
| similar in all the regions | 26.1 | 420 | 420 | 0 | 0 | 0 | 0 |
| similar in all the regions | 30.5 | 420 | 394 | 14 | 11 | 1 | 0 |
| similar in all the regions | 34.6 | 420 | 361 | 24 | 34 | 1 | 0 |
| some regions are conserved | 12.6 | 420 | 420 | 0 | 0 | 0 | 0 |
| some regions are conserved | 22.8 | 420 | 420 | 0 | 0 | 0 | 0 |
| some regions are conserved | 31.4 | 420 | 420 | 0 | 0 | 0 | 0 |
| some regions are conserved | 40.0 | 420 | 420 | 0 | 0 | 0 | 0 |
| some regions are conserved | 46.6 | 420 | 419 | 1 | 0 | 0 | 0 |
| some regions are conserved | 50.4 | 420 | 420 | 0 | 0 | 0 | 0 |

The automatic start needs matches that exist in all the genomes, so it is more difficult when there are more genomes. For example, with families of 50 genomes that change at similar rates in all the regions (`--genomes 50 --families 8`), some positions were already wrong with 16% of different letters, but almost all of them had the mark `(?)`. The families with conserved regions were always right.

## Automatic tests

`make test` runs other tests with thousands of random sequences, where the right answers are known, and takes about one minute. They compare the results with much simpler (and slower) programs, and check if the program is able to find the original positions after changing, removing, adding and inverting parts of the sequences.
