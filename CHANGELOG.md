# Changelog

## 1.0.0

First version of CSA-MEM that is a complete program: it reads the FASTA files, chooses the start, and saves the rotated sequences. The version used in the thesis had several separate steps, some of them done by hand.

### New

- A single command, `csa-mem`, does everything, for any number of sequences and files.
- All the sequences are considered circular. Before, only the first one was.
- The sequences that are in the opposite strand are detected and converted.
- The positions that are less certain are marked with `(?)`.
- The start can be chosen by the user, with a position, a gene or a small sequence (`-s`). The genes *dnaA*, *COX1* and tRNA-Phe are included.
- The common blocks can be saved in a file (`-b`).
- The minimum size of the matches is calculated automatically.
- The result does not depend on where the sequences were cut in the input files.
- It can be used with bacterial chromosomes. Before, the construction of the circular index needed too much memory for them.
- Automatic tests, scripts that repeat all the results, and a Bioconda recipe.

### Corrected

- The program that chose the place where the sequences are cut (`csaCut`) only showed the positions on the screen, and some of them were wrong, because they were read from memory that was never initialized. This part was written again, and the sequences are now rotated automatically.
- It could not be compiled with version 10 or later of GCC.
- The construction of the circular index never finished if the sequence was an exact repetition of a smaller one, and it used memory outside of its arrays.
- The positions of the matches were the ones of the smallest rotation of the reference, and not the ones of the original sequence.

### slaMEM 0.9.0

- New options for circular sequences (`-q`), for the matches common to all the queries (`-k`), to compare the sequences of a single file (`-e`), and to save the names of the queries without matches (`-z`).
- Several errors that also exist in the original version were corrected. They are listed in [docs/slamem.md](docs/slamem.md#differences-from-the-original-version).

### Other changes

- The source code is now in the folder `src`, and the old files that are not used anymore are in the folder `legacy`.
