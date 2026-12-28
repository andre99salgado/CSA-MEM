# slaMEM

slaMEM finds all the *maximal exact matches* (MEMs) between one or more reference sequences and other sequences. It was created by Francisco Fernandes and Ana Teresa Freitas, and the original version is in https://github.com/fjdf/slaMEM.

CSA-MEM uses it to find the matches, and this repository has a new version (0.9.0) that supports circular sequences. `make` compiles it together with `csa-mem`, but `make install` does not install it, because it has the same name as the original one. If you want to install this version, use `make install-slamem`.

## Usage

```bash
./slaMEM -q -l 15 -o matches.txt reference.fasta queries.fasta
```

The first file has the reference(s), and all the others have the queries. For each query, the output file has one line for each match, with its position in the reference, its position in the query (both start at 1), and its size:

```
>query1
4521	4498	17
4602	4579	32
```

If there is more than one reference, the name of the reference is at the beginning of each line. If the reverse strand of the queries is also used (`-b`), its matches come after a second header with the name of the query and `Reverse`.

## Options

| Option | Description |
| --- | --- |
| `-mem` | Finds all the MEMs (default). |
| `-mam` | Finds only the matches that exist once in the reference. |
| `-l <size>` | Minimum size of the matches (default: 20). |
| `-o <file>` | Name of the output file (default: name of the reference file, but ending in `-mems.txt`). |
| `-b` | Uses both strands of the queries. |
| `-q` | Circular mode: the matches can go from the end to the beginning of the sequences. It needs a single reference. |
| `-k` | Saves only the parts of the matches that are common to all the queries. |
| `-n` | Removes the `N` letters from the sequences. |
| `-m <size>` | Ignores the sequences that are smaller than this. |
| `-r <text>` | Uses only the references that have this text in their names. |
| `-e` | Compares the sequences of a single file with each other. |
| `-z <file>` | Saves the names of the queries without any matches in this file. |
| `-v <mems_file>` | Creates an image with the matches of this file: `./slaMEM -v matches.txt reference.fasta queries.fasta`. |

## Differences from the original version

New options: `-q`, `-k`, `-e` and `-z`.

Errors that also exist in the original version, and were corrected here:

- It wrote outside its memory if the reference had less than 640 letters.
- Some matches were wrong or missing if the size of the reference plus one was a multiple of 32.
- It read memory that was not initialized, and in rare cases this could stop the program.
- With `-mam`, it also reported matches that were not unique in the reference.
- `-mem` and `-mam` ignored the argument that came after them.
- In the images, the matches of the reverse strand were drawn in the wrong direction.

In the other cases, both versions find exactly the same matches in linear sequences.
