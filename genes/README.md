# Genes that can be chosen as the start

With `csa-mem -s dnaA`, `-s COX1` or `-s tRNA-Phe`, all the sequences start at that gene. These genes are included in the program, so the files of this folder are not needed to use them. They show which sequences are used, and where they came from:

| File | Versions | When to use it |
| --- | ---: | --- |
| [dnaA.fasta](dnaA.fasta) | 51 | Bacterial chromosomes. This gene is usually close to the origin of replication, and it is where most of the complete chromosomes start in GenBank |
| [COX1.fasta](COX1.fasta) | 26 | Mitochondria of any animals |
| [tRNA-Phe.fasta](tRNA-Phe.fasta) | 16 | Mitochondria of vertebrates. It is where most of them start in GenBank |

The names of the sequences have the species, the accession number in GenBank, and the first and last positions of the gene. If the first position is larger than the last one, the gene is in the opposite strand.

The program compares all the versions with the first sequence, in both strands, and uses the one with fewer differences. A gene is only accepted if at least 60% of it is equal, and if it is much more similar than what would be expected by chance. If the gene exists in more than one place, or if it is not found, the program shows an error or a warning instead of choosing a wrong place.

## Tests

The files were tested with genomes of species that are not in them, and the results were compared with the annotations of GenBank:

| Gene | Genomes tested | With the gene annotated | Found | Result |
| --- | ---: | ---: | ---: | --- |
| *dnaA* | 47 bacteria | 45 | 45 | All of them inside the right gene, and 27 exactly at its first letter |
| *COX1* | 265 animals | 263 | 262 | 255 up to 15 letters from the annotated start, and the others up to 87 |
| tRNA-Phe | 120 vertebrates | 119 | 118 | 117 exactly at its first letter, and the other one up to 15 letters from it |

The *COX1* that was not found belongs to a squid that has two copies of this gene. Different annotations of the same gene do not always start at the same letter, mainly in *dnaA*.

## Using other genes

You do not need to change anything here to use another gene. Save it in a FASTA file, and use the name of the file:

```bash
csa-mem -s my_gene.fasta genomes.fasta
```

If the sequences are from very different species, put several versions of the gene in the same file.

To add more versions to the genes that are included in the program, add them to the files of this folder, and compile the program again:

```bash
python3 genes/update_genes.py
make
```
