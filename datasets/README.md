# Data sets

These are the sequences used in the thesis and in the paper of CSA-MEM. All of them come from GenBank. The first three files were also used to test other similar programs (CSA, Cyclope, BEAR and MARS).

| File | Sequences | Contents |
| --- | ---: | --- |
| [Mammals.txt](Mammals.txt) | 12 | Mitochondrial genomes of mammals |
| [Primates.txt](Primates.txt) | 16 | Mitochondrial genomes of primates |
| [Set3.txt](Set3.txt) | 19 | The same 16 primates, and also a crocodile, a chicken and a fruit fly |
| [viruses.txt](viruses.txt) | 9 | Circular DNA viruses found in feces of pigs ([Fehér et al., 2021](https://doi.org/10.3390/microorganisms9071426)). Except for the strains of the same virus, they have almost no similarity to each other, and all of them already start at the origin of replication |
| [ecolis.txt](ecolis.txt) | 3 | The chromosome and the two plasmids of one strain of *Escherichia coli* (CP062771.1, CP062772.1 and CP062773.1) |

The file `ecolis.txt` is not a family of related sequences, because a chromosome and its plasmids do not have the same genes. So, `csa-mem` correctly reports that they have nothing in common. The 35 chromosomes of *Escherichia coli* that are used to test the program with larger genomes are too large to be here, but the script [bacteria.py](../reproduce/bacteria.py) downloads them.

## Species

| Mammals.txt | | Primates.txt and Set3.txt | |
| --- | --- | --- | --- |
| NC_000891 | *Ornithorhynchus anatinus* (platypus) | NC_001643 | *Pan troglodytes* (chimpanzee) |
| NC_001567 | *Bos taurus* (cow) | NC_001644 | *Pan paniscus* (bonobo) |
| NC_001569 | *Mus musculus* (mouse) | NC_001646 | *Pongo pygmaeus* (Bornean orangutan) |
| NC_001601 | *Balaenoptera musculus* (blue whale) | NC_001807 | *Homo sapiens* (human) |
| NC_001640 | *Equus caballus* (horse) | NC_001992 | *Papio hamadryas* (baboon) |
| NC_001794 | *Osphranter robustus* (wallaroo) | NC_002082 | *Hylobates lar* (gibbon) |
| NC_001807 | *Homo sapiens* (human) | NC_002083 | *Pongo abelii* (Sumatran orangutan) |
| NC_002008 | *Canis lupus familiaris* (dog) | NC_002763 | *Cebus albifrons* (capuchin) |
| NC_002009 | *Artibeus jamaicensis* (fruit bat) | NC_002765 | *Nycticebus coucang* (slow loris) |
| NC_003040 | *Episoriculus fumidus* (shrew) | NC_002811 | *Cephalopachus bancanus* (tarsier) |
| NC_004026 | *Macroscelides proboscideus* (elephant shrew) | NC_004025 | *Lemur catta* (ring-tailed lemur) |
| NC_004028 | *Lepus europaeus* (hare) | NC_005943 | *Macaca mulatta* (rhesus macaque) |
| | | NC_006900 | *Trachypithecus obscurus* (leaf monkey) |
| | | NC_008217 | *Presbytis melalophos* (leaf monkey) |
| | | NC_009748 | *Chlorocebus tantalus* (tantalus monkey) |
| | | NC_011120 | *Gorilla gorilla gorilla* (gorilla) |
| | | NC_008142 (only in Set3) | *Crocodylus niloticus* (crocodile) |
| | | NC_001323 (only in Set3) | *Gallus gallus* (chicken) |
| | | NC_001709 (only in Set3) | *Drosophila melanogaster* (fruit fly) |
