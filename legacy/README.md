# Old files

These files were used while the thesis was being written. They are not used by CSA-MEM anymore, and are kept only as a record:

| File | What it did | What replaced it |
| --- | --- | --- |
| [csaCut.c](csaCut.c), [findingCutFinal.h](findingCutFinal.h), [Reads.h](Reads.h), [Trie.h](Trie.h) | Searched for the best chain of common blocks, and showed the place where each sequence should be cut | [src/rotation.c](../src/rotation.c) |
| [make_circular.py](make_circular.py) | Rotated the sequences using positions written by hand, or cut them at random places | `csa-mem` and [reproduce/thesis_datasets.py](../reproduce/thesis_datasets.py) |
| [make_circular_only_1.py](make_circular_only_1.py) | The same, for the viruses | `csa-mem` |
| [memusgpid.py](memusgpid.py) | Measured the memory used by a process | [reproduce/common.py](../reproduce/common.py) |
