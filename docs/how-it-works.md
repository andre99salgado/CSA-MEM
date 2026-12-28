# How CSA-MEM works

This page explains the algorithm of CSA-MEM and what changed since the [paper](https://doi.org/10.1007/978-981-99-7074-2_41). The names between parentheses are the files and functions of the source code where each step is implemented.

- [Circular FM-Index](#circular-fm-index)
- [Matches between the first sequence and the others](#matches-between-the-first-sequence-and-the-others)
- [Common blocks](#common-blocks)
- [Heaviest common chain](#heaviest-common-chain)
- [Place where the sequences are cut](#place-where-the-sequences-are-cut)
- [Start chosen by the user](#start-chosen-by-the-user)
- [Differences from the paper](#differences-from-the-paper)
- [References](#references)

## Circular FM-Index

The first sequence is the reference. All the exact matches between it and the other sequences are found with an FM-Index, which is a compressed index of all the suffixes of a text. But a circular sequence has rotations instead of suffixes. The slides of this example are also in [circular-fm-index.pptx](circular-fm-index.pptx):

<img width="1297" alt="Slide 1 of the example of a circular FM-Index" src="https://github.com/andre99salgado/CSA-MEM/assets/61476040/2b3db5b8-3e75-405b-b810-ee5d8d04978a">
<img width="1323" alt="Slide 2 of the example of a circular FM-Index" src="https://github.com/andre99salgado/CSA-MEM/assets/61476040/a2fd7f95-ef86-4ccf-abc1-413ed4eccf93">
<img width="1302" alt="Slide 3 of the example of a circular FM-Index" src="https://github.com/andre99salgado/CSA-MEM/assets/61476040/a5be80e0-ba15-4c09-bc26-09bcec12acd4">
<img width="1300" alt="Slide 4 of the example of a circular FM-Index" src="https://github.com/andre99salgado/CSA-MEM/assets/61476040/8c78ea56-0841-4876-93b5-b940476b3c18">

To create this index in linear time, the program uses the following property: if a text starts at its (alphabetically) smallest rotation, the order of its suffixes is exactly the same as the order of its rotations. So, the reference is first converted to its smallest rotation ([circular.c](../src/circular.c)), the suffixes are sorted with the same fast algorithm that slaMEM already used for linear sequences, and then the terminator symbol is removed from the index ([bwtindex.c](../src/bwtindex.c), [lcparray.c](../src/lcparray.c)).

All the other sequences are also converted to their smallest rotations before being compared. This is why the result does not depend on where they were cut in the input files.

## Matches between the first sequence and the others

The index is used to find all the *maximal exact matches* (MEMs) between the reference and each one of the other sequences ([memsearch.c](../src/memsearch.c)). A MEM is a match that cannot be extended to any of its sides. Both sequences are circular, so a MEM can go from the end to the beginning of any of them.

The minimum size of the MEMs is calculated from the size *n* of the largest sequence, to find even the small conserved regions but not too many matches that exist only by chance. It is around log<sub>4</sub>(*n*) + 1 for small genomes (8 letters for a mitochondrion), and slightly larger for the chromosomes of bacteria (`GetAutomaticMinMemSize`).

If less than half of a sequence is covered by large matches, its reverse complement is also tested. It is used if its heaviest chain of matches is clearly heavier (`SearchMatchesInBestStrand`).

## Common blocks

A common block is a part of the reference that has a match in all the other sequences (`FindCommonBlocks`):

1. The parts of the reference that are covered by the MEMs of all the sequences are marked, and the MEMs are trimmed to these parts.
2. Sometimes, the same part of the reference has matches in several places of another sequence, or the opposite. Then, only the most significant match is kept, so that each position of the reference corresponds to a single position in each sequence. The most significant matches are the ones that belong to the heaviest chain of matches between the two sequences.
3. The parts of the reference that still have a match in all the sequences are the common blocks.

For example, if the reference is `ACGTT` and the other sequences are `CGTT` and `GT`, the only common block is `GT`.

This was the original idea of the algorithm in the thesis, where the largest match was the most significant one:

```
L = NULL
i = 0
for sequence in sequences:
    for prev_MEM, MEM in zip(sequence, sequence[1:]):
        b1 = {prev_MEM.query, prev_MEM.query + prev_MEM.length}
        b2 = {MEM.query, MEM.query + MEM.length}
        if intersection(b1,b2):
            remove_smaller(prev_MEM, MEM)
    sort(sequence, reference)
    for prev_MEM, MEM in zip(sequence, sequence[1:]):
        b1 = {prev_MEM.reference, prev_MEM.reference + prev_MEM.length}
        b2 = {MEM.reference, MEM.reference + MEM.length}
        if intersection(b1,b2):
            remove_smaller(prev_MEM, MEM)
    if i==0:
        L = sequence
    else:
        L = L + sequence
        sort(L, reference)
        Temp_L = NULL
        for prev_MEM, MEM in zip(L, L[1:]):
            b1 = {prev_MEM.reference, prev_MEM.reference + prev_MEM.length}
            b2 = {MEM.reference, MEM.reference + MEM.length}
            if intersection(b1,b2):
                Temp_L = Temp_L + intersection(b1,b2)
        L = Temp_L
    i = i + 1

return heaviest_chain(L)
```

## Heaviest common chain

The *heaviest common increasing subsequence* is the heaviest chain of blocks that are in the same circular order in all the sequences (`FindHeaviestChain`). The weight of a chain is the number of letters of its blocks, minus a cost for the distances between consecutive blocks that are not the same in all the sequences. That cost is small (logarithmic) if the distances are similar, and becomes larger than the weight of the blocks if they are very different.

For example, here the blocks A, B, C and E are chosen, because D is not in the same order in the last sequence:

| Sequence | Order of the blocks |
| --- | --- |
| 1 | **A** **B** **C** D **E** |
| 2 | **A** **B** D **C** **E** |
| 3 | **A** **B** **C** **E** D |

## Place where the sequences are cut

If the chain does not go all around the sequences, they are cut at its first block. If it does, all its blocks could be the first one. The chosen block is the one that is followed, but not preceded, by blocks at the same distances in all the sequences (`SetFirstBlock`). In this way, the most variable region stays at the end of the sequences, where its gaps do not disturb the alignment.

If there are several chains with a similar weight, the chosen one is the one that gives the heaviest chains of matches (*heaviest increasing subsequences*) between the reference and each one of the other sequences, when all of them are cut there (`ChooseChain`).

The new position of a sequence is marked with `(?)` if one of these things happens:

- there are no other matches around it at similar distances, and so the block can be there only by chance;
- it is inside a tandem repeat, and so it can be another copy of the repeat;
- its first block is not part of the heaviest chain of matches between that sequence and the reference;
- cutting the sequence at some other random place is not worse.

## Start chosen by the user

With the option `-s`, there do not have to exist any common blocks, because each sequence is only compared with the first one (`FindChosenRotation`):

1. If the start is a gene, it is searched in both strands of the first sequence with the algorithm of Myers, which finds the place with fewer differences (letters that are different, missing or extra), up to 40% of the size of the gene ([alignment.c](../src/alignment.c)). To be sure that this similarity does not exist only by chance, it must have clearly fewer differences than the same gene written backwards, which has the same letters but no biological meaning. If there are several versions of the gene, the most similar one is used.
2. The heaviest chain of matches that goes around the first sequence and each one of the others is found.
3. If the chosen position is inside one of these matches, the corresponding position in the other sequence is already known. Otherwise, the region between the two closest matches is aligned, with different costs for transitions, transversions and gaps.
4. That place is right if the next letters are similar in both sequences (at most 16 differences in 50 letters). Two unrelated places are so similar only by chance in 0.001% to 0.3% of the cases, depending on the percentage of A and T. If they are not similar, the start is searched up to 100 letters before and after that place, because one of the sequences can have extra letters there. It is only moved to a much better place, with at least one difference less for every two letters of distance.
5. If it is not there, that part of the genome can be in another place, or in the opposite strand. So, the letters that come after the chosen position in the first sequence, and then all the known versions of the gene, are searched in the whole sequence, and the start is moved to the place where they are found. This is also done when the letters *before* the expected place are similar, because a rearrangement can begin exactly where a gene starts, but then it is only moved if the new place is certain.
6. If they are not found, or if the result is not certain, the position is marked with `(?)`. The only exception is when it is between two close matches that are at the same distance in both sequences, because then it is just inside a variable region.

## Differences from the paper

The idea is the same, but the program of the thesis had several errors, so most of it was written again. The main differences are:

- The circular index is created in linear time, and needs only a few bytes for each letter. The first version compared all the suffixes with each other, and copied the whole genome for each one of them.
- All the sequences are circular, and not only the reference.
- When two matches overlap, the most significant one is chosen by the weight of its chain and not only by its size, because in similar genomes the matches that exist by chance are sometimes larger than the right ones.
- The sequences in the opposite strand are detected, and the positions that are not certain are marked.
- The start can be chosen by the user.

## References

- Ferragina, P., Manzini, G. (2000). Opportunistic data structures with applications. *Proceedings of the 41st Annual Symposium on Foundations of Computer Science*, 390–398. (FM-Index)
- Fernandes, F., Freitas, A.T. (2014). slaMEM: efficient retrieval of maximal exact matches using a sampled LCP array. *Bioinformatics*, 30(4), 464–471. https://doi.org/10.1093/bioinformatics/btt706
- Gotoh, O. (1982). An improved algorithm for matching biological sequences. *Journal of Molecular Biology*, 162(3), 705–708. (alignment with affine gap costs)
- Myers, G. (1999). A fast bit-vector algorithm for approximate string matching based on dynamic programming. *Journal of the ACM*, 46(3), 395–415.
- Salgado, A., Fernandes, F., Freitas, A.T. (2023). CSA-MEM: Enhancing Circular DNA Multiple Alignment Through Text Indexing Algorithms. *ISBRA 2023*, LNCS 14248, 509–517. https://doi.org/10.1007/978-981-99-7074-2_41
