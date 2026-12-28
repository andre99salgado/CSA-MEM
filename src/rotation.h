/* ================================================================= *
 *  rotation.h : Search for the best common rotation (CSA-MEM)       *
 *                                                                   *
 *  CSA-MEM: Enhancing Circular DNA Multiple Alignment through Text  *
 *           Indexing Algorithms                                     *
 *                                                                   *
 *  This file is subject to the terms and conditions defined in the  *
 *  file 'LICENSE', which is part of this source code package.       *
 * ================================================================= */

// Exact match that exists in all the sequences
typedef struct _CommonBlock {
	unsigned int *positions; // position of the block inside each one of the sequences (0-based ; the 1st one is the reference ; in the chosen strand)
	int size;
	int numUnsupported; // number of sequences where its position is not certain, because there are no other matches around it or it is inside a repeat
	long long int loss; // how much lighter are the chains of MEMs of each sequence if they have to include this block (0 is the best)
} CommonBlock;

typedef struct _Rotation {
	unsigned int *newStarts; // position of each sequence that should become its first one (0-based ; in the chosen strand)
	char *isReversed; // if the sequence is in the opposite strand of the reference, and so its reverse complement was used instead
	int numReversed; // number of sequences in the opposite strand
	char *isReliable; // if the new position of each sequence is supported by its other MEMs
	int numUnreliable; // number of sequences whose new position is not reliable
	int minMemSize; // minimum MEM size that was used
	int numCommonBlocks; // number of blocks that exist in all the sequences
	CommonBlock *chain; // blocks of the chosen chain, in order, starting at the new first positions (or NULL if the start was chosen by the user)
	int chainSize; // number of blocks in the chain
	long long int chainBasePairs; // number of base pairs in the blocks of the chain
	int isClosedChain; // if the chain goes around all the sequences
} Rotation;

int GetAutomaticMinMemSize(unsigned int sequenceSize);
Rotation *FindBestRotation(int minMemSize, int verbose);
Rotation *FindChosenRotation(unsigned int refStart, int isRefReversed, unsigned int numLetters, Gene *genes, int numGenes, int minMemSize, int verbose);
void FreeRotation(Rotation *rotation);
