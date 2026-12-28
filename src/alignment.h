/* ================================================================= *
 *  alignment.h : Alignment of small regions (CSA-MEM)               *
 *                                                                   *
 *  CSA-MEM: Enhancing Circular DNA Multiple Alignment through Text  *
 *           Indexing Algorithms                                     *
 *                                                                   *
 *  This file is subject to the terms and conditions defined in the  *
 *  file 'LICENSE', which is part of this source code package.       *
 * ================================================================= */

#define MAX_DIFFERENCES_PERCENTAGE 40 // unrelated sequences have around 50% of differences when they are aligned
#define MAX_SURE_DIFFERENCES_PERCENTAGE 30 // with fewer differences than this, it is certainly the same gene

// Gene (or any other small sequence) where all the sequences should start
typedef struct _Gene {
	char *name;
	char *letters;
	unsigned int size;
} Gene;

// Place of a circular sequence where a gene (or any other small sequence) starts
typedef struct _GeneLocation {
	unsigned int pos; // position of the first letter of the gene (0-based ; in the strand where it was found)
	int isReversed; // if the gene is in the opposite strand
	int numDifferences; // number of letters that are different, missing or extra
	int isSignificant; // if it is much more similar to the gene than what can exist only by chance
	int numCopies; // number of places where it exists with exactly this number of differences (up to 2)
	unsigned int otherPos; // the second best place, if there is any other one that is almost as good ...
	int isOtherReversed;
	int otherDifferences; // ... or -1 if there is not
} GeneLocation;

unsigned int AlignPosition(char *first, unsigned int firstSize, char *second, unsigned int secondSize, unsigned int firstPos);
int CountDifferences(char *first, unsigned int firstSize, unsigned int firstPos, char *second, unsigned int secondSize, unsigned int secondPos, int numLetters, int direction);
int FindGene(char *text, unsigned int textSize, char *gene, int geneSize, int maxDifferences, GeneLocation *location);
int FindMostSimilarGene(char *text, unsigned int textSize, Gene *genes, int numGenes, GeneLocation *location);
