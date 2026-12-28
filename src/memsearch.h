#define MATCH_TYPE_MEM 0 // maximal exact matches: any number of occurrences in both the reference and the query
#define MATCH_TYPE_MAM 1 // maximal almost-unique matches: unique in the reference but any number of occurrences in the query

typedef struct _MatchOptions {
	int type; // MATCH_TYPE_MEM or MATCH_TYPE_MAM
	int minSize; // minimum match size
	int matchNs; // if an 'N' in the query matches another 'N' in the reference
	int verbose; // print progress dots
} MatchOptions;

// Function called for each match (all the positions are 0-based and relative to the original sequences)
typedef void (*MatchHandler)(unsigned int refPos, unsigned int queryPos, int size, void *data);

void BuildReferenceIndex(char *text, unsigned int textSize, int circular, int verbose);
void FreeReferenceIndex();
unsigned int CountOccurrences(char *text, unsigned int size);
long long int FindMatches(char *query, unsigned int querySize, MatchOptions *options, MatchHandler handler, void *data);
