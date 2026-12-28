/* ================================================================= *
 *  rotation.c : Search for the best common rotation (CSA-MEM)       *
 *                                                                   *
 *  CSA-MEM: Enhancing Circular DNA Multiple Alignment through Text  *
 *           Indexing Algorithms                                     *
 *                                                                   *
 *  This file is subject to the terms and conditions defined in the  *
 *  file 'LICENSE', which is part of this source code package.       *
 * ================================================================= */

/*
 * Finds the position where each circular sequence should be cut, so that all of them start at the same (homologous) place:
 *  1) The first sequence is the reference, and all the MEMs between it and each one of the other sequences (the queries) are found
 *     using the circular FM-Index of the reference. If a query is in the opposite strand, it is replaced by its reverse complement.
 *  2) The regions of the reference that are covered by MEMs of all the queries are marked, and the MEMs are trimmed to these regions.
 *  3) For each query, the less significant MEMs that overlap others (in the reference or in the query) are removed, so that each
 *     position of the reference corresponds to a single position of the query. The most significant MEMs are the ones that belong to
 *     the heaviest chain of MEMs between those two sequences.
 *  4) The regions of the reference that still have a MEM in all the queries are the common blocks.
 *  5) The Heaviest Common Increasing Subsequence (HCIS) of blocks is the heaviest chain of blocks that are in the same order, and at
 *     similar distances from each other, in all the sequences. The sequences are cut at the beginning of this chain or, if it goes all
 *     around the sequences, at the block that is followed (but not preceded) by more blocks at the same distances in all of them.
 *  6) If there are other chains with a similar weight, the chosen one is the one whose cut gives the Heaviest Increasing Subsequences
 *     (HIS) of MEMs between the reference and the queries.
 *  7) The new position of a query is not reliable if there is a much heavier chain of MEMs that does not include the first block, if
 *     there are no other MEMs around that block at similar distances in both sequences (because then it can exist only by chance), if
 *     that block is inside a tandem repeat (because then it can be another copy of the repeat), or if its HIS is not heavier than the
 *     ones that are found when it is cut at other random places.
 * NOTE: all the sequences are internally converted to their (alphabetically) smallest rotation, and that is why the result does not
 *       depend on the positions where the sequences start in the input files.
 *
 * If the start was already chosen by the user, as a position of the first sequence, each one of the other sequences is only compared with
 * the first one, and so there do not have to exist any common blocks:
 *  1) The heaviest chain of MEMs that goes around both sequences is found, using only the MEMs that are not likely to exist by chance.
 *  2) If the chosen position is inside one of these MEMs, the position in the other sequence is already known. Otherwise, it is the one that
 *     is aligned with it in the best alignment of the two regions between the closest MEMs.
 *  3) That place is right if the letters after it are similar to the ones of the first sequence. If they are not, the start is searched only
 *     around that place, because one of the sequences can have extra letters there.
 *  4) If it is not there, that part of the genome can be in another place or in the opposite strand, so the letters that come after the chosen
 *     position in the first sequence, and then all the versions of the gene that were given by the user, are searched in the entire sequence.
 *     If they are not found, the new position is not reliable, except if it is close to matches that are at the same distance from each other
 *     in both sequences, because then it is only inside a variable region.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include "sequence.h"
#include "memsearch.h"
#include "circular.h"
#include "alignment.h"
#include "rotation.h"

#define WEIGHT_UNIT 100 // the weights are integers, in hundredths of base pairs
#define LOG_COSTS_SIZE 65536
#define MAX_LOOK_BACK 100 // number of the last matches or blocks that are tested when extending a chain
#define MAX_HEAVIEST 16 // number of the heaviest previous chains that are also tested
#define NUM_INTERVALS 65536 // number of intervals of the query used to find the heaviest chain that ends before each match
#define SMALL_BAND_SIZE 10 // sizes (in base pairs) of the bands of diagonals used to find the heaviest chains at a similar distance between both sequences
#define LARGE_BAND_SIZE 1000
#define MAX_ANCHORS 10 // number of matches where the circles are opened to find the heaviest closed chain ...
#define MAX_ANCHORS_MATCHES 100000 // ... but stop after this number of matches was processed (at least two are always tested)
#define ANCHORED_WEIGHT (1LL<<50) // added to the weight of the chains that start at the anchor, so that these ones are always the heaviest
#define MAX_NEIGHBORS 100 // number of blocks on each side that are used to choose the first block of the chain
#define MAX_MATCHES 20000000 // maximum number of MEMs in one sequence
#define MAX_SAVED_MATCHES 2000000 // maximum number of MEMs of all the sequences to keep in memory, instead of searching for them again
#define MAX_CHAINS 100 // maximum number of chains to compare
#define MIN_CHAIN_PERCENTAGE 50 // minimum weight of the other chains, as a percentage of the weight of the heaviest one
#define SAFE_CHAIN_SIZE 2000 // a chain with this number of base pairs cannot exist only by chance
#define NUM_TEST_CUTS 19 // number of other places where the sequences are cut to check if the chosen place is really better
#define MAX_SAFE_LOSS 5 // maximum number of base pairs that a chain can lose by including the first block ...
#define MAX_SAFE_LOSS_FRACTION 1000 // ... or this fraction (1/1000) of its weight if it is larger, because the chains of large genomes are not exact
#define USUAL_LOSS_PERCENTAGE 10 // the loss of each block is compared with the lowest loss of the blocks that form this percentage of the chain
#define MIN_SUPPORT 3 // minimum weight of a match together with the ones around it, to be sure that it does not exist only by chance ...
#define MAX_SIDE_SUPPORT 2 // ... and maximum weight from each side of it (both are relative to the automatic minimum MEM size)
#define MAX_REPEAT_DISTANCE 200 // maximum distance between the copies of a tandem repeat
#define MAX_REPEATED_SIZE 500 // matches larger than this are always accepted, even if they are inside a tandem repeat
#define MIN_REPEATED_MATCHES 2 // number of other matches over the same place that a tandem repeat has (a single one can exist by chance)
#define MIN_STRANDS_PERCENTAGE 160 // the opposite strand is only chosen if the weight of its heaviest chain of MEMs is at least this percentage of the other one
#define MIN_STRANDS_DIFFERENCE 50 // and also if it is heavier by at least this number of base pairs, because small chains can exist by chance
#define SAFE_EXTRA_SIZE 4 // a match of the heaviest chain with this number of letters more than the automatic minimum size is not likely to be there only by chance
#define MATCH_MARGIN 10 // number of letters at the ends of the matches that are aligned again with the region between them, because they can match only by chance
#define MAX_REGION_SIZE 10000 // maximum size of the regions that are aligned to find the position that corresponds to the chosen start
#define NUM_COMPARED_LETTERS 50 // number of letters at each side of the chosen start that are compared to check if it is really the same place ...
#define MAX_DIFFERENT_LETTERS 16 // ... and maximum number of them that can be different (it is around 25 in unrelated sequences)
#define SAFE_REGION_SIZE 1500 // the place is also right if it is inside a region between two matches with up to this size ...
#define MAX_SAFE_REGION_CHANGE 15 // ... and if the size of this region is almost the same in both sequences
#define MIN_START_LETTERS 100 // minimum number of letters after the chosen start that are searched in the entire sequence if the gene is not entirely there
#define MAX_PLACE_DISTANCE 20 // the gene was found at the expected place if the distance between both positions is not larger than this ...
#define MAX_CLOSE_DISTANCE 100 // ... and it is not certain which one of the two positions is right if the distance is not larger than this
#define NUM_NEARBY_LETTERS 200 // number of letters of the start that are searched up to that distance from the expected place

// Information about each position of the reference
#define IS_COVERED 1 // it is covered by matches of the current sequence
#define IS_COMMON 2 // it is covered by matches of all the sequences that were already processed
#define IS_START 4 // a match of one of the sequences starts here

// Exact match between the reference and a query
typedef struct _Match {
	unsigned int refPos;
	unsigned int queryPos;
	int size;
	int fullSize; // size of the original MEM, when this is only a part of it ...
	int fullOffset; // ... and position of this part inside the original MEM
	int support; // weight of this match and of the ones around it at a similar distance in both sequences (limited, because it is only used to know if there are any)
	long long int weight; // weight of the heaviest chain of MEMs that includes this one (going around the sequences only once)
} Match;

// The same but with the positions relative to another match, to find the heaviest chains
typedef struct _RelativeMatch {
	unsigned int refPos;
	unsigned int queryPos;
	int size;
	int id; // position of the original match in its list
} RelativeMatch;

typedef struct _MatchList {
	Match *matches;
	int numMatches;
	int maxMatches;
} MatchList;

// The same as the first one but without the extra information, to use less memory
typedef struct _SavedMatch {
	unsigned int refPos;
	unsigned int queryPos;
	int size;
} SavedMatch;

typedef struct _SavedMatchList {
	SavedMatch *matches;
	int numMatches;
} SavedMatchList;

typedef struct _Chain {
	int *blocks; // ids of its blocks
	int numBlocks;
	long long int weight;
	int isClosed; // if it goes around the sequences
} Chain;

// Data shared by all the steps
static int numSeqs;
static unsigned int refSize;
static unsigned int maxSize; // size of the largest sequence
static unsigned int *seqSizes;
static unsigned int *seqRotations; // position of each original sequence where its smallest rotation starts
static char *isReversed; // if the reverse complement of each sequence is being used, because it is in the opposite strand of the reference
static SavedMatchList *savedMatches;
static long long int numSavedMatches;
static unsigned char *refFlags; // information about each position of the reference
static MatchList *uniqueMatches; // non-overlapping matches of each sequence, sorted by position in the reference
static long long int *bestChainWeights; // weight of the heaviest chain of MEMs of each sequence
static CommonBlock *blocks;
static int numBlocks;
static int *logCosts;

/* ----------------------------------------------------------------- *
 *  Auxiliary functions                                              *
 * ----------------------------------------------------------------- */

static void *Allocate(size_t num, size_t size){
	void *pointer;
	pointer = calloc((num==0)?1:num,size);
	if( pointer == NULL ){
		printf("\n> ERROR: Not enough memory\n");
		exit(-1);
	}
	return pointer;
}

// Distance from one position to another one ahead in a circular sequence
static __inline unsigned int GetDistance(unsigned int from, unsigned int to, unsigned int size){
	return ( to >= from ) ? ( to - from ) : ( to + (size - from) );
}

// Position ahead at this distance in a circular sequence
static __inline unsigned int GetPosition(unsigned int pos, unsigned int distance, unsigned int size){
	return ( distance < (size - pos) ) ? ( pos + distance ) : ( distance - (size - pos) );
}

static void AddMatch(unsigned int refPos, unsigned int queryPos, int size, void *data){
	MatchList *list;
	Match *match;
	list = (MatchList *)data;
	if( list->numMatches == list->maxMatches ){
		if( list->numMatches >= MAX_MATCHES ){
			printf("\n> ERROR: Too many MEMs. Please use a larger minimum MEM size\n");
			exit(-1);
		}
		list->maxMatches += ( list->maxMatches/2 + 1024 );
		list->matches = (Match *)realloc(list->matches,(size_t)(list->maxMatches)*sizeof(Match));
		if( list->matches == NULL ){
			printf("\n> ERROR: Not enough memory\n");
			exit(-1);
		}
	}
	match = &(list->matches[(list->numMatches)]);
	match->refPos = refPos;
	match->queryPos = queryPos;
	match->size = size;
	match->fullSize = size;
	match->fullOffset = 0;
	match->support = 0;
	match->weight = 0;
	(list->numMatches)++;
}

static int ComparePositions(const void *a, const void *b){
	const Match *matchA = (const Match *)a;
	const Match *matchB = (const Match *)b;
	if( matchA->refPos != matchB->refPos ) return ( matchA->refPos < matchB->refPos ) ? (-1) : 1;
	if( matchA->queryPos != matchB->queryPos ) return ( matchA->queryPos < matchB->queryPos ) ? (-1) : 1;
	return 0;
}

static int CompareRelativePositions(const void *a, const void *b){
	const RelativeMatch *matchA = (const RelativeMatch *)a;
	const RelativeMatch *matchB = (const RelativeMatch *)b;
	if( matchA->refPos != matchB->refPos ) return ( matchA->refPos < matchB->refPos ) ? (-1) : 1;
	if( matchA->queryPos != matchB->queryPos ) return ( matchA->queryPos < matchB->queryPos ) ? (-1) : 1;
	return 0;
}

// The most significant matches are the ones inside the heaviest chains, and then the ones that belong to the largest MEMs
static int CompareSignificance(const void *a, const void *b){
	const Match *matchA = (const Match *)a;
	const Match *matchB = (const Match *)b;
	if( matchA->weight != matchB->weight ) return ( matchA->weight > matchB->weight ) ? (-1) : 1;
	if( matchA->fullSize != matchB->fullSize ) return ( matchA->fullSize > matchB->fullSize ) ? (-1) : 1;
	return ComparePositions(a,b);
}

// Cost of joining two matches when the distances between them are not the same in all the sequences, because it adds gaps to the alignment
// NOTE: small differences have a logarithmic cost, and large ones have an extra cost of (1/gapsPerUnit) for each gap
static __inline long long int GetGapsCost(unsigned int numGaps, unsigned int numExtraGaps, int gapsPerUnit){
	long long int cost;
	cost = ( (long long int)numExtraGaps*WEIGHT_UNIT / gapsPerUnit );
	while( numGaps >= LOG_COSTS_SIZE ){
		cost += (WEIGHT_UNIT/2);
		numGaps >>= 1;
	}
	return ( cost + logCosts[numGaps] );
}

/* ----------------------------------------------------------------- *
 *  MEMs between the reference and the queries                       *
 * ----------------------------------------------------------------- */

// Loads the chosen strand of a sequence in its smallest rotation
static void LoadRotatedSequence(int seqId){
	Sequence *seq;
	unsigned int period;
	seq = allSequences[seqId];
	LoadSequenceChars(seq);
	if( isReversed[seqId] ) ReverseComplementSequence(seq->chars,seq->size);
	if( seqRotations[seqId] == UINT_MAX ) seqRotations[seqId] = GetSmallestRotation(seq->chars,seq->size,&period);
	RotateText(seq->chars,seq->size,seqRotations[seqId]);
}

// Finds all the MEMs between this sequence and the reference
static void SearchMatches(int seqId, int minMemSize, MatchList *list){
	MatchOptions options;
	options.type = MATCH_TYPE_MEM;
	options.minSize = minMemSize;
	options.matchNs = 0;
	options.verbose = 0;
	list->numMatches = 0;
	LoadRotatedSequence(seqId);
	FindMatches(allSequences[seqId]->chars,allSequences[seqId]->size,&options,AddMatch,(void *)list);
	FreeSequenceChars(allSequences[seqId]);
}

// Gets the same MEMs again
static void GetMatches(int seqId, int minMemSize, MatchList *list){
	SavedMatchList *savedList;
	int i;
	savedList = &(savedMatches[seqId]);
	if( savedList->matches == NULL ){
		SearchMatches(seqId,minMemSize,list);
		return;
	}
	list->numMatches = 0;
	for( i = 0 ; i < savedList->numMatches ; i++ )
		AddMatch(savedList->matches[i].refPos,savedList->matches[i].queryPos,savedList->matches[i].size,(void *)list);
}

// Keeps the MEMs of this sequence in memory, if there is enough space, so that they do not have to be searched for again
static void SaveMatches(int seqId, MatchList *list){
	SavedMatchList *savedList;
	int i;
	if( (numSavedMatches + list->numMatches) > MAX_SAVED_MATCHES ) return;
	savedList = &(savedMatches[seqId]);
	savedList->matches = (SavedMatch *)Allocate(list->numMatches,sizeof(SavedMatch));
	savedList->numMatches = list->numMatches;
	numSavedMatches += list->numMatches;
	for( i = 0 ; i < list->numMatches ; i++ ){
		savedList->matches[i].refPos = list->matches[i].refPos;
		savedList->matches[i].queryPos = list->matches[i].queryPos;
		savedList->matches[i].size = list->matches[i].size;
	}
}

static void FreeSavedMatches(){
	int s;
	for( s = 0 ; s < numSeqs ; s++ ){
		free(savedMatches[s].matches);
		savedMatches[s].matches = NULL;
	}
	numSavedMatches = 0;
}

// Marks the positions of the reference that are covered by matches
// NOTE: the matches must be sorted by position
static void MarkCoveredPositions(MatchList *list){
	unsigned long long int pos, startPos, endPos, lastPos;
	Match *match;
	int i;
	lastPos = 0;
	for( i = 0 ; i < list->numMatches ; i++ ){
		match = &(list->matches[i]);
		startPos = match->refPos;
		endPos = ( startPos + (unsigned long long int)(match->size) );
		if( startPos < lastPos ) startPos = lastPos; // the previous positions were already marked
		for( pos = startPos ; pos < endPos ; pos++ ) refFlags[ (pos<refSize) ? pos : (pos-refSize) ] |= IS_COVERED;
		if( endPos > lastPos ) lastPos = endPos;
	}
}

// Keeps as common only the positions of the reference that are covered by matches of the current sequence too, and returns the number of covered ones
static unsigned int UpdateCommonPositions(){
	unsigned int pos, count;
	count = 0;
	for( pos = 0 ; pos < refSize ; pos++ ){
		if( refFlags[pos] & IS_COVERED ){
			refFlags[pos] &= (~IS_COVERED); // clear it for the next sequence
			count++;
		} else refFlags[pos] &= (~IS_COMMON);
	}
	return count;
}

// Gets the weight of a chain that ends in the first match, after joining it to the second match (but without the size of this one)
static __inline long long int GetLinkedWeight(long long int weight, RelativeMatch *first, RelativeMatch *second, int isCircular, unsigned int querySize){
	unsigned int refDist, queryDist, numGaps;
	int overlap;
	if( isCircular ){
		refDist = GetDistance(first->refPos,second->refPos,refSize);
		queryDist = GetDistance(first->queryPos,second->queryPos,querySize);
		if( first == second ){ // the same match one turn later
			refDist = refSize;
			queryDist = querySize;
		}
	} else {
		if( second->queryPos <= first->queryPos ) return 0;
		refDist = ( second->refPos - first->refPos ); // the matches are sorted by their position in the reference
		queryDist = ( second->queryPos - first->queryPos );
	}
	if( refDist == 0 || queryDist == 0 ) return 0;
	overlap = 0; // the matches can overlap, but the overlapped part only counts once
	if( refDist < (unsigned int)(first->size) ) overlap = (first->size - (int)refDist);
	if( queryDist < (unsigned int)(first->size) && (first->size - (int)queryDist) > overlap ) overlap = (first->size - (int)queryDist);
	if( overlap >= first->size || overlap >= second->size ) return 0;
	numGaps = (refDist > queryDist) ? (refDist - queryDist) : (queryDist - refDist);
	return ( weight - (long long int)overlap*WEIGHT_UNIT - GetGapsCost(numGaps,numGaps,20) );
}

// Gets the number of the band of diagonals that includes this match (the first one is 1)
static __inline int GetBand(RelativeMatch *match, unsigned int bandSize){
	return ( 1 + (int)( ( (unsigned long long int)(match->queryPos) + (refSize - match->refPos) ) / bandSize ) );
}

// Finds the heaviest chain of matches that ends in each match: sets its weight and the previous match in the chain (or -1 if it is the first one)
// NOTE: the matches must be sorted by position
// NOTE: if the sequences are circular, the chains can go around them twice, and there are two values for each match: one for each time
// NOTE: if they are not circular, the first match is the anchor, and the weights of the chains that start there are increased by ANCHORED_WEIGHT
// NOTE: it would take too long to test all the previous matches, so only these ones are tested:
//       - the last ones ;
//       - the ones where the heaviest chains end, because many small matches can start inside a large one ;
//       And if the sequences are not circular:
//       - the one with the heaviest chain that ends before this match in the query, because the segments of the sequences can be in another order ;
//       - the ones with the heaviest chains at a similar distance between both sequences, because they are probably part of the same segment ;
static void FindMatchChains(RelativeMatch *matches, int n, int isCircular, unsigned int querySize, long long int *weights, int *prev){
	long long int *maxWeights, bestWeight, weight;
	int heaviest[MAX_HEAVIEST], numHeaviest, candidates[(MAX_HEAVIEST+7)], numCandidates;
	int *heaviestUpTo; // binary indexed tree with the heaviest chain that ends up to each interval of the query
	int *heaviestInSmallBand, *heaviestInLargeBand; // heaviest chain that ends in each band of diagonals
	unsigned int intervalSize, endPos;
	RelativeMatch *match;
	int i, j, k, band, numBands, limit, maxLookBack, numTimes;
	numTimes = (isCircular) ? 2 : 1;
	maxLookBack = (n > MAX_LOOK_BACK) ? MAX_LOOK_BACK : (n-1); // do not go back more than one turn
	maxWeights = (long long int *)Allocate((size_t)numTimes*(size_t)n,sizeof(long long int)); // weight of the heaviest chain up to here
	numHeaviest = 0; // matches of the last turn where the heaviest chains end, in decreasing order of weight
	heaviestUpTo = (int *)Allocate(NUM_INTERVALS+1,sizeof(int));
	for( k = 0 ; k <= NUM_INTERVALS ; k++ ) heaviestUpTo[k] = (-1);
	intervalSize = ( querySize/NUM_INTERVALS + 1 );
	numBands = ( (int)(refSize/SMALL_BAND_SIZE) + (int)(querySize/SMALL_BAND_SIZE) + 4 ); // including one more at each end
	heaviestInSmallBand = (int *)Allocate(numBands,sizeof(int));
	heaviestInLargeBand = (int *)Allocate(numBands,sizeof(int));
	for( k = 0 ; k < numBands ; k++ ){
		heaviestInSmallBand[k] = (-1);
		heaviestInLargeBand[k] = (-1);
	}
	for( i = 0 ; i < numTimes*n ; i++ ){
		match = &(matches[(i%n)]);
		bestWeight = 0;
		prev[i] = (-1);
		if( i >= n ){ // chain with only this match, all around the sequences
			weight = GetLinkedWeight(weights[(i-n)],match,match,isCircular,querySize);
			if( weight > bestWeight ){
				bestWeight = weight;
				prev[i] = (i-n);
			}
			for( k = 0 ; k < numHeaviest && heaviest[k] != (i-n) ; k++ );
			if( k != numHeaviest ){ // this one is already too old
				numHeaviest--;
				for( ; k < numHeaviest ; k++ ) heaviest[k] = heaviest[(k+1)];
			}
		}
		numCandidates = 0;
		for( k = 0 ; k < numHeaviest ; k++ ) candidates[(numCandidates++)] = heaviest[k];
		if( !isCircular ){
			j = (-1);
			for( k = (int)((match->queryPos)/intervalSize+1) ; k != 0 ; k -= (k & (-k)) )
				if( heaviestUpTo[k] != (-1) && ( j == (-1) || weights[(heaviestUpTo[k])] > weights[j] ) ) j = heaviestUpTo[k];
			if( j != (-1) ) candidates[(numCandidates++)] = j;
			band = GetBand(match,SMALL_BAND_SIZE);
			for( k = (band-1) ; k <= (band+1) ; k++ ) if( heaviestInSmallBand[k] != (-1) ) candidates[(numCandidates++)] = heaviestInSmallBand[k];
			band = GetBand(match,LARGE_BAND_SIZE);
			for( k = (band-1) ; k <= (band+1) ; k++ ) if( heaviestInLargeBand[k] != (-1) ) candidates[(numCandidates++)] = heaviestInLargeBand[k];
		}
		for( k = 0 ; k < numCandidates ; k++ ){
			j = candidates[k];
			if( weights[j] <= bestWeight ) continue;
			weight = GetLinkedWeight(weights[j],&(matches[(j%n)]),match,isCircular,querySize);
			if( weight > bestWeight ){
				bestWeight = weight;
				prev[i] = j;
			}
		}
		limit = (i-maxLookBack);
		if( limit < 0 ) limit = 0;
		for( j = (i-1) ; j >= limit ; j-- ){
			if( maxWeights[j] <= bestWeight ) break; // none of the previous chains can be better
			if( weights[j] <= bestWeight ) continue;
			weight = GetLinkedWeight(weights[j],&(matches[(j%n)]),match,isCircular,querySize);
			if( weight > bestWeight ){
				bestWeight = weight;
				prev[i] = j;
			}
		}
		weights[i] = ( bestWeight + (long long int)(match->size)*WEIGHT_UNIT );
		if( i == 0 && !isCircular ) weights[i] += ANCHORED_WEIGHT;
		maxWeights[i] = ( i != 0 && maxWeights[(i-1)] > weights[i] ) ? maxWeights[(i-1)] : weights[i];
		if( !isCircular ){
			band = GetBand(match,SMALL_BAND_SIZE);
			if( heaviestInSmallBand[band] == (-1) || weights[i] >= weights[(heaviestInSmallBand[band])] ) heaviestInSmallBand[band] = i;
			band = GetBand(match,LARGE_BAND_SIZE);
			if( heaviestInLargeBand[band] == (-1) || weights[i] >= weights[(heaviestInLargeBand[band])] ) heaviestInLargeBand[band] = i;
			if( (unsigned int)(match->size) < (querySize - match->queryPos) ){ // if it does not end after the end of the query
				endPos = ( match->queryPos + (unsigned int)(match->size) );
				for( k = (int)(endPos/intervalSize+1) ; k <= NUM_INTERVALS ; k += (k & (-k)) )
					if( heaviestUpTo[k] == (-1) || weights[i] > weights[(heaviestUpTo[k])] ) heaviestUpTo[k] = i;
			}
		}
		if( numHeaviest == MAX_HEAVIEST ){
			if( weights[i] < weights[(heaviest[(numHeaviest-1)])] ) continue;
			numHeaviest--;
		}
		for( k = numHeaviest ; k != 0 && weights[i] >= weights[(heaviest[(k-1)])] ; k-- ) heaviest[k] = heaviest[(k-1)];
		heaviest[k] = i;
		numHeaviest++;
	}
	free(maxWeights);
	free(heaviestUpTo);
	free(heaviestInSmallBand);
	free(heaviestInLargeBand);
}

// Minimum weight of a match together with the ones around it, to be sure that it does not exist only by chance
static int GetMinSupport(unsigned int querySize){
	unsigned int minSize;
	minSize = (unsigned int)( MIN_SUPPORT * GetAutomaticMinMemSize(maxSize) );
	if( minSize > refSize ) minSize = refSize; // the matches cannot be larger than the sequences
	if( minSize > querySize ) minSize = querySize;
	return ( (int)minSize * WEIGHT_UNIT );
}

// Adds to the support of each match its size and the support of the previous match of its chain, if they are close and at a similar distance in both sequences
static void AddSupports(RelativeMatch *matches, int n, int *prev, int *supports){
	RelativeMatch *match, *prevMatch;
	unsigned int refDist, queryDist, minDist, numGaps;
	long long int support;
	int i, maxSupport, *prevSupports;
	maxSupport = ( MAX_SIDE_SUPPORT * GetAutomaticMinMemSize(maxSize) * WEIGHT_UNIT ); // the limit is small so that it cannot pay for any large gap between the matches
	prevSupports = (int *)Allocate(n,sizeof(int));
	for( i = 0 ; i < n ; i++ ){
		match = &(matches[i]);
		if( prev[i] != (-1) ){
			prevMatch = &(matches[(prev[i])]);
			refDist = ( match->refPos - prevMatch->refPos );
			queryDist = ( match->queryPos - prevMatch->queryPos );
			numGaps = (refDist > queryDist) ? (refDist - queryDist) : (queryDist - refDist);
			minDist = (refDist < queryDist) ? refDist : queryDist;
			support = prevSupports[(prev[i])];
			if( minDist > (unsigned int)(prevMatch->size) ) support -= ( (long long int)(minDist - (unsigned int)(prevMatch->size))*WEIGHT_UNIT / 20 );
			else support -= ( (long long int)((unsigned int)(prevMatch->size) - minDist)*WEIGHT_UNIT ); // do not count the overlapped part twice
			support -= GetGapsCost(numGaps,numGaps,20);
			if( support > 0 ) prevSupports[i] = (int)support;
		}
		supports[(match->id)] += prevSupports[i];
		if( match->size >= (maxSupport/WEIGHT_UNIT) ) prevSupports[i] = maxSupport;
		else {
			prevSupports[i] += ( (match->size)*WEIGHT_UNIT );
			if( prevSupports[i] > maxSupport ) prevSupports[i] = maxSupport;
		}
	}
	free(prevSupports);
}

// Finds the heaviest chain, all around the sequences, of the matches with at least this size
// NOTE: the matches must be sorted by position
// NOTE: returns its weight, and sets the position in the list of the largest match that surely belongs to it. The chain does not have to be closed,
//       so it can start or end with matches that do not fit in the same turn as the others, but these ones are not repeated in the two turns
static long long int FindHeaviestMatchChain(MatchList *list, int minSize, unsigned int querySize, int *largest){
	RelativeMatch *matches;
	long long int *weights, bestWeight;
	char *numTurns;
	int i, n, best, *prev;
	matches = (RelativeMatch *)Allocate(list->numMatches,sizeof(RelativeMatch));
	n = 0;
	for( i = 0 ; i < list->numMatches ; i++ ){
		if( list->matches[i].size < minSize ) continue;
		matches[n].refPos = list->matches[i].refPos;
		matches[n].queryPos = list->matches[i].queryPos;
		matches[n].size = list->matches[i].size;
		matches[n].id = i;
		n++;
	}
	(*largest) = (-1);
	if( n == 0 ){
		free(matches);
		return 0;
	}
	weights = (long long int *)Allocate(2*(size_t)n,sizeof(long long int));
	prev = (int *)Allocate(2*(size_t)n,sizeof(int));
	FindMatchChains(matches,n,1,querySize,weights,prev);
	best = n;
	for( i = n ; i < 2*n ; i++ ) if( weights[i] > weights[best] ) best = i;
	bestWeight = weights[best];
	numTurns = (char *)Allocate(n,sizeof(char)); // number of times that each match was used
	for( i = best ; i != (-1) ; i = prev[i] ) numTurns[(i%n)]++;
	best = 0;
	for( i = 1 ; i < n ; i++ )
		if( numTurns[i] > numTurns[best] || ( numTurns[i] == numTurns[best] && matches[i].size > matches[best].size ) ) best = i;
	(*largest) = matches[best].id;
	free(numTurns);
	free(matches);
	free(weights);
	free(prev);
	return bestWeight;
}

// Gets the distances from the start of the anchor to the start of the match, and from the end of the match to the end of the anchor one turn later
// NOTE: returns 0 if the match does not fit between them, because one of the two includes the other one
static __inline int GetAnchorDistances(unsigned int anchorPos, int anchorSize, unsigned int matchPos, int matchSize, unsigned int seqSize, unsigned int *startDistance, unsigned int *endDistance){
	(*startDistance) = GetDistance(anchorPos,matchPos,seqSize);
	(*endDistance) = GetDistance(GetPosition(matchPos,(unsigned int)matchSize,seqSize),GetPosition(anchorPos,(unsigned int)anchorSize,seqSize),seqSize);
	return ( ( (long long int)(*startDistance) + matchSize + (long long int)(*endDistance) ) == ( (long long int)seqSize + anchorSize ) );
}

// Gets the matches that fit between this anchor and itself one turn later, sorted by their positions relative to it
// NOTE: the direction is 0 to go from the anchor to each match, or 1 to go from the anchor back to each match (with both sequences reversed)
// NOTE: the first one is always the anchor, and the last one is the anchor again, one turn later
static int GetRelativeMatches(MatchList *list, int anchorId, unsigned int querySize, int direction, RelativeMatch *matches){
	Match *match, *anchor;
	unsigned int refStart, refEnd, queryStart, queryEnd;
	int i, n;
	anchor = &(list->matches[anchorId]);
	matches[0].refPos = 0;
	matches[0].queryPos = 0;
	matches[0].size = anchor->size;
	matches[0].id = anchorId;
	matches[1] = matches[0]; // the anchor again, one turn later
	matches[1].refPos = refSize;
	matches[1].queryPos = querySize;
	n = 2;
	for( i = 0 ; i < list->numMatches ; i++ ){
		match = &(list->matches[i]);
		if( i == anchorId ) continue;
		if( !GetAnchorDistances(anchor->refPos,anchor->size,match->refPos,match->size,refSize,&refStart,&refEnd) ) continue;
		if( !GetAnchorDistances(anchor->queryPos,anchor->size,match->queryPos,match->size,querySize,&queryStart,&queryEnd) ) continue;
		matches[n].refPos = (direction == 0) ? refStart : refEnd;
		matches[n].queryPos = (direction == 0) ? queryStart : queryEnd;
		matches[n].size = match->size;
		matches[n].id = i;
		n++;
	}
	qsort(matches,n,sizeof(RelativeMatch),CompareRelativePositions);
	return n;
}

// Calculates the weight of the heaviest chain that includes each match and that goes from this anchor to itself, once around the sequences
// NOTE: returns the weight of the heaviest one of all, and calculates the support of each match too
static long long int GetClosedChainWeights(MatchList *list, int anchorId, unsigned int querySize, long long int *closedWeights, int *supports){
	RelativeMatch *matches;
	Match *anchor;
	long long int *weights, *anchoredWeights, weight, bestWeight, anchorWeight, closingCost;
	unsigned int numGaps;
	int i, n, direction, *prev;
	anchor = &(list->matches[anchorId]);
	matches = (RelativeMatch *)Allocate((size_t)(list->numMatches)+1,sizeof(RelativeMatch));
	weights = (long long int *)Allocate((size_t)(list->numMatches)+1,sizeof(long long int));
	anchoredWeights = (long long int *)Allocate(list->numMatches,sizeof(long long int));
	prev = (int *)Allocate((size_t)(list->numMatches)+1,sizeof(int));
	for( i = 0 ; i < list->numMatches ; i++ ) supports[i] = ( (list->matches[i].size < SAFE_CHAIN_SIZE) ? list->matches[i].size : SAFE_CHAIN_SIZE )*WEIGHT_UNIT;
	for( direction = 0 ; direction < 2 ; direction++ ){ // chains from the anchor to each match, and then (with both sequences reversed) from the anchor back to each match
		n = GetRelativeMatches(list,anchorId,querySize,direction,matches);
		FindMatchChains(matches,n,0,querySize,weights,prev);
		for( i = 0 ; i < n ; i++ ) anchoredWeights[(matches[i].id)] += weights[i];
		AddSupports(matches,n,prev,supports);
	}
	anchorWeight = (long long int)(anchor->size)*WEIGHT_UNIT;
	numGaps = (refSize > querySize) ? (refSize - querySize) : (querySize - refSize);
	closingCost = GetGapsCost(numGaps,numGaps,20);
	bestWeight = ( anchorWeight - closingCost ); // chain with only the anchor
	for( i = 0 ; i < list->numMatches ; i++ ){
		if( i == anchorId ) continue;
		weight = (long long int)(list->matches[i].size)*WEIGHT_UNIT;
		closedWeights[i] = ( weight - closingCost ); // chain with only this match
		if( anchoredWeights[i] < (ANCHORED_WEIGHT + ANCHORED_WEIGHT/2) ) continue; // it cannot be joined to the anchor in both directions
		weight = ( anchoredWeights[i] - 2*ANCHORED_WEIGHT - weight - anchorWeight ); // both of them were counted in the two directions
		if( weight > closedWeights[i] ) closedWeights[i] = weight;
		if( weight > bestWeight ) bestWeight = weight;
	}
	closedWeights[anchorId] = bestWeight;
	free(matches);
	free(weights);
	free(anchoredWeights);
	free(prev);
	return bestWeight;
}

// Sets the weight of the heaviest chain that includes each match, and returns the largest one
// NOTE: to compare the chains, all of them must go around the sequences exactly once, so the circles are opened at a match (called anchor here)
//       that should belong to the best one: first at a match of the heaviest chain that does not have to be closed, and then at the largest
//       matches that are not part of the best chain found so far, because there can be another one even heavier that includes them
static long long int SetMatchWeights(MatchList *list, unsigned int querySize){
	long long int *weights, weight, bestWeight;
	char *isAnchor;
	int i, k, n, minSize, anchor, *supports;
	n = list->numMatches;
	if( n == 0 ) return 0;
	qsort(list->matches,n,sizeof(Match),ComparePositions);
	FindHeaviestMatchChain(list,1,querySize,&anchor);
	minSize = ( 2 * GetAutomaticMinMemSize(maxSize) ); // the smaller ones can exist only by chance
	weights = (long long int *)Allocate(n,sizeof(long long int));
	supports = (int *)Allocate(n,sizeof(int));
	isAnchor = (char *)Allocate(n,sizeof(char));
	bestWeight = LLONG_MIN;
	for( k = 1 ; anchor != (-1) ; k++ ){
		weight = GetClosedChainWeights(list,anchor,querySize,weights,supports);
		if( weight > bestWeight ){ // do not mix the weights calculated with different anchors, because they are not exact
			bestWeight = weight;
			for( i = 0 ; i < n ; i++ ){
				list->matches[i].weight = weights[i];
				list->matches[i].support = supports[i];
			}
		}
		isAnchor[anchor] = 1;
		if( k == MAX_ANCHORS || ( k >= 2 && (k+1) > MAX_ANCHORS_MATCHES/n ) ) break;
		anchor = (-1);
		for( i = 0 ; i < n ; i++ ){
			if( isAnchor[i] || list->matches[i].size < minSize || list->matches[i].weight >= bestWeight ) continue;
			if( anchor == (-1) || list->matches[i].size > list->matches[anchor].size ) anchor = i;
		}
	}
	free(weights);
	free(supports);
	free(isAnchor);
	return bestWeight;
}

// Checks if at least half of the smallest sequence is covered by MEMs that are too large to exist only by chance
// NOTE: the matches must be sorted by position
static int IsClearlySimilar(MatchList *list, unsigned int querySize){
	unsigned long long int startPos, endPos, lastPos, count;
	int i, minSize;
	minSize = ( 2 * GetAutomaticMinMemSize(maxSize) );
	lastPos = 0;
	count = 0;
	for( i = 0 ; i < list->numMatches ; i++ ){
		if( list->matches[i].size < minSize ) continue;
		startPos = list->matches[i].refPos;
		endPos = ( startPos + (unsigned long long int)(list->matches[i].size) );
		if( startPos < lastPos ) startPos = lastPos; // the previous positions were already counted
		if( endPos <= startPos ) continue;
		count += ( endPos - startPos );
		lastPos = endPos;
	}
	return ( 2*count >= (unsigned long long int)( (querySize<refSize) ? querySize : refSize ) );
}

// Finds all the MEMs of the sequence in the same strand as the reference, sorted by position
// NOTE: the opposite strand is only chosen when there is no doubt, because the sequences should already be all in the same strand
static void SearchMatchesInBestStrand(int seqId, int minMemSize, MatchList *list){
	MatchList otherList, tempList;
	long long int weight, otherWeight;
	unsigned int rotation;
	int minSize, largest;
	isReversed[seqId] = 0;
	seqRotations[seqId] = UINT_MAX; // not known yet
	SearchMatches(seqId,minMemSize,list);
	if( list->numMatches != 0 ) qsort(list->matches,list->numMatches,sizeof(Match),ComparePositions);
	if( IsClearlySimilar(list,seqSizes[seqId]) ) return;
	rotation = seqRotations[seqId];
	isReversed[seqId] = 1;
	seqRotations[seqId] = UINT_MAX;
	memset(&otherList,0,sizeof(MatchList));
	SearchMatches(seqId,minMemSize,&otherList);
	if( otherList.numMatches != 0 ) qsort(otherList.matches,otherList.numMatches,sizeof(Match),ComparePositions);
	minSize = GetAutomaticMinMemSize(maxSize); // if the chosen MEM size is smaller, there would be too many MEMs that exist only by chance in both strands
	weight = ( FindHeaviestMatchChain(list,minSize,seqSizes[seqId],&largest) / 2 ); // these chains go around the sequences twice
	otherWeight = ( FindHeaviestMatchChain(&otherList,minSize,seqSizes[seqId],&largest) / 2 );
	if( otherWeight*100 >= weight*MIN_STRANDS_PERCENTAGE && (otherWeight-weight) >= MIN_STRANDS_DIFFERENCE*WEIGHT_UNIT ){
		tempList = (*list);
		(*list) = otherList;
		otherList = tempList;
	} else {
		isReversed[seqId] = 0;
		seqRotations[seqId] = rotation;
	}
	free(otherList.matches);
}

// Adds to the list the part of a match from the start offset up to (and not including) the end offset
static void AddPartOfMatch(MatchList *list, Match *match, int start, int end, unsigned int querySize){
	Match *part;
	AddMatch(GetPosition(match->refPos,(unsigned int)start,refSize),GetPosition(match->queryPos,(unsigned int)start,querySize),(end-start),(void *)list);
	part = &(list->matches[(list->numMatches-1)]);
	part->fullSize = match->fullSize;
	part->fullOffset = ( match->fullOffset + start );
	part->support = match->support;
	part->weight = match->weight;
}

// Gets the parts of the matches that are inside the regions of the reference that are common to all the sequences
static void TrimMatches(MatchList *list, MatchList *trimmedList, unsigned int querySize, int minSize){
	unsigned int pos;
	int i, start, end;
	Match *match;
	trimmedList->numMatches = 0;
	for( i = 0 ; i < list->numMatches ; i++ ){
		match = &(list->matches[i]);
		pos = match->refPos;
		start = 0;
		for( end = 0 ; end <= match->size ; end++ ){
			if( end == match->size || !(refFlags[pos] & IS_COMMON) ){
				if( (end - start) >= minSize ) AddPartOfMatch(trimmedList,match,start,end,querySize);
				start = (end+1);
			}
			if( (++pos) == refSize ) pos = 0;
		}
	}
}

// Gets the parts of the matches that do not overlap others more significant, both in the reference and in the query
// NOTE: the positions of the reference that are covered by these parts are marked too
static void GetUniqueMatches(MatchList *list, MatchList *uniqueList, unsigned int querySize, int minSize){
	char *isQueryUsed;
	unsigned int refPos, queryPos;
	int i, start, end;
	Match *match;
	isQueryUsed = (char *)Allocate(querySize,sizeof(char));
	if( list->numMatches != 0 ) qsort(list->matches,list->numMatches,sizeof(Match),CompareSignificance);
	uniqueList->numMatches = 0;
	for( i = 0 ; i < list->numMatches ; i++ ){
		match = &(list->matches[i]);
		for( start = 0 ; start < match->size ; start = (end+1) ){
			refPos = GetPosition(match->refPos,(unsigned int)start,refSize);
			queryPos = GetPosition(match->queryPos,(unsigned int)start,querySize);
			for( end = start ; end < match->size && !(refFlags[refPos] & IS_COVERED) && !isQueryUsed[queryPos] ; end++ ){ // extend up to the next used position
				if( (++refPos) == refSize ) refPos = 0;
				if( (++queryPos) == querySize ) queryPos = 0;
			}
			if( (end - start) < minSize ) continue;
			AddPartOfMatch(uniqueList,match,start,end,querySize);
			while( start < end ){
				refPos = ( (refPos==0) ? (refSize-1) : (refPos-1) );
				queryPos = ( (queryPos==0) ? (querySize-1) : (queryPos-1) );
				refFlags[refPos] |= IS_COVERED;
				isQueryUsed[queryPos] = 1;
				start++;
			}
		}
	}
	if( uniqueList->numMatches != 0 ) qsort(uniqueList->matches,uniqueList->numMatches,sizeof(Match),ComparePositions);
	uniqueList->maxMatches = uniqueList->numMatches; // all these lists are kept in memory, so free the space that is not needed
	if( uniqueList->numMatches != 0 ) uniqueList->matches = (Match *)realloc(uniqueList->matches,(size_t)(uniqueList->numMatches)*sizeof(Match));
	free(isQueryUsed);
}

// Checks if most of a match is covered by another one where the distance between both sequences is slightly different
// NOTE: "refOffset" is the position of the other match relative to the first one in the reference
static __inline int IsCoveredByOther(int size, unsigned int queryPos, Match *other, long long int refOffset, unsigned int querySize){
	long long int queryOffset, shift, start, end;
	shift = ( ( (long long int)(other->queryPos) - (long long int)queryPos - refOffset ) % (long long int)querySize );
	if( shift < 0 ) shift += querySize;
	if( shift > (long long int)(querySize/2) ) shift -= querySize;
	if( shift == 0 || shift > MAX_REPEAT_DISTANCE || shift < (-MAX_REPEAT_DISTANCE) ) return 0;
	start = (refOffset > 0) ? refOffset : 0; // overlap in the reference
	end = ( ((refOffset + other->size) < size) ? (refOffset + other->size) : size );
	if( 2*(end-start) >= size ) return 1;
	queryOffset = ( refOffset + shift );
	start = (queryOffset > 0) ? queryOffset : 0; // overlap in the query
	end = ( ((queryOffset + other->size) < size) ? (queryOffset + other->size) : size );
	return ( 2*(end-start) >= size );
}

// Removes the support of the unique matches that are inside tandem repeats, because it is not certain which copies of the repeat correspond to each other
// NOTE: there, each copy in the reference matches several copies in the query, so there are other MEMs over the same place
// NOTE: both lists must be sorted by position, and the first one must have all the original MEMs
static void CheckRepeats(MatchList *list, MatchList *uniqueList, unsigned int querySize){
	Match *match, *other;
	unsigned int refPos, queryPos, lastRefPos, lastQueryPos;
	long long int offset;
	int i, j, k, n, left, right, middle, size, minSize, count;
	n = list->numMatches;
	minSize = ( GetAutomaticMinMemSize(maxSize) + 1 ); // there are too many MEMs with the minimum size that exist only by chance
	lastRefPos = UINT_MAX;
	lastQueryPos = UINT_MAX;
	count = 0;
	for( i = 0 ; i < uniqueList->numMatches ; i++ ){
		match = &(uniqueList->matches[i]);
		size = match->fullSize;
		if( size > MAX_REPEATED_SIZE ) continue;
		if( (unsigned int)size >= refSize || (unsigned int)size >= querySize ) continue; // if a whole sequence is repeated, all its copies are equal
		refPos = GetPosition(match->refPos,(refSize-(unsigned int)(match->fullOffset)),refSize); // start of the original MEM
		queryPos = GetPosition(match->queryPos,(querySize-(unsigned int)(match->fullOffset)),querySize);
		if( refPos != lastRefPos || queryPos != lastQueryPos ){ // if it is not another part of the previous one
			lastRefPos = refPos;
			lastQueryPos = queryPos;
			left = 0;
			right = n;
			while( left < right ){ // get the first MEM that starts at or after this position
				middle = ( (left+right)/2 );
				if( list->matches[middle].refPos < refPos ) left = (middle+1);
				else right = middle;
			}
			count = 0;
			for( k = 0 ; k < n && count < MIN_REPEATED_MATCHES ; k++ ){ // MEMs ahead
				j = (left+k);
				other = &(list->matches[ (j<n) ? j : (j-n) ]);
				offset = ( (long long int)(other->refPos) - (long long int)refPos + ( (j<n) ? 0 : (long long int)refSize ) );
				if( offset >= (size + MAX_REPEAT_DISTANCE) ) break;
				if( other->size >= minSize && IsCoveredByOther(size,queryPos,other,offset,querySize) ) count++;
			}
			for( k = 1 ; k <= n && count < MIN_REPEATED_MATCHES ; k++ ){ // MEMs behind
				j = (left-k);
				other = &(list->matches[ (j>=0) ? j : (j+n) ]);
				offset = ( (long long int)(other->refPos) - (long long int)refPos - ( (j>=0) ? 0 : (long long int)refSize ) );
				if( offset <= -(MAX_REPEATED_SIZE + MAX_REPEAT_DISTANCE) ) break;
				if( other->size >= minSize && IsCoveredByOther(size,queryPos,other,offset,querySize) ) count++;
			}
		}
		if( count == MIN_REPEATED_MATCHES ) match->support = 0;
	}
}

// Finds the unique match of this sequence that includes this position of the reference
static Match *GetUniqueMatchAt(int seqId, unsigned int refPos){
	Match *matches;
	int left, right, middle;
	matches = uniqueMatches[seqId].matches;
	left = 0;
	right = (uniqueMatches[seqId].numMatches-1);
	if( refPos < matches[0].refPos ) return &(matches[right]); // the last match can go from the end of the reference to its beginning
	while( left < right ){ // get the last match that starts at or before this position
		middle = ( (left+right+1)/2 );
		if( matches[middle].refPos <= refPos ) left = middle;
		else right = (middle-1);
	}
	return &(matches[left]);
}

/* ----------------------------------------------------------------- *
 *  Blocks common to all the sequences                               *
 * ----------------------------------------------------------------- */

static void FreeBlocks(){
	int i;
	for( i = 0 ; i < numBlocks ; i++ ) free(blocks[i].positions);
	free(blocks);
	blocks = NULL;
	numBlocks = 0;
}

// Checks if there is any region common to all the sequences with at least this size (it can go from the end to the beginning)
static int ExistsCommonRegion(int minSize){
	unsigned long long int i;
	int size;
	size = 0;
	for( i = 0 ; i < 2*(unsigned long long int)refSize && size < minSize ; i++ )
		size = ( refFlags[ (i<refSize) ? i : (i-refSize) ] & IS_COMMON ) ? (size+1) : 0;
	return ( size >= minSize );
}

// Finds all the blocks with at least this size that are common to all the sequences
static void FindCommonBlocks(int minMemSize, int verbose){
	MatchList list, trimmedList;
	Match *match;
	CommonBlock *block;
	unsigned int pos, endPos, count;
	int i, s, size, maxBlocks;
	list.matches = NULL;
	list.numMatches = 0;
	list.maxMatches = 0;
	trimmedList = list;
	if( verbose ) printf("> Searching for MEMs with at least %d bp ...\n",minMemSize);
	refFlags = (unsigned char *)Allocate(refSize,sizeof(unsigned char));
	memset(refFlags,IS_COMMON,refSize*sizeof(unsigned char));
	for( s = 1 ; s < numSeqs ; s++ ){ // 1st lap: find the regions of the reference that are common to all the sequences
		SearchMatchesInBestStrand(s,minMemSize,&list);
		SaveMatches(s,&list);
		MarkCoveredPositions(&list);
		count = UpdateCommonPositions();
		if( verbose ){
			printf(":: \"%.50s\" (%u bp) : %d MEMs over %.1lf%% of the reference%s\n",allSequences[s]->name,seqSizes[s],list.numMatches,100.0*(double)count/(double)refSize,(isReversed[s])?" (opposite strand)":"");
			fflush(stdout);
		}
	}
	if( ExistsCommonRegion(minMemSize) ){
		for( s = 1 ; s < numSeqs ; s++ ){ // 2nd lap: get the unique matches inside those regions
			GetMatches(s,minMemSize,&list);
			bestChainWeights[s] = SetMatchWeights(&list,seqSizes[s]);
			TrimMatches(&list,&trimmedList,seqSizes[s],minMemSize);
			GetUniqueMatches(&trimmedList,&(uniqueMatches[s]),seqSizes[s],minMemSize);
			CheckRepeats(&list,&(uniqueMatches[s]),seqSizes[s]);
			UpdateCommonPositions();
			for( i = 0 ; i < uniqueMatches[s].numMatches ; i++ ) refFlags[(uniqueMatches[s].matches[i].refPos)] |= IS_START;
		}
		maxBlocks = 0;
		for( pos = 0 ; pos < refSize ; pos++ ){ // each block starts where a match starts or after a position that is not common to all the sequences
			if( !(refFlags[pos] & IS_COMMON) ) continue;
			if( !(refFlags[pos] & IS_START) && (refFlags[ (pos==0) ? (refSize-1) : (pos-1) ] & IS_COMMON) ) continue;
			size = 1;
			endPos = GetPosition(pos,1,refSize);
			while( (unsigned int)size < refSize && (refFlags[endPos] & (IS_COMMON | IS_START)) == IS_COMMON ){
				size++;
				if( (++endPos) == refSize ) endPos = 0;
			}
			if( size < minMemSize ) continue;
			if( numBlocks == maxBlocks ){
				maxBlocks += ( maxBlocks/2 + 256 );
				blocks = (CommonBlock *)realloc(blocks,(size_t)maxBlocks*sizeof(CommonBlock));
				if( blocks == NULL ){
					printf("\n> ERROR: Not enough memory\n");
					exit(-1);
				}
			}
			block = &(blocks[(numBlocks++)]);
			block->size = size;
			block->loss = 0;
			block->numUnsupported = 0;
			block->positions = (unsigned int *)Allocate(numSeqs,sizeof(unsigned int));
			block->positions[0] = pos;
			for( s = 1 ; s < numSeqs ; s++ ){
				match = GetUniqueMatchAt(s,pos);
				block->positions[s] = GetPosition(match->queryPos,GetDistance(match->refPos,pos,refSize),seqSizes[s]);
				block->loss += ( bestChainWeights[s] - match->weight );
				if( match->support < GetMinSupport(seqSizes[s]) ) block->numUnsupported++;
			}
		}
	}
	if( verbose ) printf(":: %d block%s common to all the sequences\n",numBlocks,(numBlocks==1)?"":"s");
	free(list.matches);
	free(trimmedList.matches);
	free(refFlags);
}

/* ----------------------------------------------------------------- *
 *  Heaviest Common Increasing Subsequence (HCIS) of blocks          *
 * ----------------------------------------------------------------- */

// Gets the space between a block and another one ahead (in the sequence where they are closer), and how much it changes between sequences
// NOTE: returns 0 if any of the sequences does not have the 2nd block after the 1st one
static int GetLink(CommonBlock *first, CommonBlock *second, unsigned int *space, unsigned int *numGaps){
	unsigned int distance, minDistance, maxDistance;
	int s;
	minDistance = UINT_MAX;
	maxDistance = 0;
	for( s = 0 ; s < numSeqs ; s++ ){
		distance = GetDistance(first->positions[s],second->positions[s],seqSizes[s]);
		if( distance < (unsigned int)(first->size) ) return 0;
		if( distance < minDistance ) minDistance = distance;
		if( distance > maxDistance ) maxDistance = distance;
	}
	(*space) = ( minDistance - (unsigned int)(first->size) );
	(*numGaps) = ( maxDistance - minDistance );
	return 1;
}

// Adds the distances between two consecutive blocks to the size of the chain in each sequence
// NOTE: returns 0 if the chain becomes larger than any of the sequences
static int AddToSpans(CommonBlock *first, CommonBlock *second, unsigned long long int *spans){
	int s, isValid;
	isValid = 1;
	for( s = 0 ; s < numSeqs ; s++ ){
		spans[s] += GetDistance(first->positions[s],second->positions[s],seqSizes[s]);
		if( spans[s] > seqSizes[s] ) isValid = 0;
	}
	return isValid;
}

static int CompareLosses(const void *a, const void *b){
	const CommonBlock *blockA = &(blocks[(*(const int *)a)]);
	const CommonBlock *blockB = &(blocks[(*(const int *)b)]);
	if( blockA->loss != blockB->loss ) return ( blockA->loss < blockB->loss ) ? (-1) : 1;
	return ( *(const int *)a - *(const int *)b );
}

// Gets the lowest loss of the blocks of the chain, but ignoring the few ones that are different from the others
// NOTE: if the segments of a sequence are in another order, its heaviest chain of MEMs can be other than the one shared by all the sequences.
//       In this case all the blocks of the shared chain have a loss, but not some that exist only by chance
static long long int GetUsualLoss(Chain *chain){
	long long int size, totalSize, loss;
	int *sortedBlocks, i;
	sortedBlocks = (int *)Allocate(chain->numBlocks,sizeof(int));
	totalSize = 0;
	for( i = 0 ; i < chain->numBlocks ; i++ ){
		sortedBlocks[i] = chain->blocks[i];
		totalSize += blocks[(chain->blocks[i])].size;
	}
	qsort(sortedBlocks,chain->numBlocks,sizeof(int),CompareLosses);
	size = blocks[(sortedBlocks[0])].size;
	for( i = 0 ; size*100 < totalSize*USUAL_LOSS_PERCENTAGE ; ) size += blocks[(sortedBlocks[(++i)])].size;
	loss = blocks[(sortedBlocks[i])].loss;
	free(sortedBlocks);
	return loss;
}

// Chooses the block where the sequences will be cut, and moves the ones before it to the end of the chain
// NOTE: the best place is where the next blocks are at the same distances in all the sequences, but not the previous ones. This way, the block
//       is not there only by chance, and the most variable regions stay at the end of the sequences, where their gaps are not important
static void SetFirstBlock(Chain *chain){
	long long int *scores, usualLoss, loss;
	unsigned int space, numGaps;
	int *orderedBlocks, i, j, k, n, best, maxNeighbors;
	n = chain->numBlocks;
	maxNeighbors = ( (chain->isClosed) ? ((n-1)/2) : (n-1) );
	if( maxNeighbors > MAX_NEIGHBORS ) maxNeighbors = MAX_NEIGHBORS;
	scores = (long long int *)Allocate(n,sizeof(long long int));
	for( i = 0 ; i < n ; i++ ){
		scores[i] += (long long int)(blocks[(chain->blocks[i])].size)*WEIGHT_UNIT;
		for( k = 1 ; k <= maxNeighbors ; k++ ){
			j = (i+k);
			if( j >= n ){
				if( !(chain->isClosed) ) break;
				j -= n;
			}
			if( !GetLink(&(blocks[(chain->blocks[i])]),&(blocks[(chain->blocks[j])]),&space,&numGaps) ) continue;
			scores[i] += ( (long long int)(blocks[(chain->blocks[j])].size)*WEIGHT_UNIT / (long long int)(1+numGaps) );
			scores[j] -= ( (long long int)(blocks[(chain->blocks[i])].size)*WEIGHT_UNIT / (long long int)(1+numGaps) );
		}
	}
	usualLoss = GetUsualLoss(chain);
	best = 0;
	for( i = 0 ; i < n ; i++ ){
		loss = blocks[(chain->blocks[i])].loss; // and it should also be inside the heaviest chains of MEMs of each sequence
		if( loss > usualLoss ) scores[i] -= ( loss - usualLoss );
		scores[i] -= ( (long long int)(blocks[(chain->blocks[i])].numUnsupported) * GetMinSupport(maxSize) ); // and be close to other MEMs
		if( scores[i] > scores[best] ) best = i;
	}
	if( best != 0 ){
		orderedBlocks = (int *)Allocate(n,sizeof(int));
		for( i = 0 ; i < n ; i++ ) orderedBlocks[i] = chain->blocks[((best+i)%n)];
		memcpy(chain->blocks,orderedBlocks,n*sizeof(int));
		free(orderedBlocks);
	}
	free(scores);
}

// Finds the heaviest chain of blocks (that were not used yet) that have the same order in all the sequences
// NOTE: the blocks are already sorted by their position in the reference. Since the chain is circular too, go around the reference 3 times.
//       If the chain has no beginning nor end, the same blocks will be repeated in the last times, and it has to be opened at some place
static void FindHeaviestChain(char *isUsed, Chain *chain){
	long long int *weights, *maxWeights, bestWeight, weight;
	unsigned long long int *spans;
	unsigned int space, numGaps;
	int *ids, *path, *prev, *lastPathPos;
	int i, j, k, n, s, limit, maxLookBack, numIds, pathSize, first, last, best;
	chain->numBlocks = 0;
	chain->weight = 0;
	chain->isClosed = 0;
	ids = (int *)Allocate(numBlocks,sizeof(int));
	numIds = 0;
	for( i = 0 ; i < numBlocks ; i++ ) if( !isUsed[i] ) ids[(numIds++)] = i;
	if( numIds == 0 ){
		free(ids);
		return;
	}
	n = (3*numIds);
	maxLookBack = (numIds > MAX_LOOK_BACK) ? MAX_LOOK_BACK : (numIds-1); // do not go back more than one turn
	weights = (long long int *)Allocate(n,sizeof(long long int)); // weight of the heaviest chain that ends in each block
	maxWeights = (long long int *)Allocate(n,sizeof(long long int)); // weight of the heaviest chain up to here
	prev = (int *)Allocate(n,sizeof(int)); // previous block in the chain
	for( i = 0 ; i < n ; i++ ){
		bestWeight = 0;
		prev[i] = (-1);
		limit = (i-maxLookBack);
		if( limit < 0 ) limit = 0;
		for( j = (i-1) ; j >= limit ; j-- ){
			if( maxWeights[j] <= bestWeight ) break; // none of the previous chains can be better
			if( weights[j] <= bestWeight ) continue;
			if( !GetLink(&(blocks[(ids[(j%numIds)])]),&(blocks[(ids[(i%numIds)])]),&space,&numGaps) ) continue;
			weight = ( weights[j] - GetGapsCost(numGaps,((numGaps>space/20)?(numGaps-space/20):0),10) ); // up to 5% of difference is still a similar distance
			if( weight > bestWeight ){
				bestWeight = weight;
				prev[i] = j;
			}
		}
		weights[i] = ( bestWeight + (long long int)(blocks[(ids[(i%numIds)])].size)*WEIGHT_UNIT );
		maxWeights[i] = ( i != 0 && maxWeights[(i-1)] > weights[i] ) ? maxWeights[(i-1)] : weights[i];
	}
	best = (2*numIds); // get the heaviest chain that ends in the last turn
	for( i = best ; i < n ; i++ ) if( weights[i] > weights[best] ) best = i;
	path = (int *)Allocate(n,sizeof(int)); // blocks of the chain, from the last one to the first one
	pathSize = 0;
	for( i = best ; i != (-1) ; i = prev[i] ) path[(pathSize++)] = i;
	spans = (unsigned long long int *)Allocate(numSeqs,sizeof(unsigned long long int));
	lastPathPos = (int *)Allocate(numIds,sizeof(int));
	for( i = 0 ; i < numIds ; i++ ) lastPathPos[i] = (-1);
	last = 0;
	for( first = 0 ; first < pathSize ; first++ ){ // look for a repeated block, which means that the chain is closed
		k = (path[first]%numIds);
		if( lastPathPos[k] != (-1) ) break;
		lastPathPos[k] = first;
	}
	if( first != pathSize ){ // the closed chain is between the two copies of the same block, and has to go around all the sequences exactly once
		last = lastPathPos[(path[first]%numIds)];
		chain->isClosed = 1;
		for( i = last ; i < first ; i++ ) AddToSpans(&(blocks[(ids[(path[(i+1)]%numIds)])]),&(blocks[(ids[(path[i]%numIds)])]),spans);
		if( (first-last) > 1 ) for( s = 0 ; s < numSeqs ; s++ ) if( spans[s] != seqSizes[s] ) chain->isClosed = 0;
	}
	if( chain->isClosed ) first--;
	else { // keep only the last blocks of the chain that fit inside one turn in all the sequences
		for( s = 0 ; s < numSeqs ; s++ ) spans[s] = (unsigned long long int)blocks[(ids[(path[0]%numIds)])].size;
		for( first = 0 ; first < (pathSize-1) ; first++ )
			if( !AddToSpans(&(blocks[(ids[(path[(first+1)]%numIds)])]),&(blocks[(ids[(path[first]%numIds)])]),spans) ) break;
		last = 0;
	}
	for( i = first ; i >= last ; i-- ) chain->blocks[(chain->numBlocks++)] = ids[(path[i]%numIds)];
	SetFirstBlock(chain);
	for( i = 0 ; i < chain->numBlocks ; i++ ) chain->weight += (long long int)(blocks[(chain->blocks[i])].size)*WEIGHT_UNIT;
	free(ids);
	free(weights);
	free(maxWeights);
	free(prev);
	free(path);
	free(spans);
	free(lastPathPos);
}

// Finds the heaviest chain and all the others without the same blocks that are not much lighter
static int FindChains(Chain *chains){
	char *isUsed;
	int i, numChains;
	isUsed = (char *)Allocate(numBlocks,sizeof(char));
	for( numChains = 0 ; numChains < MAX_CHAINS ; numChains++ ){
		chains[numChains].blocks = (int *)Allocate(numBlocks,sizeof(int));
		FindHeaviestChain(isUsed,&(chains[numChains]));
		if( chains[numChains].numBlocks == 0 || chains[numChains].weight*100 < chains[0].weight*MIN_CHAIN_PERCENTAGE ){
			free(chains[numChains].blocks);
			break;
		}
		for( i = 0 ; i < chains[numChains].numBlocks ; i++ ) isUsed[(chains[numChains].blocks[i])] = 1;
	}
	free(isUsed);
	return numChains;
}

/* ----------------------------------------------------------------- *
 *  Heaviest Increasing Subsequence (HIS) of MEMs                    *
 * ----------------------------------------------------------------- */

typedef struct _HISData {
	MatchList parts; // matches relative to the new first positions of both sequences
	int *firstStart, *firstEnd; // for each position of the reference, the first match that starts there and the first one that ends there
	int *nextStart, *nextEnd; // for each match, the next one that starts or ends at the same position of the reference
	int maxParts;
	unsigned int *maxWeights; // binary indexed tree with the maximum weights of the chains that end up to each position of the query
} HISData;

static void InitializeHIS(HISData *his){
	memset(his,0,sizeof(HISData));
	his->firstStart = (int *)Allocate((size_t)refSize+1,sizeof(int));
	his->firstEnd = (int *)Allocate((size_t)refSize+1,sizeof(int));
	his->maxWeights = (unsigned int *)Allocate((size_t)maxSize+1,sizeof(unsigned int));
}

static void FreeHIS(HISData *his){
	free(his->parts.matches);
	free(his->firstStart);
	free(his->firstEnd);
	free(his->nextStart);
	free(his->nextEnd);
	free(his->maxWeights);
}

// Finds the weight of the heaviest increasing subsequence of matches when the reference and the query are cut at these positions
static unsigned int GetHISWeight(HISData *his, MatchList *list, unsigned int querySize, unsigned int refCut, unsigned int queryCut){
	unsigned int refPos, queryPos, pos, size, partSize, weight, bestWeight;
	Match *match;
	int i;
	his->parts.numMatches = 0;
	for( i = 0 ; i < list->numMatches ; i++ ){
		match = &(list->matches[i]);
		refPos = GetDistance(refCut,match->refPos,refSize);
		queryPos = GetDistance(queryCut,match->queryPos,querySize);
		for( size = (unsigned int)(match->size) ; size != 0 ; size -= partSize ){ // split the match if any of the cuts is inside of it
			partSize = size;
			if( partSize > (refSize-refPos) ) partSize = (refSize-refPos);
			if( partSize > (querySize-queryPos) ) partSize = (querySize-queryPos);
			AddMatch(refPos,queryPos,(int)partSize,(void *)&(his->parts));
			refPos = GetPosition(refPos,partSize,refSize);
			queryPos = GetPosition(queryPos,partSize,querySize);
		}
	}
	if( his->parts.numMatches > his->maxParts ){
		his->maxParts = his->parts.maxMatches;
		free(his->nextStart);
		free(his->nextEnd);
		his->nextStart = (int *)Allocate(his->maxParts,sizeof(int));
		his->nextEnd = (int *)Allocate(his->maxParts,sizeof(int));
	}
	for( pos = 0 ; pos <= refSize ; pos++ ){
		his->firstStart[pos] = (-1);
		his->firstEnd[pos] = (-1);
	}
	for( i = 0 ; i < his->parts.numMatches ; i++ ){
		match = &(his->parts.matches[i]);
		his->nextStart[i] = his->firstStart[(match->refPos)];
		his->firstStart[(match->refPos)] = i;
		his->nextEnd[i] = his->firstEnd[(match->refPos+(unsigned int)(match->size))];
		his->firstEnd[(match->refPos+(unsigned int)(match->size))] = i;
	}
	memset(his->maxWeights,0,((size_t)querySize+1)*sizeof(unsigned int));
	bestWeight = 0;
	for( refPos = 0 ; refPos < refSize ; refPos++ ){
		for( i = his->firstEnd[refPos] ; i != (-1) ; i = his->nextEnd[i] ){ // the chains that end here can now be extended
			match = &(his->parts.matches[i]);
			weight = (unsigned int)(match->weight);
			for( pos = (match->queryPos+(unsigned int)(match->size)) ; pos <= querySize ; pos += (pos & (~pos+1U)) )
				if( weight > his->maxWeights[pos] ) his->maxWeights[pos] = weight;
		}
		for( i = his->firstStart[refPos] ; i != (-1) ; i = his->nextStart[i] ){
			match = &(his->parts.matches[i]);
			weight = 0; // heaviest chain that ends before this match in both sequences
			for( pos = match->queryPos ; pos != 0 ; pos -= (pos & (~pos+1U)) )
				if( his->maxWeights[pos] > weight ) weight = his->maxWeights[pos];
			weight += (unsigned int)(match->size);
			match->weight = (long long int)weight;
			if( weight > bestWeight ) bestWeight = weight;
		}
	}
	return bestWeight;
}

/* ----------------------------------------------------------------- *
 *  Start chosen by the user                                         *
 * ----------------------------------------------------------------- */

// Gets a copy of one region of a circular sequence
static char *CopyRegion(char *text, unsigned int textSize, unsigned int pos, unsigned int size){
	char *region;
	unsigned int i;
	region = (char *)Allocate((size_t)size+1,sizeof(char));
	for( i = 0 ; i < size ; i++ ){
		region[i] = text[pos];
		if( (++pos) == textSize ) pos = 0;
	}
	return region;
}

// Finds the position inside a region of the query that corresponds to one position of the same region of the reference
// NOTE: all the positions are relative to the anchor. If the regions are too large, only the letters closer to that position are aligned
static unsigned int AlignRegions(char *refChars, char *queryChars, unsigned int querySize, Match *anchor, unsigned int refStart, unsigned int refEnd, unsigned int queryStart, unsigned int queryEnd, unsigned int refOffset){
	char *refRegion, *queryRegion;
	unsigned int queryOffset, leftSize, rightSize;
	if( queryStart >= queryEnd ) return queryEnd; // this region does not exist in the query
	if( (refEnd-refStart) > MAX_REGION_SIZE || (queryEnd-queryStart) > MAX_REGION_SIZE ){
		leftSize = (refOffset-refStart); // the position in the query should be at the same distance from the closest match
		rightSize = (refEnd-refOffset);
		if( leftSize <= rightSize ) queryOffset = ( (leftSize < (queryEnd-queryStart)) ? (queryStart+leftSize) : queryEnd );
		else queryOffset = ( (rightSize < (queryEnd-queryStart)) ? (queryEnd-rightSize) : queryStart );
		if( leftSize > (queryOffset-queryStart) ) leftSize = (queryOffset-queryStart);
		if( rightSize > (queryEnd-queryOffset) ) rightSize = (queryEnd-queryOffset);
		if( leftSize > (MAX_REGION_SIZE/2) ) leftSize = (MAX_REGION_SIZE/2);
		if( rightSize > (MAX_REGION_SIZE/2) ) rightSize = (MAX_REGION_SIZE/2);
		if( rightSize == 0 ) return queryOffset;
		refStart = (refOffset-leftSize);
		refEnd = (refOffset+rightSize);
		queryStart = (queryOffset-leftSize);
		queryEnd = (queryOffset+rightSize);
	}
	refRegion = CopyRegion(refChars,refSize,GetPosition(anchor->refPos,refStart,refSize),(refEnd-refStart));
	queryRegion = CopyRegion(queryChars,querySize,GetPosition(anchor->queryPos,queryStart,querySize),(queryEnd-queryStart));
	queryOffset = ( queryStart + AlignPosition(refRegion,(refEnd-refStart),queryRegion,(queryEnd-queryStart),(refOffset-refStart)) );
	free(refRegion);
	free(queryRegion);
	return queryOffset;
}

// Finds the position of the query that corresponds to one position of the reference
// NOTE: "isSafe" is set if it is inside a match, or between two matches that are close and at almost the same distance in both sequences
static unsigned int GetCorrespondingPosition(MatchList *list, char *refChars, char *queryChars, unsigned int querySize, unsigned int refPos, int *isSafe){
	RelativeMatch *matches, *left, *right;
	Match *anchor;
	long long int *weights, bestWeight;
	unsigned int refOffset, queryOffset, leftMargin, rightMargin;
	long long int refRegionSize, queryRegionSize;
	int i, n, anchorId, minSize, *prev;
	(*isSafe) = 0;
	if( list->numMatches == 0 ) return ( refPos % querySize );
	bestWeight = SetMatchWeights(list,querySize);
	anchorId = (-1); // the largest match of the heaviest chain
	for( i = 0 ; i < list->numMatches ; i++ )
		if( list->matches[i].weight == bestWeight && ( anchorId == (-1) || list->matches[i].size > list->matches[anchorId].size ) ) anchorId = i;
	anchor = &(list->matches[anchorId]);
	matches = (RelativeMatch *)Allocate((size_t)(list->numMatches)+1,sizeof(RelativeMatch));
	weights = (long long int *)Allocate((size_t)(list->numMatches)+1,sizeof(long long int));
	prev = (int *)Allocate((size_t)(list->numMatches)+1,sizeof(int));
	n = GetRelativeMatches(list,anchorId,querySize,0,matches);
	FindMatchChains(matches,n,0,querySize,weights,prev);
	minSize = ( GetAutomaticMinMemSize(maxSize) + SAFE_EXTRA_SIZE );
	refOffset = GetDistance(anchor->refPos,refPos,refSize);
	right = &(matches[(n-1)]); // closest match after the position (or the anchor, one turn later)
	left = &(matches[0]); // closest match before the position (or the anchor)
	for( i = prev[(n-1)] ; i > 0 ; i = prev[i] ){
		if( matches[i].size < minSize ) continue;
		if( matches[i].refPos > refOffset ) right = &(matches[i]);
		else {
			left = &(matches[i]);
			break;
		}
	}
	if( (refOffset - left->refPos) < (unsigned int)(left->size) ){ // inside the match
		queryOffset = ( left->queryPos + (refOffset - left->refPos) );
		if( left->size >= minSize ) (*isSafe) = 1;
	} else {
		refRegionSize = ( (long long int)(right->refPos) - (long long int)(left->refPos) - (long long int)(left->size) );
		queryRegionSize = ( (long long int)(right->queryPos) - (long long int)(left->queryPos) - (long long int)(left->size) );
		if( refRegionSize <= SAFE_REGION_SIZE && refRegionSize <= (long long int)(refSize/4) && left->size >= minSize && right->size >= minSize
			&& llabs(refRegionSize-queryRegionSize) <= MAX_SAFE_REGION_CHANGE ) (*isSafe) = 1;
		leftMargin = (unsigned int)( (left->size/2 < MATCH_MARGIN) ? (left->size/2) : MATCH_MARGIN );
		rightMargin = (unsigned int)( (right->size/2 < MATCH_MARGIN) ? (right->size/2) : MATCH_MARGIN );
		if( (right->refPos + rightMargin) > refSize ) rightMargin = 0; // the anchor is already in the next turn
		queryOffset = AlignRegions(refChars,queryChars,querySize,anchor,
			(left->refPos + (unsigned int)(left->size) - leftMargin),(right->refPos + rightMargin),
			(left->queryPos + (unsigned int)(left->size) - leftMargin),(right->queryPos + rightMargin),refOffset);
	}
	free(matches);
	free(weights);
	free(prev);
	return GetPosition(anchor->queryPos,(queryOffset%querySize),querySize);
}

// Checks if the letters after (or before, if the direction is -1) these positions of the reference and of the query are really similar
static int IsSimilarSide(char *refChars, unsigned int refPos, char *queryChars, unsigned int querySize, unsigned int queryPos, int direction){
	int numLetters;
	numLetters = NUM_COMPARED_LETTERS;
	if( (unsigned int)numLetters > (refSize+1)/2 ) numLetters = (int)((refSize+1)/2);
	if( (unsigned int)numLetters > (querySize+1)/2 ) numLetters = (int)((querySize+1)/2);
	return ( CountDifferences(refChars,refSize,refPos,queryChars,querySize,queryPos,numLetters,direction)*NUM_COMPARED_LETTERS <= numLetters*MAX_DIFFERENT_LETTERS );
}

// Changes the current strand of the query, that is also in its smallest rotation
static void UseOtherStrand(int seqId){
	ReverseComplementSequence(allSequences[seqId]->chars,seqSizes[seqId]);
	isReversed[seqId] = !isReversed[seqId];
	seqRotations[seqId] = GetDistance(seqRotations[seqId],0,seqSizes[seqId]); // the rotation is now at the other side of the start of the sequence
}

// Checks if the query has letters similar to the first ones of the gene at this position
static int IsSimilarStart(Gene *gene, char *queryChars, unsigned int querySize, unsigned int queryPos){
	int numLetters;
	numLetters = NUM_COMPARED_LETTERS;
	if( (unsigned int)numLetters > gene->size ) numLetters = (int)(gene->size);
	return ( CountDifferences(gene->letters,gene->size,0,queryChars,querySize,queryPos,numLetters,1)*NUM_COMPARED_LETTERS <= numLetters*MAX_DIFFERENT_LETTERS );
}

// Checks if the chosen start is in the place where the gene was found in the query, instead of in the expected position, and corrects this position
// NOTE: "sureGene" is the version of the gene that was found, if it is so similar that it is certainly the same gene, or NULL otherwise
// NOTE: returns 1 if the new position is reliable
// NOTE: if it is not, the position is only changed if "isChangeAllowed" is set
// NOTE: if the expected position is safe, it is only changed if the gene is far from it or in the other strand
static int CheckFoundPlace(int seqId, char *refChars, unsigned int refPos, GeneLocation *location, Gene *sureGene, int isSafe, int isChangeAllowed, unsigned int *queryPos){
	unsigned int distance;
	int isReliable;
	if( location->isReversed == 0 ){
		distance = GetDistance(location->pos,(*queryPos),seqSizes[seqId]);
		if( distance > (seqSizes[seqId]-distance) ) distance = (seqSizes[seqId]-distance);
		if( distance <= MAX_CLOSE_DISTANCE && location->numDifferences == 0 ){ // an exact copy so close to the expected position does not exist only by chance
			(*queryPos) = location->pos;
			return 1;
		}
		if( distance <= MAX_PLACE_DISTANCE && location->isSignificant ) return 1; // it was already the right place
		if( distance <= MAX_CLOSE_DISTANCE && isSafe ) return 1;
	} else {
		distance = UINT_MAX;
		UseOtherStrand(seqId);
	}
	isReliable = ( IsSimilarSide(refChars,refPos,allSequences[seqId]->chars,seqSizes[seqId],location->pos,1)
		|| IsSimilarSide(refChars,refPos,allSequences[seqId]->chars,seqSizes[seqId],location->pos,(-1)) );
	if( !isReliable && sureGene != NULL ){
		if( distance <= MAX_CLOSE_DISTANCE && !IsSimilarStart(sureGene,allSequences[seqId]->chars,seqSizes[seqId],location->pos) )
			return 1; // the gene is there, but it is not possible to know better where it starts, because its first letters are too different
		isReliable = 1;
	}
	if( isReliable || ( isChangeAllowed && distance > MAX_CLOSE_DISTANCE ) ) (*queryPos) = location->pos;
	else if( location->isReversed ) UseOtherStrand(seqId); // go back to the original strand
	return isReliable;
}

// Checks if any of these genes starts very close to the expected position of the query, and corrects this position
// NOTE: small sequences can also exist there only by chance, so they must be exactly equal
// NOTE: the new place must be much better than the expected one, with at least one difference less for every two letters of distance between them
static int FindStartNearby(int seqId, Gene *genes, int numGenes, unsigned int *queryPos){
	GeneLocation location;
	Gene gene;
	unsigned int start, regionSize, distance, newPos, bestPos;
	double differences, bestDifferences;
	char *region;
	int i, maxDifferences, numExpectedDifferences, isFound;
	bestPos = 0;
	bestDifferences = 1.0;
	for( i = 0 ; i < numGenes ; i++ ){
		gene = genes[i];
		if( gene.size > NUM_NEARBY_LETTERS ) gene.size = NUM_NEARBY_LETTERS;
		regionSize = ( gene.size + 2*MAX_CLOSE_DISTANCE );
		if( regionSize > seqSizes[seqId]/2 ) continue;
		maxDifferences = ( gene.size < NUM_COMPARED_LETTERS ) ? 0 : (int)((gene.size*MAX_SURE_DIFFERENCES_PERCENTAGE)/100);
		start = GetDistance(MAX_CLOSE_DISTANCE,(*queryPos),seqSizes[seqId]);
		region = CopyRegion(allSequences[seqId]->chars,seqSizes[seqId],start,regionSize);
		isFound = FindGene(region,(regionSize+1),gene.letters,(int)(gene.size),maxDifferences,&location); // the end of the region is not connected to its beginning
		free(region);
		if( !isFound || location.isReversed || location.numCopies != 1 ) continue;
		newPos = GetPosition(start,location.pos,seqSizes[seqId]);
		if( location.numDifferences != 0 ){
			if( !IsSimilarStart(&gene,allSequences[seqId]->chars,seqSizes[seqId],newPos) ) continue;
			distance = ( (location.pos > MAX_CLOSE_DISTANCE) ? (location.pos-MAX_CLOSE_DISTANCE) : (MAX_CLOSE_DISTANCE-location.pos) );
			numExpectedDifferences = CountDifferences(gene.letters,gene.size,0,allSequences[seqId]->chars,seqSizes[seqId],(*queryPos),(int)(gene.size),1);
			if( (long long int)(numExpectedDifferences-location.numDifferences)*2 < (long long int)distance ) continue;
		}
		differences = ( (double)(location.numDifferences)/gene.size );
		if( differences >= bestDifferences ) continue;
		bestDifferences = differences;
		bestPos = newPos;
	}
	if( bestDifferences == 1.0 ) return 0;
	(*queryPos) = bestPos;
	return 1;
}

// Searches for the chosen start in both strands of the query, when the query is not similar to the reference at the expected position (of its smallest
// rotation), and corrects this position if it is found in another place
// NOTE: returns if the new position is reliable
// NOTE: if the expected position is safe, or if the previous letters are similar there, it is only corrected when the new one is also reliable
static int FindMovedPlace(int seqId, char *refChars, unsigned int refPos, unsigned int numLetters, Gene *genes, int numGenes, int isSafe, unsigned int *queryPos){
	GeneLocation location, geneLocation;
	char *letters;
	int best, isPlaceKept, isFound, isGeneFound, isSureGene;
	isPlaceKept = ( isSafe || IsSimilarSide(refChars,refPos,allSequences[seqId]->chars,seqSizes[seqId],(*queryPos),(-1)) );
	if( numLetters > refSize/2 ) numLetters = (refSize/2);
	if( numLetters > seqSizes[seqId]/2 ) numLetters = (seqSizes[seqId]/2);
	isFound = 0;
	while( 1 ){ // first, search for the letters that come after the chosen position in the reference
		letters = CopyRegion(refChars,refSize,refPos,numLetters);
		if( FindGene(allSequences[seqId]->chars,seqSizes[seqId],letters,(int)numLetters,(int)((numLetters*MAX_DIFFERENCES_PERCENTAGE)/100),&geneLocation)
				&& geneLocation.isSignificant && geneLocation.numCopies == 1 && geneLocation.otherDifferences == (-1) ){
			if( CheckFoundPlace(seqId,refChars,refPos,&geneLocation,NULL,isPlaceKept,0,queryPos) ){
				free(letters);
				return 1;
			}
			if( !isFound ) location = geneLocation;
			isFound = 1;
		}
		free(letters);
		numLetters /= 4; // the last letters can be in another place, so try again with only the first ones
		if( numLetters < MIN_START_LETTERS ) break;
	}
	if( numGenes > 0 ){ // then, search for the versions of the gene that were given by the user, because one of them can be more similar to the query
		best = FindMostSimilarGene(allSequences[seqId]->chars,seqSizes[seqId],genes,numGenes,&geneLocation);
		isGeneFound = ( best != (-1) && geneLocation.numCopies == 1 && ( geneLocation.otherDifferences == (-1) || geneLocation.numDifferences == 0 ) );
		if( isGeneFound ){
			isSureGene = ( geneLocation.isSignificant && geneLocation.otherDifferences == (-1) && geneLocation.numDifferences*100 <= (int)(genes[best].size)*MAX_SURE_DIFFERENCES_PERCENTAGE );
			if( CheckFoundPlace(seqId,refChars,refPos,&geneLocation,(isSureGene)?(&(genes[best])):NULL,isPlaceKept,(!isFound && !isPlaceKept),queryPos) ) return 1;
			if( !isFound ) return isSafe;
		}
	}
	if( isFound && !isPlaceKept ) CheckFoundPlace(seqId,refChars,refPos,&location,NULL,0,1,queryPos);
	return isSafe;
}

/* ----------------------------------------------------------------- *
 *  Main functions                                                   *
 * ----------------------------------------------------------------- */

// Chooses the chain where the sequences should be cut and checks if the new position of each sequence is reliable
static int ChooseChain(Chain *chains, int numChains, int minMemSize, char *isReliable, int verbose){
	MatchList list;
	HISData his;
	Match *match;
	CommonBlock *block, *firstBlock;
	unsigned int *cutWeights, *testWeights, *testShifts, testCut, shift, distance;
	long long int weight, bestWeight, loss;
	int i, k, s, best;
	best = 0;
	if( numChains > 1 || chains[0].weight < (long long int)SAFE_CHAIN_SIZE*WEIGHT_UNIT ){
		if( verbose ){
			if( numChains == 1 ) printf("> Checking the heaviest chain ... ");
			else printf("> Comparing the %d heaviest chains ... ",numChains);
			fflush(stdout);
		}
		cutWeights = (unsigned int *)Allocate((size_t)numChains*(size_t)numSeqs,sizeof(unsigned int));
		testWeights = (unsigned int *)Allocate((size_t)NUM_TEST_CUTS*(size_t)numSeqs,sizeof(unsigned int));
		testShifts = (unsigned int *)Allocate((size_t)NUM_TEST_CUTS*(size_t)numSeqs,sizeof(unsigned int));
		list.matches = NULL;
		list.numMatches = 0;
		list.maxMatches = 0;
		InitializeHIS(&his);
		firstBlock = &(blocks[(chains[0].blocks[0])]);
		for( s = 1 ; s < numSeqs ; s++ ){
			GetMatches(s,minMemSize,&list);
			for( k = 0 ; k < numChains ; k++ ){ // cut the sequences at the beginning of each chain
				block = &(blocks[(chains[k].blocks[0])]);
				cutWeights[(k*numSeqs+s)] = GetHISWeight(&his,&list,seqSizes[s],block->positions[0],block->positions[s]);
			}
			for( i = 0 ; i < NUM_TEST_CUTS ; i++ ){ // cut the query at regular intervals
				testCut = GetPosition(firstBlock->positions[s],(unsigned int)( ((unsigned long long int)(i+1)*seqSizes[s])/(NUM_TEST_CUTS+1) ),seqSizes[s]);
				testWeights[(i*numSeqs+s)] = GetHISWeight(&his,&list,seqSizes[s],firstBlock->positions[0],testCut);
				testShifts[(i*numSeqs+s)] = GetDistance((firstBlock->positions[0]%seqSizes[s]),testCut,seqSizes[s]); // rotation of the query relative to the reference
			}
		}
		bestWeight = LLONG_MIN;
		for( k = 0 ; k < numChains ; k++ ){
			weight = 0;
			for( s = 1 ; s < numSeqs ; s++ ) weight += (long long int)cutWeights[(k*numSeqs+s)];
			weight -= ( (long long int)(blocks[(chains[k].blocks[0])].numUnsupported) * (GetMinSupport(maxSize)/WEIGHT_UNIT) );
			if( weight > bestWeight ){
				bestWeight = weight;
				best = k;
			}
		}
		block = &(blocks[(chains[best].blocks[0])]);
		for( s = 1 ; s < numSeqs ; s++ ){ // the chosen rotation must be better than all the others that are not close to it
			shift = GetDistance((block->positions[0]%seqSizes[s]),block->positions[s],seqSizes[s]);
			for( i = 0 ; i < NUM_TEST_CUTS ; i++ ){
				distance = GetDistance(shift,testShifts[(i*numSeqs+s)],seqSizes[s]);
				if( distance <= (seqSizes[s]/10) || distance >= (seqSizes[s]-seqSizes[s]/10) ) continue;
				if( testWeights[(i*numSeqs+s)] >= cutWeights[(best*numSeqs+s)] ) isReliable[s] = 0;
			}
		}
		free(cutWeights);
		free(testWeights);
		free(testShifts);
		free(list.matches);
		FreeHIS(&his);
		if( verbose ) printf("OK\n");
	}
	block = &(blocks[(chains[best].blocks[0])]);
	for( s = 1 ; s < numSeqs ; s++ ){ // the first block must be inside (or very close to) the heaviest chain of MEMs of each sequence
		match = GetUniqueMatchAt(s,block->positions[0]);
		loss = ( bestChainWeights[s] - match->weight );
		if( loss > MAX_SAFE_LOSS*WEIGHT_UNIT && loss > bestChainWeights[s]/MAX_SAFE_LOSS_FRACTION ) isReliable[s] = 0;
		if( match->support < GetMinSupport(seqSizes[s]) ) isReliable[s] = 0; // there must be other MEMs around it, and it cannot be inside a repeat
	}
	return best;
}

// Minimum MEM size that finds small common blocks, but that does not find too many MEMs that exist only by chance
int GetAutomaticMinMemSize(unsigned int sequenceSize){
	double sizeLog;
	int minSize, minSizeForLarge;
	sizeLog = ( log2((double)sequenceSize) / 2.0 ); // each string with this size (log4) exists, on average, once in the sequence
	minSize = ( (int)floor( sizeLog + 0.5 ) + 1 );
	minSizeForLarge = (int)ceil( 2.0*sizeLog + log2(0.75/20000.0)/2.0 ); // around 20000 random MEMs in each sequence
	return ( minSizeForLarge > minSize ) ? minSizeForLarge : minSize;
}

// Prepares the data shared by all the steps, and returns the minimum MEM size that should be used
static int InitializeSharedData(int minMemSize, int isRefReversed, int verbose){
	int i, s, autoMemSize;
	numSeqs = numSequences;
	refSize = allSequences[0]->size;
	seqSizes = (unsigned int *)Allocate(numSeqs,sizeof(unsigned int));
	seqRotations = (unsigned int *)Allocate(numSeqs,sizeof(unsigned int));
	isReversed = (char *)Allocate(numSeqs,sizeof(char));
	isReversed[0] = (char)isRefReversed;
	maxSize = 0;
	for( s = 0 ; s < numSeqs ; s++ ){
		seqSizes[s] = allSequences[s]->size;
		seqRotations[s] = UINT_MAX; // not known yet
		if( seqSizes[s] > maxSize ) maxSize = seqSizes[s];
	}
	savedMatches = (SavedMatchList *)Allocate(numSeqs,sizeof(SavedMatchList));
	numSavedMatches = 0;
	uniqueMatches = (MatchList *)Allocate(numSeqs,sizeof(MatchList));
	bestChainWeights = (long long int *)Allocate(numSeqs,sizeof(long long int));
	logCosts = (int *)Allocate(LOG_COSTS_SIZE,sizeof(int));
	for( i = 0 ; i < LOG_COSTS_SIZE ; i++ ) logCosts[i] = (int)( 0.5*WEIGHT_UNIT*log2(1.0+(double)i) + 0.5 );
	blocks = NULL;
	numBlocks = 0;
	if( verbose ){
		printf("> Building index of the reference sequence \"%.50s\" (%u bp) ... ",allSequences[0]->name,refSize);
		fflush(stdout);
	}
	LoadRotatedSequence(0);
	BuildReferenceIndex(allSequences[0]->chars,refSize,1,0);
	FreeSequenceChars(allSequences[0]);
	if( verbose ) printf("OK\n");
	autoMemSize = GetAutomaticMinMemSize(maxSize);
	if( minMemSize <= 0 ) return autoMemSize;
	if( verbose && minMemSize < (autoMemSize-1) )
		printf("> WARNING: Most of the MEMs with only %d bp exist by chance in sequences of this size (the automatic value is %d bp)\n",minMemSize,autoMemSize);
	return minMemSize;
}

static void FreeSharedData(){
	int s;
	FreeBlocks();
	FreeSavedMatches();
	FreeReferenceIndex();
	for( s = 0 ; s < numSeqs ; s++ ) free(uniqueMatches[s].matches);
	free(uniqueMatches);
	free(savedMatches);
	free(bestChainWeights);
	free(seqSizes);
	free(seqRotations);
	free(isReversed);
	free(logCosts);
}

// Creates a rotation where all the new positions are reliable
static Rotation *CreateRotation(int minMemSize){
	Rotation *rotation;
	int s;
	rotation = (Rotation *)Allocate(1,sizeof(Rotation));
	rotation->newStarts = (unsigned int *)Allocate(numSeqs,sizeof(unsigned int));
	rotation->isReliable = (char *)Allocate(numSeqs,sizeof(char));
	rotation->isReversed = (char *)Allocate(numSeqs,sizeof(char));
	rotation->minMemSize = minMemSize;
	for( s = 0 ; s < numSeqs ; s++ ){
		rotation->isReliable[s] = 1;
		rotation->isReversed[s] = isReversed[s];
		if( isReversed[s] ) rotation->numReversed++;
	}
	return rotation;
}

// Finds the best rotation for all the loaded sequences
// NOTE: if the minimum MEM size is 0, it is set automatically
// NOTE: returns NULL if there are no blocks common to all the sequences
Rotation *FindBestRotation(int minMemSize, int verbose){
	Rotation *rotation;
	Chain *chains;
	CommonBlock *block;
	int i, s, isAutomatic, numChains, best;
	isAutomatic = ( minMemSize <= 0 );
	minMemSize = InitializeSharedData(minMemSize,0,verbose);
	FindCommonBlocks(minMemSize,verbose);
	if( numBlocks == 0 && isAutomatic && minMemSize > 1 ){ // try again with a smaller size, but only once, because then most MEMs would exist only by chance
		minMemSize--;
		FreeSavedMatches();
		FindCommonBlocks(minMemSize,verbose);
	}
	rotation = NULL;
	if( numBlocks != 0 ){
		rotation = CreateRotation(minMemSize);
		chains = (Chain *)Allocate(MAX_CHAINS,sizeof(Chain));
		numChains = FindChains(chains);
		best = ChooseChain(chains,numChains,minMemSize,rotation->isReliable,verbose);
		rotation->numCommonBlocks = numBlocks;
		rotation->isClosedChain = chains[best].isClosed;
		rotation->chainSize = chains[best].numBlocks;
		rotation->chain = (CommonBlock *)Allocate(rotation->chainSize,sizeof(CommonBlock));
		for( i = 0 ; i < rotation->chainSize ; i++ ){
			block = &(blocks[(chains[best].blocks[i])]);
			rotation->chain[i] = (*block);
			rotation->chain[i].positions = (unsigned int *)Allocate(numSeqs,sizeof(unsigned int));
			for( s = 0 ; s < numSeqs ; s++ ) // convert to the positions in the sequences before being rotated
				rotation->chain[i].positions[s] = GetPosition(block->positions[s],seqRotations[s],seqSizes[s]);
			rotation->chainBasePairs += (long long int)(block->size);
		}
		for( s = 0 ; s < numSeqs ; s++ ){
			rotation->newStarts[s] = rotation->chain[0].positions[s];
			if( !(rotation->isReliable[s]) ) rotation->numUnreliable++;
		}
		for( i = 0 ; i < numChains ; i++ ) free(chains[i].blocks);
		free(chains);
	}
	FreeSharedData();
	return rotation;
}

// Finds the position of all the loaded sequences that corresponds to this position of the first one (0-based ; in the chosen strand)
// NOTE: "numLetters" is the size of the gene that starts there, and "genes" are all the known versions of that gene (if there are any)
// NOTE: each sequence is only compared with the first one, so it is not affected by any of the others
Rotation *FindChosenRotation(unsigned int refStart, int isRefReversed, unsigned int numLetters, Gene *genes, int numGenes, int minMemSize, int verbose){
	Rotation *rotation;
	MatchList list;
	Gene refStartGene;
	char *refChars, *queryChars;
	unsigned int refPos, queryPos;
	int s, isSafe;
	minMemSize = InitializeSharedData(minMemSize,isRefReversed,verbose);
	rotation = CreateRotation(minMemSize);
	rotation->newStarts[0] = refStart;
	refPos = GetDistance(seqRotations[0],refStart,refSize);
	LoadRotatedSequence(0);
	refChars = CopyRegion(allSequences[0]->chars,refSize,0,refSize);
	FreeSequenceChars(allSequences[0]);
	refStartGene.name = NULL; // the letters that come after the chosen position
	refStartGene.size = ( refSize < NUM_NEARBY_LETTERS ) ? refSize : NUM_NEARBY_LETTERS;
	refStartGene.letters = CopyRegion(refChars,refSize,refPos,refStartGene.size);
	list.matches = NULL;
	list.numMatches = 0;
	list.maxMatches = 0;
	if( verbose ) printf("> Searching for the same place in the other sequences ...\n");
	for( s = 1 ; s < numSeqs ; s++ ){
		SearchMatchesInBestStrand(s,minMemSize,&list);
		LoadRotatedSequence(s);
		queryPos = GetCorrespondingPosition(&list,refChars,allSequences[s]->chars,seqSizes[s],refPos,&isSafe);
		queryChars = allSequences[s]->chars;
		if( !IsSimilarSide(refChars,refPos,queryChars,seqSizes[s],queryPos,1) // the best evidence is when the next letters are similar, either here or very close to here
				&& !FindStartNearby(s,&refStartGene,1,&queryPos) && !FindStartNearby(s,genes,numGenes,&queryPos)
				&& !FindMovedPlace(s,refChars,refPos,numLetters,genes,numGenes,isSafe,&queryPos) ){
			rotation->isReliable[s] = 0;
			rotation->numUnreliable++;
		}
		FreeSequenceChars(allSequences[s]);
		rotation->newStarts[s] = GetPosition(queryPos,seqRotations[s],seqSizes[s]);
		rotation->isReversed[s] = isReversed[s];
		if( isReversed[s] ) rotation->numReversed++;
		if( verbose ){
			printf(":: \"%.50s\" (%u bp) : %d MEMs%s\n",allSequences[s]->name,seqSizes[s],list.numMatches,(isReversed[s])?" (opposite strand)":"");
			fflush(stdout);
		}
	}
	free(list.matches);
	free(refStartGene.letters);
	free(refChars);
	FreeSharedData();
	return rotation;
}

void FreeRotation(Rotation *rotation){
	int i;
	if( rotation == NULL ) return;
	for( i = 0 ; i < rotation->chainSize ; i++ ) free(rotation->chain[i].positions);
	free(rotation->chain);
	free(rotation->newStarts);
	free(rotation->isReliable);
	free(rotation->isReversed);
	free(rotation);
}
