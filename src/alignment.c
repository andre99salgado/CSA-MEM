/* ================================================================= *
 *  alignment.c : Alignment of small regions (CSA-MEM)               *
 *                                                                   *
 *  CSA-MEM: Enhancing Circular DNA Multiple Alignment through Text  *
 *           Indexing Algorithms                                     *
 *                                                                   *
 *  This file is subject to the terms and conditions defined in the  *
 *  file 'LICENSE', which is part of this source code package.       *
 * ================================================================= */

/*
 * These functions are only used when the place where the sequences should start is chosen by the user:
 *  - FindGene() finds a gene in a circular sequence, even if it is not exactly the same, using the algorithm of Myers (1999) to
 *    compare 64 letters of the gene at the same time.
 *  - FindMostSimilarGene() does the same when there are several versions of the gene, that came from different species.
 *  - AlignPosition() finds which position of a region corresponds to a position of the same region in another sequence, using a
 *    global alignment with affine gap costs (Gotoh, 1982).
 *  - CountDifferences() checks if two sequences are really similar next to the chosen positions.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include "sequence.h"
#include "alignment.h"

#define MATCH_SCORE 5
#define TRANSITION_SCORE 0 // changes between A and G, or between C and T, are much more frequent than the others
#define TRANSVERSION_SCORE (-4)
#define GAP_OPEN_SCORE (-16)
#define GAP_EXTEND_SCORE (-1) // the sizes of the variable regions can be very different
#define MIN_SCORE (INT_MIN/4)
#define WORD_BITS 64
#define MAX_NEARBY_DISTANCE 1000 // after knowing where one version of the gene is, the other ones are only searched up to this number of letters around it

typedef unsigned long long int Word;

static void *AllocateArray(size_t num, size_t size){
	void *pointer;
	pointer = calloc((num==0)?1:num,size);
	if( pointer == NULL ){
		printf("\n> ERROR: Not enough memory\n");
		exit(-1);
	}
	return pointer;
}

static __inline int GetLetterCode(char c){
	switch(c){
		case 'A': return 0;
		case 'G': return 1;
		case 'C': return 2;
		case 'T': return 3;
		default: return 4; // 'N'
	}
}

static __inline int GetScore(int a, int b){
	if( a == 4 || b == 4 ) return 0; // an unknown letter
	if( a == b ) return MATCH_SCORE;
	return ( (a>>1) == (b>>1) ) ? TRANSITION_SCORE : TRANSVERSION_SCORE;
}

// Calculates the scores of the best alignments between the first "numRows" letters of a sequence and all the prefixes of the other one
// NOTE: "scores" is for the best alignment of all, and "gapScores" is for the best one that ends with a letter of the first sequence next to a gap
// NOTE: if "step" is -1, both sequences are read backwards, and so the pointers must be at their last letters
// NOTE: if "isLastAligned" is set, the last letter of the first sequence cannot be followed by any letter of the second one next to a gap
static void AlignPrefixes(char *first, unsigned int numRows, char *second, unsigned int secondSize, int step, int isLastAligned, int *scores, int *gapScores){
	unsigned int i, j;
	int score, diagonalScore, insertionScore, *codes, code;
	codes = (int *)AllocateArray((size_t)secondSize+1,sizeof(int));
	for( j = 0 ; j < secondSize ; j++ ) codes[(j+1)] = GetLetterCode(second[(step>0) ? (long)j : -(long)j]);
	scores[0] = 0;
	gapScores[0] = MIN_SCORE;
	for( j = 1 ; j <= secondSize ; j++ ){
		scores[j] = ( GAP_OPEN_SCORE + (int)j*GAP_EXTEND_SCORE );
		gapScores[j] = MIN_SCORE;
	}
	for( i = 1 ; i <= numRows ; i++ ){
		code = GetLetterCode(first[(step>0) ? (long)(i-1) : -(long)(i-1)]);
		diagonalScore = scores[0];
		scores[0] = ( GAP_OPEN_SCORE + (int)i*GAP_EXTEND_SCORE );
		gapScores[0] = scores[0];
		insertionScore = MIN_SCORE;
		for( j = 1 ; j <= secondSize ; j++ ){
			gapScores[j] = ( ( (gapScores[j] > (scores[j]+GAP_OPEN_SCORE)) ? gapScores[j] : (scores[j]+GAP_OPEN_SCORE) ) + GAP_EXTEND_SCORE );
			insertionScore = ( ( (insertionScore > (scores[(j-1)]+GAP_OPEN_SCORE)) ? insertionScore : (scores[(j-1)]+GAP_OPEN_SCORE) ) + GAP_EXTEND_SCORE );
			score = ( diagonalScore + GetScore(code,codes[j]) );
			diagonalScore = scores[j];
			if( gapScores[j] > score ) score = gapScores[j];
			if( insertionScore > score && !( isLastAligned && i == numRows ) ) score = insertionScore;
			scores[j] = score;
		}
	}
	free(codes);
}

// Returns the position of the second sequence that corresponds to a position of the first one, when both are aligned from end to end
// NOTE: if that letter does not exist in the second sequence, it is the position of the next one that exists
// NOTE: it only needs linear space, because it joins the alignments of the letters before the position with the ones of the letters after it
unsigned int AlignPosition(char *first, unsigned int firstSize, char *second, unsigned int secondSize, unsigned int firstPos){
	int *leftScores, *leftGapScores, *rightScores, *rightGapScores;
	int score, gapScore, bestScore;
	unsigned int j, bestPos;
	if( firstPos >= firstSize || secondSize == 0 ) return secondSize;
	leftScores = (int *)AllocateArray((size_t)secondSize+1,sizeof(int));
	leftGapScores = (int *)AllocateArray((size_t)secondSize+1,sizeof(int));
	rightScores = (int *)AllocateArray((size_t)secondSize+1,sizeof(int));
	rightGapScores = (int *)AllocateArray((size_t)secondSize+1,sizeof(int));
	AlignPrefixes(first,firstPos,second,secondSize,1,0,leftScores,leftGapScores);
	AlignPrefixes((first+firstSize-1),(firstSize-firstPos),(second+secondSize-1),secondSize,(-1),1,rightScores,rightGapScores);
	bestScore = INT_MIN;
	bestPos = 0;
	for( j = 0 ; j <= secondSize ; j++ ){ // number of letters of the second sequence before the position
		score = ( leftScores[j] + rightScores[(secondSize-j)] );
		gapScore = ( leftGapScores[j] + rightGapScores[(secondSize-j)] - GAP_OPEN_SCORE ); // the same gap at both sides
		if( gapScore > score ) score = gapScore;
		if( score >= bestScore ){ // if there are several, choose the last one, because it is closer to what comes next
			bestScore = score;
			bestPos = j;
		}
	}
	free(leftScores);
	free(leftGapScores);
	free(rightScores);
	free(rightGapScores);
	return bestPos;
}

// Returns the smallest number of differences between the next letters of two circular sequences, starting at these positions
// NOTE: the direction is 1 for the letters from that position onwards, or -1 for the letters before that position
// NOTE: all the letters of the first sequence are used, but the number of letters of the second one can be other
int CountDifferences(char *first, unsigned int firstSize, unsigned int firstPos, char *second, unsigned int secondSize, unsigned int secondPos, int numLetters, int direction){
	int *distances, diagonal, distance, best, i, j, numColumns;
	unsigned int pos;
	char *letters, letter;
	numColumns = ( numLetters + numLetters/2 );
	if( (unsigned int)numColumns > secondSize ) numColumns = (int)secondSize;
	distances = (int *)AllocateArray((size_t)numColumns+1,sizeof(int));
	letters = (char *)AllocateArray((size_t)numColumns+1,sizeof(char));
	pos = secondPos;
	for( j = 1 ; j <= numColumns ; j++ ){
		if( direction < 0 ) pos = ( (pos==0) ? (secondSize-1) : (pos-1) );
		letters[j] = second[pos];
		if( direction > 0 && (++pos) == secondSize ) pos = 0;
		distances[j] = j;
	}
	pos = firstPos;
	for( i = 1 ; i <= numLetters ; i++ ){
		if( direction < 0 ) pos = ( (pos==0) ? (firstSize-1) : (pos-1) );
		letter = first[pos];
		if( direction > 0 && (++pos) == firstSize ) pos = 0;
		diagonal = distances[0];
		distances[0] = i;
		for( j = 1 ; j <= numColumns ; j++ ){
			distance = ( diagonal + ( (letter == letters[j] && letter != 'N') ? 0 : 1 ) );
			diagonal = distances[j];
			if( (distances[j]+1) < distance ) distance = (distances[j]+1);
			if( (distances[(j-1)]+1) < distance ) distance = (distances[(j-1)]+1);
			distances[j] = distance;
		}
	}
	best = distances[0];
	for( j = 1 ; j <= numColumns ; j++ ) if( distances[j] < best ) best = distances[j];
	free(distances);
	free(letters);
	return best;
}

// Returns which of the letters A, G, C and T (one bit for each) are represented by this letter of the gene, including all the ambiguity codes
static int GetLetterMask(char c){
	static const char letters[] = "AGCTURYSWKMBDHVN";
	static const char masks[] = {1,2,4,8,8,3,12,6,9,10,5,14,11,13,7,15};
	const char *letter;
	if( c >= 'a' && c <= 'z' ) c = (char)( c - 'a' + 'A' );
	letter = ( c == '\0' ) ? NULL : strchr(letters,c);
	return ( letter == NULL ) ? 0 : (int)masks[(letter-letters)];
}

// Calculates the smallest number of differences between the gene and the letters of the circular sequence that start at each position
// NOTE: both are read backwards, so that the first letter of the gene is the last one to be compared
// NOTE: if "isMirrored" is set, the order of the letters of the gene is reversed
static void GetGeneDistances(char *text, unsigned int textSize, char *gene, int geneSize, int isMirrored, int *distances){
	Word *equal, *positive, *negative, *currentEqual, eq, xv, xh, ph, mh, pv, mv, carryUp, carryDown, lastUp, lastDown;
	unsigned long long int k, numSteps;
	unsigned int pos;
	int i, b, c, mask, numWords, lastShift, distance;
	numWords = ( (geneSize+WORD_BITS-1)/WORD_BITS );
	equal = (Word *)AllocateArray((size_t)5*(size_t)numWords,sizeof(Word)); // positions of the gene where each letter exists (the 'N's of the text do not match anything)
	positive = (Word *)AllocateArray(numWords,sizeof(Word));
	negative = (Word *)AllocateArray(numWords,sizeof(Word));
	for( i = 0 ; i < geneSize ; i++ ){
		mask = GetLetterMask(gene[ (isMirrored) ? i : (geneSize-1-i) ]);
		for( c = 0 ; c < 4 ; c++ ) if( mask & (1<<c) ) equal[(c*numWords + i/WORD_BITS)] |= ( 1ULL << (i%WORD_BITS) );
	}
	for( b = 0 ; b < numWords ; b++ ) positive[b] = ~0ULL;
	lastShift = ( (geneSize-1)%WORD_BITS );
	distance = geneSize;
	numSteps = ( (unsigned long long int)textSize + ( ((unsigned int)(2*geneSize) < textSize) ? (unsigned int)(2*geneSize) : textSize ) ); // the gene can go from the end to the beginning
	pos = (unsigned int)( numSteps % textSize );
	for( k = 0 ; k < numSteps ; k++ ){
		pos = ( (pos==0) ? (textSize-1) : (pos-1) );
		currentEqual = ( equal + GetLetterCode(text[pos])*numWords );
		carryUp = 0; // the gene can start at any place
		carryDown = 0;
		lastUp = 0;
		lastDown = 0;
		for( b = 0 ; b < numWords ; b++ ){
			pv = positive[b];
			mv = negative[b];
			eq = currentEqual[b];
			xv = ( eq | mv );
			eq |= carryDown;
			xh = ( (((eq & pv) + pv) ^ pv) | eq );
			ph = ( mv | ~(xh | pv) );
			mh = ( pv & xh );
			lastUp = ph;
			lastDown = mh;
			ph = ( (ph << 1) | carryUp );
			mh = ( (mh << 1) | carryDown );
			carryUp = ( lastUp >> (WORD_BITS-1) );
			carryDown = ( lastDown >> (WORD_BITS-1) );
			positive[b] = ( mh | ~(xv | ph) );
			negative[b] = ( ph & xv );
		}
		distance += ( (int)((lastUp >> lastShift) & 1ULL) - (int)((lastDown >> lastShift) & 1ULL) );
		distances[pos] = distance; // the last turn overwrites the values of the first letters, which did not have the entire gene yet
	}
	free(equal);
	free(positive);
	free(negative);
}

// Finds the place of a circular sequence that is more similar to the gene, in any of the two strands
// NOTE: returns 0 if there is not any place that is really similar to it, with up to this number of differences
// NOTE: the same letters in the opposite order are also searched, because the number of differences of those ones is what can exist only by chance
int FindGene(char *text, unsigned int textSize, char *gene, int geneSize, int maxDifferences, GeneLocation *location){
	char *reversedText;
	int *distances, strand, best, second, limit, randomDistance;
	unsigned int pos, distance;
	memset(location,0,sizeof(GeneLocation));
	location->otherDifferences = (-1);
	if( geneSize <= 0 || textSize == 0 ) return 0;
	reversedText = (char *)AllocateArray((size_t)textSize+1,sizeof(char));
	memcpy(reversedText,text,textSize);
	ReverseComplementSequence(reversedText,textSize);
	distances = (int *)AllocateArray(2*(size_t)textSize,sizeof(int));
	for( strand = 0 ; strand < 2 ; strand++ )
		GetGeneDistances((strand==0)?text:reversedText,textSize,gene,geneSize,0,(distances+(size_t)strand*(size_t)textSize));
	best = INT_MAX;
	for( strand = 0 ; strand < 2 ; strand++ )
		for( pos = 0 ; pos < textSize ; pos++ )
			if( distances[((size_t)strand*(size_t)textSize+pos)] < best ){
				best = distances[((size_t)strand*(size_t)textSize+pos)];
				location->pos = pos;
				location->isReversed = strand;
			}
	location->numDifferences = best;
	if( best > maxDifferences ){
		free(reversedText);
		free(distances);
		return 0;
	}
	pos = location->pos;
	while( pos == 0 && distances[((size_t)(location->isReversed)*(size_t)textSize + (textSize-1))] == best && textSize > 1 ){ // the first one can be before the end of the sequence
		pos = (textSize-1);
		while( pos > (textSize/2) && distances[((size_t)(location->isReversed)*(size_t)textSize + (pos-1))] == best ) pos--;
		location->pos = pos;
	}
	second = INT_MAX;
	for( strand = 0 ; strand < 2 ; strand++ )
		for( pos = 0 ; pos < textSize ; pos++ ){
			distance = ( (pos >= location->pos) ? (pos - location->pos) : (location->pos - pos) );
			if( distance > (textSize-distance) ) distance = (textSize-distance);
			if( strand == location->isReversed && distance <= (unsigned int)(geneSize/2) ) continue; // it is the same one
			if( distances[((size_t)strand*(size_t)textSize+pos)] < second ){
				second = distances[((size_t)strand*(size_t)textSize+pos)];
				location->otherPos = pos;
				location->isOtherReversed = strand;
			}
		}
	randomDistance = INT_MAX;
	for( strand = 0 ; strand < 2 ; strand++ ){
		GetGeneDistances((strand==0)?text:reversedText,textSize,gene,geneSize,1,distances);
		for( pos = 0 ; pos < textSize ; pos++ ) if( distances[pos] < randomDistance ) randomDistance = distances[pos];
	}
	free(reversedText);
	free(distances);
	limit = ( best + 1 + geneSize/20 );
	if( second <= limit && second < randomDistance ) location->otherDifferences = second;
	location->numCopies = ( second == best ) ? 2 : 1;
	location->isSignificant = ( limit < randomDistance );
	return ( best == 0 || location->isSignificant );
}

// Searches for a gene only in the region of a circular sequence around the place where another version of the same gene was already found
// NOTE: returns 0, and does not change the location, if this version does not exist there with up to this number of differences
static int FindGeneNearby(char *text, unsigned int textSize, Gene *gene, int maxDifferences, GeneLocation *location){
	GeneLocation newLocation;
	unsigned int start, regionSize, i;
	char *region;
	int isFound;
	regionSize = ( gene->size + 2*MAX_NEARBY_DISTANCE );
	if( regionSize > textSize ) regionSize = textSize;
	start = ( ( location->pos + (textSize - (MAX_NEARBY_DISTANCE%textSize)) ) % textSize );
	region = (char *)AllocateArray((size_t)regionSize+1,sizeof(char));
	for( i = 0 ; i < regionSize ; i++ ) region[i] = text[((start+i)%textSize)];
	isFound = FindGene(region,regionSize,gene->letters,(int)(gene->size),maxDifferences,&newLocation);
	free(region);
	if( !isFound || newLocation.isReversed ) return 0;
	location->pos = ( (start+newLocation.pos) % textSize );
	location->numDifferences = newLocation.numDifferences;
	location->isSignificant = 1;
	return 1;
}

// Finds the place of a circular sequence that is more similar to one of the versions of a gene, in any of the two strands
// NOTE: returns the number of the most similar version, or -1 if none of them was found
int FindMostSimilarGene(char *text, unsigned int textSize, Gene *genes, int numGenes, GeneLocation *location){
	GeneLocation newLocation;
	double differences, otherDifferences; // fractions of the letters of the gene
	char *reversedText;
	int i, best, maxDifferences;
	reversedText = NULL;
	best = (-1);
	differences = ( MAX_DIFFERENCES_PERCENTAGE / 100.0 );
	otherDifferences = (-1.0);
	for( i = 0 ; i < numGenes ; i++ ){
		if( genes[i].size > textSize ) continue;
		maxDifferences = (int)(differences*genes[i].size); // the next versions are only useful if they are more similar than the best one
		if( best == (-1) || differences > (MAX_SURE_DIFFERENCES_PERCENTAGE/100.0) ){
			if( !FindGene(text,textSize,genes[i].letters,(int)(genes[i].size),maxDifferences,&newLocation) ) continue;
		} else { // we already know where the gene is
			newLocation = (*location);
			if( newLocation.isReversed && reversedText == NULL ){
				reversedText = (char *)AllocateArray((size_t)textSize+1,sizeof(char));
				memcpy(reversedText,text,textSize);
				ReverseComplementSequence(reversedText,textSize);
			}
			if( !FindGeneNearby((newLocation.isReversed)?reversedText:text,textSize,&(genes[i]),maxDifferences,&newLocation) ) continue;
		}
		if( best != (-1) && newLocation.numDifferences >= differences*genes[i].size ) continue;
		if( best == (-1) || differences > (MAX_SURE_DIFFERENCES_PERCENTAGE/100.0) )
			otherDifferences = ( newLocation.otherDifferences == (-1) ) ? (-1.0) : ( (double)(newLocation.otherDifferences)/genes[i].size );
		else if( otherDifferences >= 0.0 ) newLocation.otherDifferences = (int)( otherDifferences*genes[i].size + 0.5 ); // keep the same percentage
		best = i;
		(*location) = newLocation;
		differences = ( (double)(newLocation.numDifferences)/genes[i].size );
	}
	free(reversedText);
	return best;
}
