/* ================================================================= *
 *  memsearch.c : Retrieval of maximal exact matches                 *
 *                                                                   *
 *  slaMEM: MUMmer-like tool to retrieve Maximum Exact Matches using *
 *          an FM-Index and a Sampled Longest Common Prefix Array    *
 *                                                                   *
 *  Copyright (c) 2013, Francisco Fernandes <fjdf@kdbio.inesc-id.pt> *
 *  Knowledge Discovery in Bioinformatics group (KDBIO/INESC-ID)     *
 *  All rights reserved                                              *
 *                                                                   *
 *  This file is subject to the terms and conditions defined in the  *
 *  file 'LICENSE', which is part of this source code package.       *
 * ================================================================= */

#include <stdio.h>
#include <stdlib.h>
#include "memsearch.h"
#include "bwtindex.h"
#include "lcparray.h"
#include "circular.h"

#define WARMUP_SIZE 1024

// Details about the indexed reference
static int refIsCircular = 0;
static unsigned int refSize = 0; // size of the original reference
static unsigned int refRotation = 0; // position of the original reference that corresponds to the first position of the indexed text
static unsigned int refPeriod = 0; // size of the indexed text, which is smaller than the reference if it is a repetition of a smaller sequence

// BWT interval of all the occurrences of the current match in the reference, and size of the match
typedef struct _MatchInterval {
	unsigned int top;
	unsigned int bottom;
	int size;
} MatchInterval;

static __inline void ResetInterval(MatchInterval *match){
	match->top = 0;
	match->bottom = (FMI_GetBWTSize()-1); // last valid row
	match->size = 0;
}

// Shortens the match on its right until it has more occurrences
static __inline void GoToParentInterval(MatchInterval *match){
	if( match->top == 0 && match->bottom == (FMI_GetBWTSize()-1) ) match->size = (-1); // the whole index has no parent
	else match->size = GetEnclosingLCPInterval(&(match->top),&(match->bottom));
}

// Adds one more letter to the left of the match, shortening it on its right as much as needed
// NOTE: returns the number of occurrences of the new match in the reference
static __inline unsigned int AddLetterToMatch(char c, MatchInterval *match){
	unsigned int top, bottom, count;
	while(1){
		top = match->top;
		bottom = match->bottom;
		count = FMI_FollowLetter(c,&top,&bottom);
		if( count != 0 ) break;
		GoToParentInterval(match);
		if( match->size == (-1) ){ // this letter does not exist in the reference
			match->size = 0;
			return 0;
		}
	}
	match->top = top;
	match->bottom = bottom;
	match->size++;
	return count;
}

// Builds all the data structures needed to search for matches in this reference
// NOTE: if circular, the reference and all the queries are considered to be circular, and the matches can go from their end to their beginning
// NOTE: if circular, the text is rotated in place, but the positions of the matches always refer to the original text
void BuildReferenceIndex(char *text, unsigned int textSize, int circular, int verbose){
	unsigned char *lcpArray;
	char savedChar;
	refIsCircular = circular;
	refSize = textSize;
	refRotation = 0;
	refPeriod = textSize;
	if( circular ){
		refRotation = GetSmallestRotation(text,textSize,&refPeriod);
		RotateText(text,textSize,refRotation);
	}
	savedChar = text[refPeriod]; // the index needs the terminator char at the end of the text
	text[refPeriod] = '\0';
	lcpArray = NULL;
	FMI_BuildIndex(&text,&refPeriod,1,&lcpArray,(char)verbose,(char)circular);
	BuildSampledLCPArray(text,refPeriod,lcpArray,0,verbose,circular);
	if( lcpArray != NULL ) free(lcpArray);
	text[refPeriod] = savedChar;
}

void FreeReferenceIndex(){
	FMI_FreeIndex();
	FreeSampledSuffixArray();
}

// Returns the number of occurrences of this string in the reference
unsigned int CountOccurrences(char *text, unsigned int size){
	unsigned int j, top, bottom;
	top = 0;
	bottom = (FMI_GetBWTSize()-1);
	for( j = size ; j != 0 ; j-- ){
		if( FMI_FollowLetter(text[(j-1)],&top,&bottom) == 0 ) return 0;
	}
	return ( (bottom-top+1) * (refSize/refPeriod) );
}

// Sends one match to the handler function, using the positions of the original reference
static __inline long long int ReportMatch(unsigned int row, unsigned int queryPos, int size, MatchHandler handler, void *data){
	unsigned int indexPos, repeatPos;
	unsigned long long int refPos;
	long long int count;
	count = 0;
	indexPos = FMI_PositionInText(row);
	for( repeatPos = 0 ; repeatPos < refSize ; repeatPos += refPeriod ){ // only more than one if the reference is a repetition of a smaller sequence
		refPos = ( (unsigned long long int)indexPos + repeatPos + refRotation );
		if( refPos >= refSize ) refPos -= refSize;
		handler((unsigned int)refPos,queryPos,size,data);
		count++;
	}
	return count;
}

// Finds all the maximal matches between the query and the indexed reference, and sends them to the handler function
// NOTE: circular matches larger than the query or the reference go around one of them more than once, so they are truncated to that size
long long int FindMatches(char *query, unsigned int querySize, MatchOptions *options, MatchHandler handler, void *data){
	MatchInterval match, interval;
	unsigned int j, row, count, warmUpSize, prevTop, prevBottom;
	int progressCounter, progressStep, size, maxSize;
	long long int numMatches;
	char c;
	numMatches = 0;
	if( querySize == 0 ) return 0;
	if( options->type == MATCH_TYPE_MAM && refPeriod != refSize ) return 0; // if the reference is a repetition, everything in it occurs more than once
	progressStep = (int)(querySize/10);
	progressCounter = 0;
	maxSize = (int)( (querySize<refSize) ? querySize : refSize );
	if( maxSize < options->minSize ) return 0;
	warmUpSize = 0;
	ResetInterval(&match);
	if( refIsCircular ){ // the matches at the end of the query continue at its beginning, so start by matching (some of) the beginning
		warmUpSize = WARMUP_SIZE;
		while(1){
			if( warmUpSize > querySize ) warmUpSize = querySize;
			ResetInterval(&match);
			for( j = warmUpSize ; j != 0 ; ){
				j--;
				if( query[j]=='N' && !(options->matchNs) ) ResetInterval(&match);
				else AddLetterToMatch(query[j],&match);
			}
			if( (unsigned int)(match.size) != warmUpSize || warmUpSize == querySize ) break;
			warmUpSize *= 4; // if everything was matched, the real match could be even larger
		}
	}
	for( j = querySize ; j != 0 ; ){
		j--;
		if( options->verbose ){
			if( progressCounter == progressStep ){ // print progress dots
				putchar('.');
				fflush(stdout);
				progressCounter = 0;
			} else progressCounter++;
		}
		if( query[j]=='N' && !(options->matchNs) ){
			ResetInterval(&match);
			continue;
		}
		count = AddLetterToMatch(query[j],&match);
		if( match.size < options->minSize ) continue;
		if( options->type == MATCH_TYPE_MAM ){
			if( count != 1 ) continue;
			if( refIsCircular && match.size > maxSize ){ // the truncated match has to be unique too
				interval = match;
				GoToParentInterval(&interval);
				if( interval.size >= maxSize ) continue;
			}
		}
		if( j != 0 ) c = query[(j-1)]; // next char to be processed (to the left)
		else c = (refIsCircular) ? query[(querySize-1)] : '\0';
		if( c=='N' && !(options->matchNs) ) c = '\0';
		interval = match;
		prevTop = (interval.bottom+1); // to process the first interval entirely
		prevBottom = interval.bottom;
		while( interval.size >= options->minSize ){ // process all parent intervals down to this size limit
			size = interval.size;
			if( refIsCircular && size > maxSize ) size = maxSize;
			for( row = interval.top ; row != prevTop ; row++ ){ // from the current top down to the previous top
				if( FMI_GetCharAtBWTPos(row) == c ) continue; // the match can be extended to the left
				numMatches += ReportMatch(row,j,size,handler,data);
			}
			for( row = interval.bottom ; row != prevBottom ; row-- ){ // from the current bottom up to the previous bottom
				if( FMI_GetCharAtBWTPos(row) == c ) continue;
				numMatches += ReportMatch(row,j,size,handler,data);
			}
			if( options->type == MATCH_TYPE_MAM ) break; // the matches in the parent intervals are not unique
			prevTop = interval.top;
			prevBottom = interval.bottom;
			GoToParentInterval(&interval);
		}
	}
	// if both circular sequences are the same (or repetitions of the same one), the match along all their size has no beginning nor end, so it
	// is never maximal and was not reported above. It exists if the query was matched twice in a row and it fits an exact number of times
	if( refIsCircular && warmUpSize == querySize && (querySize%refPeriod) == 0
			&& (unsigned long long int)(match.size) == 2ULL*querySize ){
		numMatches += ReportMatch(match.top,0,maxSize,handler,data);
	}
	return numMatches;
}
