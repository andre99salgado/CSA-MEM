/* ================================================================= *
 *  circular.c : Rotations of circular sequences                     *
 *                                                                   *
 *  CSA-MEM: Enhancing Circular DNA Multiple Alignment through Text  *
 *           Indexing Algorithms                                     *
 *                                                                   *
 *  This file is subject to the terms and conditions defined in the  *
 *  file 'LICENSE', which is part of this source code package.       *
 * ================================================================= */

#include <stdlib.h>
#include "circular.h"

// Order of the letters: it has to be the same as in the index ($NACGT), which is not the order of the ASCII codes
static __inline int LetterRank(char c){
	switch(c){
		case 'A': return 2;
		case 'C': return 3;
		case 'G': return 4;
		case 'T': return 5;
		default: return 1; // 'N'
	}
}

// Returns the position where the lexicographically smallest rotation of a circular sequence starts
// NOTE: it does not depend on where the sequence was originally cut, so all the rotations of the same sequence become the same string
// NOTE: if the sequence is a repetition of a smaller one, "period" is set to the size of that smallest repeated unit, or otherwise to "size"
// NOTE: takes linear time and constant space
unsigned int GetSmallestRotation(char *text, unsigned int size, unsigned int *period){
	unsigned long long int i, j, k, n; // two candidate positions, and size of their common prefix
	int a, b;
	n = size;
	i = 0;
	j = 1;
	k = 0;
	while( i < n && j < n && k < n ){
		a = LetterRank( text[ (i+k)<n ? (i+k) : (i+k-n) ] );
		b = LetterRank( text[ (j+k)<n ? (j+k) : (j+k-n) ] );
		if( a == b ){
			k++;
			continue;
		}
		if( a > b ) i += (k+1); // all the rotations starting from i to (i+k) are larger than the ones starting from j to (j+k)
		else j += (k+1);
		if( i == j ) j++;
		k = 0;
	}
	if( period != NULL ){
		if( k == n ) (*period) = (unsigned int)( (i<j) ? (j-i) : (i-j) ); // two consecutive equal rotations
		else (*period) = size;
	}
	return (unsigned int)( (i<j) ? i : j );
}

static void ReverseText(char *text, unsigned int start, unsigned int end){
	char c;
	while( (start+1) < end ){
		end--;
		c = text[start];
		text[start] = text[end];
		text[end] = c;
		start++;
	}
}

// Rotates the sequence (in place) so that it starts at the char that is currently at position "newStart"
void RotateText(char *text, unsigned int size, unsigned int newStart){
	if( newStart == 0 || newStart >= size ) return;
	ReverseText(text,0,newStart);
	ReverseText(text,newStart,size);
	ReverseText(text,0,size);
}
