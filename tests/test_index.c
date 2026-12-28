/*
 * Tests the index with the example of the thesis, and compares the matches that it finds in small random sequences with the ones that
 * are found by testing all the pairs of positions.
 * Usage: test_index <number_of_tests> <first_test_number>
 * NOTE: each test only depends on its number, so a test that fails can be repeated alone with: test_index 1 <test_number>
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <signal.h>
#include "memsearch.h"
#include "bwtindex.h"
#include "lcparray.h"
#include "circular.h"

#define MAXSIZE 900

typedef struct { unsigned int r, q; int s; } Match;
typedef struct { Match *m; int n, max; } MatchList;

static unsigned long long int rngState;
static int currentTest = 0;
static unsigned int Random(unsigned int n){ // xorshift64*
	rngState ^= rngState >> 12; rngState ^= rngState << 25; rngState ^= rngState >> 27;
	return (unsigned int)((rngState * 2685821657736338717ULL) >> 33) % n;
}
static void SetRandomSeed(unsigned int seed){ // splitmix64
	unsigned long long int z = (seed + 1ULL) * 0x9E3779B97F4A7C15ULL;
	z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
	z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
	rngState = (z ^ (z >> 31)) | 1ULL;
}
static void Crash(int sig){
	printf("FAILED test %d: crashed (signal %d)\n",currentTest,sig);
	fflush(stdout);
	_Exit(1);
}
static void Add(unsigned int r, unsigned int q, int s, void *data){
	MatchList *l = (MatchList *)data;
	if(l->n == l->max){ l->max = 2*(l->max)+64; l->m = (Match *)realloc(l->m,(size_t)(l->max)*sizeof(Match)); }
	l->m[l->n].r = r; l->m[l->n].q = q; l->m[l->n].s = s; l->n++;
}
static int Compare(const void *a, const void *b){
	const Match *x = (const Match *)a, *y = (const Match *)b;
	if(x->r != y->r) return (x->r < y->r) ? -1 : 1;
	if(x->q != y->q) return (x->q < y->q) ? -1 : 1;
	return (x->s > y->s) - (x->s < y->s);
}
static int Same(char a, char b, int ns){ return a==b && (ns || a!='N'); }

static void AllPairs(char *R, int n, char *Q, int m, MatchOptions *o, int circular, MatchList *l){
	int i, j, k, max = (n<m)?n:m;
	for(i=0;i<n;i++) for(j=0;j<m;j++){
		k = 0;
		if(circular){
			if(Same(R[(i+n-1)%n],Q[(j+m-1)%m],o->matchNs)){ // not maximal, unless it is an endless match (reported only once)
				if(j != 0) continue;
				while(k < n+m && Same(R[(i+k)%n],Q[(j+k)%m],o->matchNs)) k++;
				if(k != n+m) continue; // (two sequences with periods n and m that match along n+m positions, match forever)
			} else while(Same(R[(i+k)%n],Q[(j+k)%m],o->matchNs)) k++;
		} else {
			if(i>0 && j>0 && Same(R[i-1],Q[j-1],o->matchNs)) continue;
			while(i+k<n && j+k<m && Same(R[i+k],Q[j+k],o->matchNs)) k++;
		}
		if(circular && k > max) k = max; // the match goes around the smallest sequence more than once
		if(k < o->minSize) continue;
		if(o->type == MATCH_TYPE_MAM){ // unique in the reference
			int x, t, count = 0;
			for(x=0;x<n && count<2;x++){
				for(t=0;t<k;t++) if((!circular && x+t>=n) || !Same(R[(x+t)%n],Q[(j+t)%m],o->matchNs)) break;
				if(t==k) count++;
			}
			if(count != 1) continue;
		}
		Add(i,j,k,l);
	}
}

static int RandomSequence(char *s, int maxSize, int kind){
	static const char letters[] = "ACGTN";
	int i, n, unit, alphabet;
	n = 1 + (int)Random((unsigned int)maxSize);
	alphabet = (kind==0) ? 4 : 1 + (int)Random(4);
	for(i=0;i<n;i++) s[i] = letters[Random((unsigned int)alphabet)];
	if(kind==2){ // repetition of a smaller unit, sometimes with a few changes
		unit = 1 + (int)Random((unsigned int)n);
		if(Random(2)) n = unit * (n/unit);
		for(i=unit;i<n;i++) s[i] = s[i-unit];
		if(Random(2)) s[Random((unsigned int)n)] = letters[Random(4)];
	}
	if(kind==3) for(i=0;i<1+n/20;i++) s[Random((unsigned int)n)] = 'N';
	s[n] = '\0';
	return n;
}

// The BWT of a circular sequence does not have any terminator char, is the same for all its rotations, and also has the words that go
// from its end to its beginning
static int TestThesisExample(){
	static const char *rotations[] = {"GTGCCTTT","TGCCTTTG"};
	char text[9], bwt[9];
	unsigned int i, j, numCircular, numLinear;
	for(i=0;i<2;i++){
		strcpy(text,rotations[i]);
		BuildReferenceIndex(text,8,1,0);
		for(j=0;j<8 && j<FMI_GetBWTSize();j++) bwt[j] = FMI_GetCharAtBWTPos(j);
		bwt[j] = '\0';
		j = FMI_GetBWTSize();
		numCircular = CountOccurrences("TGT",3);
		FreeReferenceIndex();
		strcpy(text,rotations[i]);
		BuildReferenceIndex(text,8,0,0);
		numLinear = CountOccurrences("TGT",3);
		FreeReferenceIndex();
		if(j!=8 || strcmp(bwt,"GCTTGTTC")!=0 || numCircular!=1 || numLinear!=0){
			printf("FAILED: BWT of the circular sequence %s (%s with size %u ; TGT found %u times, and %u in linear mode)\n",rotations[i],bwt,j,numCircular,numLinear);
			return 0;
		}
	}
	printf("OK: BWT of a circular sequence\n");
	return 1;
}

int main(int argc, char *argv[]){
	static char R[4*MAXSIZE], Q[4*MAXSIZE], T[4*MAXSIZE];
	int test, numTests, firstTest, n, m, i, k, circular, kind, failed = 0;
	unsigned int start, period;
	long long int total = 0;
	MatchList a = {NULL,0,0}, b = {NULL,0,0};
	MatchOptions o;
	numTests = (argc>1) ? atoi(argv[1]) : 1000;
	firstTest = (argc>2) ? atoi(argv[2]) : 0;
	signal(SIGSEGV,Crash);
	signal(SIGABRT,Crash);
	signal(SIGBUS,Crash);
	signal(SIGFPE,Crash);
	signal(SIGTERM,Crash); // to know which test was running if it is stopped for taking too long
	if(!TestThesisExample()) return 1;
	for(test=firstTest;test<firstTest+numTests && !failed;test++){
		currentTest = test;
		SetRandomSeed((unsigned int)test);
		k = (Random(40)==0) ? MAXSIZE : 70; // mostly small sequences, where all the special cases are
		kind = (int)Random(4);
		n = RandomSequence(R,k,kind);
		if(Random(3)==0) m = RandomSequence(Q,k,(int)Random(4));
		else { // rotated copy of the reference (or of a few copies of it) with some changes
			int copies = (Random(6)==0) ? 2 : 1;
			m = 0;
			k = (int)Random((unsigned int)n);
			for(i=0;i<n*copies;i++) Q[m++] = R[(i+k)%n];
			for(i=(int)Random(4);i>0;i--) Q[Random((unsigned int)m)] = "ACGTN"[Random((kind==3)?5:4)];
			if(Random(4)==0 && m>3) m -= (int)Random((unsigned int)(m/2));
			Q[m] = '\0';
		}
		circular = (Random(3)!=0);
		o.type = (Random(5)==0) ? MATCH_TYPE_MAM : MATCH_TYPE_MEM;
		o.minSize = 1 + (int)Random(8);
		o.matchNs = (int)Random(2);
		o.verbose = 0;
		if(circular){ // the smallest rotation has to be the smallest, and the period the size of the repeated unit
			start = GetSmallestRotation(R,(unsigned int)n,&period);
			for(i=0;i<n;i++){
				const char *order = "NACGT";
				for(k=0;k<n && R[(start+k)%n]==R[(i+k)%n];k++);
				if(k<n && strchr(order,R[(start+k)%n]) > strchr(order,R[(i+k)%n])) break;
				if(k==n && (i+n-(int)start)%(int)period!=0) break;
				if(k<n && (i+n-(int)start)%(int)period==0) break;
			}
			if(i!=n || n%(int)period!=0){ printf("FAILED: smallest rotation of %s is not %u (period %u)\n",R,start,period); failed=1; break; }
		}
		a.n = b.n = 0;
		AllPairs(R,n,Q,m,&o,circular,&a);
		memcpy(T,R,(size_t)n+1);
		BuildReferenceIndex(T,(unsigned int)n,circular,0);
		i = (int)FindMatches(Q,(unsigned int)m,&o,Add,&b);
		FreeReferenceIndex();
		if(a.n) qsort(a.m,(size_t)a.n,sizeof(Match),Compare);
		if(b.n) qsort(b.m,(size_t)b.n,sizeof(Match),Compare);
		total += a.n;
		for(k=0;k<a.n && k<b.n && Compare(&a.m[k],&b.m[k])==0;k++);
		if(k!=a.n || k!=b.n || i!=b.n){
			printf("FAILED test %d: %s %s min=%d matchNs=%d\n R=%s\n Q=%s\n expected %d matches, found %d\n",test,circular?"circular":"linear",o.type?"MAM":"MEM",o.minSize,o.matchNs,R,Q,a.n,b.n);
			if(k<a.n) printf(" expected (%u,%u,%d)\n",a.m[k].r,a.m[k].q,a.m[k].s);
			if(k<b.n) printf(" found    (%u,%u,%d)\n",b.m[k].r,b.m[k].q,b.m[k].s);
			failed = 1;
		}
	}
	free(a.m); free(b.m);
	if(!failed) printf("OK: %d random tests (%lld matches)\n",numTests,total);
	return failed;
}
