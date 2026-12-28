/* ================================================================= *
 *  sequence.c : FASTA files processing                              *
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
#include <string.h>
#include <limits.h>
#include "sequence.h"

int numSequences = 0;
Sequence **allSequences = NULL;
static FILE **seqFiles;
static unsigned char numFiles = 0;
static char *charsTable = NULL;
static int numMergedSeqs = 0;
static unsigned int *mergedSeqsStartPos = NULL;

Sequence *AddNewSequence(){
	Sequence *newSeq;
	numSequences++;
	if(numSequences==1) allSequences=(Sequence **)malloc(numSequences*sizeof(Sequence *));
	else allSequences=(Sequence **)realloc(allSequences,numSequences*sizeof(Sequence *));
	newSeq=(Sequence *)calloc(1,sizeof(Sequence));
	allSequences[(numSequences-1)]=newSeq;
	return newSeq;
}

void DeleteAllSequences(){
	Sequence *seq;
	int i;
	for(i=0;i<numSequences;i++){
		seq=allSequences[i];
		if((seq->name)!=NULL) free(seq->name);
		if((seq->chars)!=NULL) free(seq->chars);
		//if((seq->sourcefilename)!=NULL) free(seq->sourcefilename);
		//if((seq->sourcefile)!=NULL) fclose(seq->sourcefile);
		free(seq);
	}
	free(allSequences);
	allSequences=NULL;
	numSequences=0;
	if(charsTable!=NULL) free(charsTable);
	charsTable=NULL;
	if(mergedSeqsStartPos!=NULL) free(mergedSeqsStartPos);
	mergedSeqsStartPos=NULL;
	numMergedSeqs=0;
	for(i=0;i<numFiles;i++) fclose(seqFiles[i]);
	if(seqFiles!=NULL) free(seqFiles);
	seqFiles=NULL;
	numFiles=0;
}

void InitCharsTable(int allowNs){
	int i;
	if(charsTable!=NULL) return;
	charsTable=(char *)calloc(256,sizeof(char)); // default code is 0
	if(allowNs){
		for(i=65;i<=90;i++){ // letters from 'A' to 'Z'
			charsTable[i]='N';
			charsTable[i+32]='N';
		}
	}
	charsTable['A']='A';
	charsTable['C']='C';
	charsTable['G']='G';
	charsTable['T']='T';
	charsTable['a']='A';
	charsTable['c']='C';
	charsTable['g']='G';
	charsTable['t']='T';
}

// TODO: allow "mergeseqs" to be used in all files, not only the 1st one (add "mergedSeqs" vars to Sequence struct)
// NOTE: returns the number of valid sequences inside the file
// NOTE: numSequences must be set to 0 before the first invocation of this function
// NOTE: merging multiple sequence in a global one (mergeseqs) is only available for the first file
// NOTE: if mergeseqs is set, the string of all the concatenated sequences is stored in the entry of the 1st sequence
// NOTE: if seqnamestring is not NULL, only the sequences whose name constains that string (case-sensitive) are loaded
int LoadSequencesFromFile(char *inputfilename, int loadchars, int mergeseqs, int acgtonly, unsigned int minlength, char *seqnamestring){
	FILE *file;
	char *seqchars, *seqname;
	int c,k,numseqs,numseqsinfile,desclen,maxdesclen;
	unsigned int seqsize,seqlen,maxseqlen;
	long int filestart,fileend,filesize;
	fpos_t startpos;
	Sequence *seq;
	if(numFiles==UCHAR_MAX){
		printf("> WARNING: Loading more than %d files is not supported\n",(int)UCHAR_MAX);
		return 0;
	}
	if(mergeseqs && numSequences!=0){
		printf("> WARNING: Merged sequences are only supported for the first loaded file\n");
		return 0;
	}
	printf("> Loading sequences from file <%s> ... ",inputfilename);
	if((file=fopen(inputfilename,"r"))==NULL){
		printf("\n> WARNING: Sequence file not found\n");
		return 0;
	}
	filesize=0;
	filestart=ftell(file);
	if(filestart<0 || fseek(file,0L,SEEK_END)!=0){ // the files are read more than once
		printf("\n> WARNING: Only regular files are supported, not streams\n");
		fclose(file);
		return 0;
	}
	fileend=ftell(file);
	filesize=(fileend-filestart);
	rewind(file);
	printf("(%ld bytes)\n",filesize);
	c=fgetc(file);
	while(c=='\n' || c=='\r' || c==' ' || c=='\t') c=fgetc(file); // skip blank lines at the beginning
	if(c!='>'){
		if(c==0x1F && fgetc(file)==0x8B) printf("> WARNING: Compressed files are not supported, please decompress it first\n");
		else printf("> WARNING: Invalid FASTA file\n");
		fclose(file);
		return 0;
	}
	InitCharsTable(!acgtonly);
	numseqs=0; // number of (loaded) sequences inside this file only
	numseqsinfile=0; // the same but including the ones that are not loaded
	seqlen=0;
	maxseqlen=0;
	seqchars=NULL;
	while(1){ // loop for all sequences inside file
		while(c!=EOF && c!='>') c=fgetc(file);
		if(c==EOF) break;
		printf("# %02d [",(numSequences+1));
		numseqsinfile++;
		seqname=NULL;
		desclen=0;
		maxdesclen=0;
		while((c=fgetc(file))!=EOF && c!='\n' && c!='\r'){
			if(desclen<50) putchar(c);
			if(desclen==maxdesclen){
				maxdesclen+=256;
				seqname=(char *)realloc(seqname,(maxdesclen+1)*sizeof(char));
			}
			seqname[desclen++]=(char)c;
		}
		if(seqname==NULL) seqname=(char *)malloc(1*sizeof(char));
		seqname[desclen]='\0';
		for(k=desclen;k<50;k++) putchar(' ');
		printf("] ");
		fflush(stdout);
		if(seqnamestring!=NULL && strstr(seqname,seqnamestring)==NULL){ // check if sequence name contains string
			printf("NAME DOES NOT MATCH\n");
			free(seqname);
			continue;
		}
		fgetpos(file,&startpos); // save file position
		seqsize=0; // size of the current single sequence only
		if(!mergeseqs || numseqs==0){ // if merging sequences, do not reset these variables everytime, only the 1st time
			seqlen=0; // stores the size of the concatenated global sequence
			maxseqlen=0;
			seqchars=NULL;
		}
		if(loadchars){
			while((c=fgetc(file))!='>' && c!=EOF){
				c=charsTable[(unsigned char)c]; // normalize char
				if(c!=0){
					if(seqlen==maxseqlen){
						maxseqlen+=(1<<20); // allocate space in 1MB steps
						seqchars=(char *)realloc(seqchars,maxseqlen*sizeof(char));
						if(mergeseqs && numseqs!=0 && seqsize==0){ // when starting a new seq of the merged multi-seq string, separate seqs with an 'N' char
							seqchars[seqlen++]='N'; // replace existing '\0' with an 'N'
						}
					}
					seqchars[seqlen++]=(char)c;
					seqsize++;
					if(seqlen==UINT_MAX) break;
				}
			}
			if(seqlen!=0){
				maxseqlen=seqlen;
				seqchars=(char *)realloc(seqchars,(seqlen+1)*sizeof(char)); // shorten allocated space to fit real seq size
				seqchars[seqlen]='\0';
			}
		} else {
			seqchars=NULL;
			while((c=fgetc(file))!='>' && c!=EOF){
				c=charsTable[(unsigned char)c];
				if(c!=0){
					seqsize++;
					if(seqsize==UINT_MAX) break;
				}
			}
			seqlen+=seqsize;
		}
		/*
		while((c=fgetc(file))!=EOF && c!='>'){
			if(c>='a' && c<='z') c-=32;
			if(c>='A' && c<='Z') seqsize++;
		}
		*/
		if(seqsize==0){
			printf("EMPTY\n");
			free(seqname);
			continue;
		}
		if ((minlength!=0) && (seqsize<minlength)) {
			printf("(%u bp) TOO SHORT\n",seqsize);
			free(seqname);
			seqlen-=seqsize;
			if(loadchars){
				if(mergeseqs && numseqs!=0){ // discard the separator too
					seqlen--;
					maxseqlen=seqlen; // to allocate space and to add the separator again in the next sequence
					seqchars[seqlen]='\0';
				} else free(seqchars);
			}
			continue;
		}
		if(seqlen==UINT_MAX){
			printf("\n> WARNING: Sequence lengths of more than %u bp are not supported\n",UINT_MAX);
			return 0;
		}
		printf("(%u bp) ",seqsize);
		fflush(stdout);
		numseqs++;
		seq=AddNewSequence(); // new sequence ; sets numSequences++
		seq->size=seqsize;
		seq->order=numseqsinfile;
		seq->name=seqname;
		seq->sourcefilepos=startpos;
		seq->fileid=numFiles;
		//seq->sourcefilename=inputfilename;
		if(loadchars){
			if(!mergeseqs) seq->chars=seqchars;
			else seq->chars=NULL;
			/*
			(seq->chars)=(char *)malloc((seqlen+1)*sizeof(char));
			k=0;
			while((c=fgetc(file))!=EOF && c!='>'){
				if(c>='a' && c<='z') c-=32;
				if(c>='A' && c<='Z'){
					if(c=='A' || c=='C' || c=='G' || c=='T') (seq->chars)[k++]=c;
					else (seq->chars)[k++]='N';
				}
			}
			(seq->chars)[k]='\0';
			*/
		} else {
			seq->chars=NULL;
			/*
			k=0;
			while(inputfilename[k]!='\0') k++;
			seq->sourcefilename=(char *)malloc((k+1)*sizeof(char));
			k=0;
			while((c=inputfilename[k])!='\0') (seq->sourcefilename)[k++]=c;
			(seq->sourcefilename)[k]='\0';
			*/
			//seq->sourcefile=fopen(inputfilename,"r");
			//fsetpos(seq->sourcefile,&startpos);
		}
		printf("OK\n");
		fflush(stdout);
	}
	if(numseqs!=0){ // if seqs were present in the file
		seqFiles=(FILE **)realloc(seqFiles,(numFiles+1)*sizeof(FILE *));
		seqFiles[numFiles]=file;
		numFiles++;
		if(mergeseqs){ // only allowed for the first file
			numMergedSeqs=numseqs;
			mergedSeqsStartPos=(unsigned int *)malloc(numseqs*sizeof(unsigned int));
			mergedSeqsStartPos[0]=0; // save starting positions of each sequence inside the global merged sequence
			for(k=1;k<numMergedSeqs;k++) mergedSeqsStartPos[k]= ( mergedSeqsStartPos[(k-1)] + (allSequences[(k-1)]->size) + 1 );
			allSequences[0]->size=seqlen; // save the merged global sequence as the first sequence
			allSequences[0]->chars=seqchars;
		}
	} else { // no seqs inside this file
		fclose(file);
	}
	return numseqs;
}

void LoadSequenceChars(Sequence *seq){
	FILE *file;
	unsigned int i;
	int c;
	if((seq->chars)!=NULL) return;
	file=seqFiles[(seq->fileid)];
	//if((seq->chars)!=NULL || (seq->sourcefilename)==NULL) return;
	//if((file=fopen((seq->sourcefilename),"r"))==NULL) return;
	//if((seq->chars)!=NULL || (seq->sourcefile)==NULL) return;
	//file=(seq->sourcefile);
	fsetpos(file,&(seq->sourcefilepos));
	(seq->chars)=(char *)malloc(((seq->size)+1)*sizeof(char));
	/*
	i=0;
	while((c=fgetc(file))!=EOF && c!='>'){
		if(c>='a' && c<='z') c-=32;
		if(c>='A' && c<='Z' && i<seqsize){
			if(c=='A' || c=='C' || c=='G' || c=='T') (seq->chars)[i++]=c;
			else (seq->chars)[i++]='N';
		}
	}
	*/
	i=0;
	while((c=fgetc(file))!='>' && c!=EOF){
		c=charsTable[(unsigned char)c];
		if(c!=0 && i<(seq->size)) (seq->chars)[i++]=(char)c;
	}
	(seq->chars)[i]='\0';
	//fclose(file);
}

// Loads the letters of the sequence exactly as they are in the file (with lowercase letters and with all the ambiguity codes)
// NOTE: the size is always the same as when using LoadSequenceChars(), as long as the option to discard 'N's was not set
void LoadOriginalSequenceChars(Sequence *seq){
	FILE *file;
	unsigned int i;
	int c;
	FreeSequenceChars(seq);
	file=seqFiles[(seq->fileid)];
	fsetpos(file,&(seq->sourcefilepos));
	(seq->chars)=(char *)malloc(((size_t)(seq->size)+1)*sizeof(char));
	i=0;
	while((c=fgetc(file))!='>' && c!=EOF && i<(seq->size)){
		if((c>='A' && c<='Z') || (c>='a' && c<='z')) (seq->chars)[i++]=(char)c;
	}
	(seq->chars)[i]='\0';
}

void FreeSequenceChars(Sequence *seq){
	if((seq->chars)!=NULL) free(seq->chars);
	seq->chars=NULL;
}

// Given a position in the global merged seq, returns the id of the corresponding partial seq and updates the pos inside the seq
int GetSeqIdFromMergedSeqsPos(unsigned int *pos){
	int leftseq, rightseq, middleseq;
	leftseq=0;
	rightseq=(numMergedSeqs-1);
	while(leftseq!=rightseq){ // binary search
		middleseq=(leftseq+rightseq+1)/2; // +1 for ceiling
		if((*pos)>=mergedSeqsStartPos[middleseq]) leftseq=middleseq;
		else rightseq=(middleseq-1); // pos < middle ; -1 so the pointers are placed to the left of the pos
	}
	(*pos)-=mergedSeqsStartPos[leftseq];
	return leftseq;
}

// Returns the size of one of the sequences that were merged
unsigned int GetMergedSeqSize(int seqid){
	if(seqid!=(numMergedSeqs-1)) return (mergedSeqsStartPos[(seqid+1)]-mergedSeqsStartPos[seqid]-1); // do not count the separator
	return ((allSequences[0]->size)-mergedSeqsStartPos[seqid]); // the first sequence has the size of all of them together
}

int GetSeqIdFromSeqName(char *seqname){
	char *currentseqname, c, sc;
	int s, k, bestk, bests, i, si;
	bestk=0;
	bests=(-1);
	for(s=0;s<numSequences;s++){
		currentseqname=(allSequences[s]->name);
		k=0;
		//while(seqname[k]!='\0' && seqname[k]==currentseqname[k]) k++;
		i=0;
		si=0;
		c='\0';
		sc='\0';
		while(1){ // get longest match between the two names
			do c=seqname[i++];
			while( c!='\0' && !(c>=48 && c<=57) && !(c>=65 && c<=90) && !(c>=97 && c<=122) ); // alphanumeric chars only
			do sc=currentseqname[si++];
			while( sc!='\0' && !(sc>=48 && sc<=57) && !(sc>=65 && sc<=90) && !(sc>=97 && sc<=122) );
			if(c!=sc) break; // if the query name is a prefix of other incorrect name, the match size is not incremented next
			k++;
			if(c=='\0') break;
		}
		if(k>bestk){
			if(c=='\0' && sc=='\0') return s; // exact name match
			bestk=k; // keep sequence with longest match
			bests=s;
		}
	}
	if(bestk==0) return (-1); // no match
	return bests;
}

/*
char GetNextChar(int seqid){
	char c;
	do {
		c=charsTable[(unsigned char)fgetc(allSequences[seqid]->sourcefile)];
	} while(c==0);
	return c;
}

int GetNextCharCode(int seqid){
	FILE *file;
	char c;
	file=(allSequences[seqid]->sourcefile);
	while((c=fgetc(file))!=EOF && c!='>'){
		if(c>='a' && c<='z') c-=32;
		if(c>='A' && c<='Z'){
			if(c=='A') return 0;
			if(c=='C') return 1;
			if(c=='G') return 2;
			if(c=='T') return 3;
			return 4; // 'N'
		}
		if(c=='-') return 5;
	}
	return (-1);
}

char CharAt(int pos, int seqid){
	Sequence *seq;
	seq=allSequences[seqid];
	if((seq->rotation)!=0){
		pos+=(seq->rotation);
		if(pos>=(int)(seq->size)) pos-=(int)(seq->size);
	}
	return (seq->chars)[pos];
}
*/

// TODO: use quicksort
void SortSequences(int *seqsizes, int *sortedseqs, int numseqs){
	int i, j, k, minsize, minseq;
	for(i=0;i<numseqs;i++) sortedseqs[i]=i;
	for(i=0;i<numseqs;i++){
		k=sortedseqs[i]; // to prevent detection of an already detected minimum
		minseq=i;
		minsize=seqsizes[k];
		for(j=(i+1);j<numseqs;j++){
			k=sortedseqs[j];
			if(seqsizes[k]<minsize){
				minsize=seqsizes[k];
				minseq=j; // seq with min size at pos j of sortedSeqsIds array
			}
		}
		k=sortedseqs[minseq]; // seq with min size at pos k of unsorted seqs array
		sortedseqs[minseq]=sortedseqs[i]; // swap seqs at pos i and pos minseq
		sortedseqs[i]=k;
	}
}

// NOTE: supports the ambiguity codes too, and keeps the lowercase letters
void ReverseComplementSequence(char *text, unsigned int textsize){
	static const char letters[]="ACGTURYKMBDHVacgturykmbdhv";
	static const char complements[]="TGCAAYRMKVHDBtgcaayrmkvhdb";
	char table[256], charleft;
	unsigned int posleft, posright;
	int i;
	for(i=0;i<256;i++) table[i]=(char)i; // all the other letters do not change
	for(i=0;letters[i]!='\0';i++) table[(unsigned char)letters[i]]=complements[i];
	for(posleft=0,posright=textsize;posleft<posright;posleft++){
		posright--;
		charleft=table[(unsigned char)text[posleft]];
		text[posleft]=table[(unsigned char)text[posright]]; // if both are the same letter, it is only changed once
		text[posright]=charleft;
	}
}
