/* ================================================================= *
 *  slamem.c : Main application                                      *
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
#include "tools.h"
#include "sequence.h"
#include "memsearch.h"
#include "graphics.h"

#define VERSION "0.9.0"

//#define BENCHMARK 1
#if defined(unix) && defined(BENCHMARK)
#include "unistd.h"
#endif

#ifdef _MSC_VER
#define PAUSE_AT_EXIT 1
#endif

#define MATCH_TYPE_CHAR "EAU"
#define MAX_NAME_SIZE 4096

// Data needed to process each match
typedef struct _MatchesInfo {
	FILE *file; // output file
	int numRefs;
	int skippedRef; // reference that is the same sequence as the current query (when comparing a file with itself), or -1
	int matchType;
	int minSize;
	unsigned int refSize;
	char *query; // chars of the current query
	unsigned int querySize;
	long long int numMatches; // number of matches saved for the current query
	long long int sumSizes; // sum of the sizes of those matches
	int *coverChanges; // number of matches that start minus the number of matches that end at each position of the reference
	char *isCommon; // positions of the reference that are covered by matches of all the queries
	MatchHandler handler; // function that processes the matches when there are multiple references
} MatchesInfo;

// Splits the matches that go from one reference to the next one, because the 'N's of the query can match the ones that separate them
static void SplitMatch(unsigned int refPos, unsigned int queryPos, int size, void *data){
	MatchesInfo *info;
	unsigned int pos;
	int refId, partSize, isUnique;
	info=(MatchesInfo *)data;
	isUnique=((info->matchType)==MATCH_TYPE_MAM); // if the match has to be unique, all its parts have to be unique too
	while(size>=(info->minSize)){
		pos=refPos;
		refId=GetSeqIdFromMergedSeqsPos(&pos); // get ref id and pos inside that ref
		partSize=(int)(GetMergedSeqSize(refId)-pos);
		if(partSize>size) partSize=size;
		if(partSize>=(info->minSize) && (!isUnique || CountOccurrences(((info->query)+queryPos),(unsigned int)partSize)==1))
			(info->handler)(refPos,queryPos,partSize,data);
		partSize++; // skip the separator too
		refPos+=(unsigned int)partSize;
		queryPos+=(unsigned int)partSize;
		size-=partSize;
	}
}

// Writes one match to the output file
static void SaveMatch(unsigned int refPos, unsigned int queryPos, int size, void *data){
	MatchesInfo *info;
	int refId;
	info=(MatchesInfo *)data;
	if((info->numRefs)!=1){ // multiple refs
		refId=GetSeqIdFromMergedSeqsPos(&refPos); // get ref id and pos inside that ref
		if(refId==(info->skippedRef)) return;
		fprintf(info->file," %s\t",(allSequences[refId]->name));
	}
	fprintf(info->file,"%u\t%u\t%d\n",(refPos+1),(queryPos+1),size);
	(info->numMatches)++;
	(info->sumSizes)+=size;
}

// Marks where the match starts and ends in the reference
static void MarkMatch(unsigned int refPos, unsigned int queryPos, int size, void *data){
	MatchesInfo *info;
	unsigned int sizeUpToEnd;
	(void)queryPos;
	info=(MatchesInfo *)data;
	sizeUpToEnd=((info->refSize)-refPos);
	(info->coverChanges[refPos])++;
	if((unsigned int)size<sizeUpToEnd) (info->coverChanges[(refPos+(unsigned int)size)])--;
	else if((unsigned int)size>sizeUpToEnd){ // in circular mode, the match can continue at the beginning of the reference
		(info->coverChanges[0])++;
		(info->coverChanges[((unsigned int)size-sizeUpToEnd)])--;
	}
}

// Saves only the parts of the match that are common to all the queries
static void SaveCommonParts(unsigned int refPos, unsigned int queryPos, int size, void *data){
	MatchesInfo *info;
	unsigned int refStart, queryStart;
	int i, partSize;
	info=(MatchesInfo *)data;
	refStart=refPos;
	queryStart=queryPos;
	partSize=0;
	for(i=0;i<=size;i++){
		if(i<size && info->isCommon[refPos]) partSize++;
		else {
			if(partSize>=(info->minSize)) SaveMatch(refStart,queryStart,partSize,data);
			partSize=0;
		}
		if((++refPos)==(info->refSize)) refPos=0;
		if((++queryPos)==(info->querySize)) queryPos=0;
		if(partSize==0){ // the next part can only start at the next position
			refStart=refPos;
			queryStart=queryPos;
		}
	}
}

// Finds the positions of the reference that are covered by matches of all the queries
static void FindCommonPositions(int numRefs, int numSeqs, int bothStrands, MatchOptions *options, MatchesInfo *info){
	unsigned int pos, numCommon;
	int i, s, depth;
	info->handler=MarkMatch;
	info->isCommon=(char *)malloc((info->refSize)*sizeof(char));
	info->coverChanges=(int *)malloc((info->refSize)*sizeof(int));
	if(info->isCommon==NULL || info->coverChanges==NULL) exitMessage("Not enough memory");
	memset(info->isCommon,1,(info->refSize)*sizeof(char));
	numCommon=(info->refSize);
	for(i=numRefs;i<numSeqs;i++){
		memset(info->coverChanges,0,(info->refSize)*sizeof(int));
		LoadSequenceChars(allSequences[i]);
		info->query=(allSequences[i]->chars);
		info->querySize=(allSequences[i]->size);
		for(s=0;s<=bothStrands;s++){
			if(s!=0) ReverseComplementSequence((allSequences[i]->chars),(allSequences[i]->size));
			FindMatches((allSequences[i]->chars),(allSequences[i]->size),options,((info->numRefs)==1)?MarkMatch:SplitMatch,(void *)info);
		}
		FreeSequenceChars(allSequences[i]);
		numCommon=0;
		depth=0; // number of matches over this position
		for(pos=0;pos<(info->refSize);pos++){
			depth+=(info->coverChanges[pos]);
			if(depth==0) info->isCommon[pos]=0;
			else if(info->isCommon[pos]) numCommon++;
		}
	}
	free(info->coverChanges);
	printf(":: %.1lf%% of the reference is common to all the queries\n",100.0*(double)numCommon/(double)(info->refSize));
	fflush(stdout);
}

// Finds the matches between the reference(s) and all the queries, and writes them to the output file
void GetMatches(int numRefs, int numSeqs, int matchType, int minMatchSize, int bothStrands, int isCircular, int onlyCommon, int isSameFile, char *outFilename, char *noMatchesFilename){
	FILE *noMatchesFile;
	MatchOptions options;
	MatchesInfo info;
	int i, k, s, numQueries, numWithoutMatches, queryHasMatches;
	long long int totalNumMatches, totalSumSizes;
	#if defined(unix) && defined(BENCHMARK)
	char command[32];
	int commretval;
	#endif
	printf("> Using options: minimum M%cM length = %d ; strand = %s%s%s\n",MATCH_TYPE_CHAR[matchType],minMatchSize,(bothStrands==0)?"forward only":"forward + reverse",(isCircular)?" ; circular sequences":"",(onlyCommon)?" ; common to all queries":"");
	noMatchesFile=NULL;
	if((info.file=fopen(outFilename,"w"))==NULL){
		printf("\n> ERROR: Cannot create output file <%s>\n",outFilename);
		exit(-1);
	}
	if(noMatchesFilename!=NULL && (noMatchesFile=fopen(noMatchesFilename,"w"))==NULL){
		printf("\n> ERROR: Cannot create output file <%s>\n",noMatchesFilename);
		exit(-1);
	}
	printf("> Building index for reference sequence");
	if(numRefs==1) printf(" \"%s\"",(allSequences[0]->name));
	else printf("s");
	printf(" (%u bp) ...\n",(allSequences[0]->size));
	fflush(stdout);
	BuildReferenceIndex((allSequences[0]->chars),(allSequences[0]->size),isCircular,1);
	FreeSequenceChars(allSequences[0]);
	#if defined(unix) && defined(BENCHMARK)
	sprintf(command,"memusgpid %d &",(int)getpid());
	commretval=system(command);
	#endif
	options.type=(matchType==1)?MATCH_TYPE_MAM:MATCH_TYPE_MEM;
	options.minSize=minMatchSize;
	options.matchNs=1;
	options.verbose=0;
	info.numRefs=numRefs;
	info.skippedRef=(-1);
	info.matchType=options.type;
	info.minSize=minMatchSize;
	info.refSize=(allSequences[0]->size);
	info.isCommon=NULL;
	if(onlyCommon){
		printf("> Searching for the regions common to all queries ...\n");
		fflush(stdout);
		FindCommonPositions(numRefs,numSeqs,bothStrands,&options,&info);
	}
	info.handler=(onlyCommon)?SaveCommonParts:SaveMatch;
	printf("> Matching query sequences against index ...\n");
	fflush(stdout);
	options.verbose=1;
	numQueries=(numSeqs-numRefs);
	numWithoutMatches=0;
	totalNumMatches=0;
	totalSumSizes=0;
	for(i=numRefs;i<numSeqs;i++){ // process all queries
		LoadSequenceChars(allSequences[i]);
		info.query=(allSequences[i]->chars);
		info.querySize=(allSequences[i]->size);
		if(isSameFile && numRefs!=1){ // do not match this sequence with itself
			for(k=0;k<numRefs;k++) if((allSequences[k]->order)==(allSequences[i]->order)) break;
			info.skippedRef=(k==numRefs)?(-1):k;
		}
		queryHasMatches=0;
		for(s=0;s<=bothStrands;s++){ // process one or both strands
			if(s!=0) ReverseComplementSequence((allSequences[i]->chars),(allSequences[i]->size)); // convert to reverse strand
			printf(":: \"%s%s\" ",(allSequences[i]->name),(s==0)?"":" Reverse");
			fprintf(info.file,">%s%s\n",(allSequences[i]->name),(s==0)?"":" Reverse");
			fflush(stdout);
			info.numMatches=0;
			info.sumSizes=0;
			FindMatches((allSequences[i]->chars),(allSequences[i]->size),&options,(numRefs==1)?info.handler:SplitMatch,(void *)&info);
			totalNumMatches+=info.numMatches;
			totalSumSizes+=info.sumSizes;
			if(info.numMatches!=0) queryHasMatches=1;
			printf(" (%lld M%cMs ; avg size = %lld bp)\n",info.numMatches,MATCH_TYPE_CHAR[matchType],(info.numMatches==0)?0:(info.sumSizes/info.numMatches));
			fflush(stdout);
		} // end of loop for both strands
		if(!queryHasMatches){
			numWithoutMatches++;
			if(noMatchesFile!=NULL) fprintf(noMatchesFile,"%s\n",(allSequences[i]->name));
		}
		FreeSequenceChars(allSequences[i]);
	} // end of loop for all queries
	FreeReferenceIndex();
	free(info.isCommon);
	if(numQueries!=1){ // if more than one query, print average stats for all queries
		printf(":: Average %lld M%cMs found per query sequence (total = %lld, avg size = %lld bp)\n",(totalNumMatches/numQueries),MATCH_TYPE_CHAR[matchType],totalNumMatches,(totalNumMatches==0)?0:(totalSumSizes/totalNumMatches));
	}
	if(numWithoutMatches!=0) printf("> WARNING: %d quer%s without any M%cMs\n",numWithoutMatches,(numWithoutMatches==1)?"y":"ies",MATCH_TYPE_CHAR[matchType]);
	printf("> Saving M%cMs to <%s> ... ",MATCH_TYPE_CHAR[matchType],outFilename);
	fflush(stdout);
	if(ferror(info.file) | fclose(info.file)) exitMessage("Cannot write to the output file");
	printf("OK\n");
	if(noMatchesFile!=NULL){
		printf("> Saving names of the queries without M%cMs to <%s> ... ",MATCH_TYPE_CHAR[matchType],noMatchesFilename);
		if(ferror(noMatchesFile) | fclose(noMatchesFile)) exitMessage("Cannot write to the output file");
		printf("OK\n");
	}
	fflush(stdout);
}

typedef struct _MEMInfo {
	char refName[65];
	int refPos;
	int queryPos;
	int size;
} MEMInfo;

int MEMInfoSortFunction(const void *a, const void *b){
	char *charsa, *charsb;
	int diff;
	diff = 0;
	charsa = (((MEMInfo *)a)->refName);
	charsb = (((MEMInfo *)b)->refName);
	while((diff=(int)((*charsa)-(*charsb)))==0 && (*charsa)!='\0'){ charsa++; charsb++; }
	if(diff==0){
		diff = ((((MEMInfo *)a)->refPos) - (((MEMInfo *)b)->refPos));
		if(diff==0) diff = ((((MEMInfo *)a)->queryPos) - (((MEMInfo *)b)->queryPos));
	}
	return diff;
}


// Gets the name of a sequence from the current line of the MEMs file
static void ReadSequenceName(FILE *memsFile, char *seqname){
	int c, n;
	n=0;
	while((c=fgetc(memsFile))!='\n' && c!=EOF){
		if(c!='\r' && n<(MAX_NAME_SIZE-1)) seqname[n++]=(char)c;
	}
	seqname[n]='\0';
}

// NOTE: the spacing of the MUMmer output format is in the form: "  <max_ref_name_size> <9_spaces_number> <9_spaces_number> <9_spaces_number>"
// NOTE: in multi-ref format (4 columns) the name of the ref is considered only up to the 1st space char
void SortMEMsFile(char *memsFilename){
	FILE *memsFile, *sortedMemsFile;
	char *sortedMemsFilename, seqname[MAX_NAME_SIZE];
	int c, numMems, maxNumMems, numSeqs, refpos, querypos, memsize, formatNumFields, n;
	MEMInfo *memsArray;
	printf("> Sorting MEMs from <%s> ",memsFilename);
	fflush(stdout);
	if((memsFile=fopen(memsFilename, "r"))==NULL){
		printf("\n> ERROR: Cannot read input file\n");
		exit(-1);
	}
	c=fgetc(memsFile);
	if(c!='>'){
		printf("\n> ERROR: Invalid MEMs file\n");
		exit(-1);
	}
	while(c=='>'){
		c=fgetc(memsFile);
		while(c!='\n' && c!=EOF) c=fgetc(memsFile);
		c=fgetc(memsFile);
	}
	if(c==EOF){
		printf("\n> ERROR: No MEMs inside file\n");
		exit(-1);
	}
	formatNumFields=0;
	while(1){
		while(c==' ' || c=='\t') c=fgetc(memsFile);
		if(c!='\n'){
			formatNumFields++;
			while(c!=' ' && c!='\t' && c!='\n' && c!=EOF) c=fgetc(memsFile);
		}
		if(c=='\n' || c==EOF) break;
	}
	if(formatNumFields!=3 && formatNumFields!=4){
		printf("\n> ERROR: Invalid MEMs file format\n");
		exit(-1);
	}
	rewind(memsFile);
	if(formatNumFields==4) printf("(multiple references) ");
	printf("...\n");
	sortedMemsFilename=AppendToBasename(memsFilename,"-sorted.txt");
	if((sortedMemsFile=fopen(sortedMemsFilename,"w"))==NULL){
		printf("> ERROR: Cannot write output file\n");
		exit(-1);
	}
	seqname[0]='\0';
	refpos=-1;
	querypos=-1;
	memsize=-1;
	numSeqs=0;
	numMems=0;
	maxNumMems=0;
	memsArray=NULL;
	while(1){
		c=fgetc(memsFile);
		if(c=='>' || c==EOF){
			if(numSeqs!=0){
				printf("(%d MEMs)\n",numMems);
				fflush(stdout);
				qsort(memsArray,numMems,sizeof(MEMInfo),MEMInfoSortFunction);
				fprintf(sortedMemsFile,">%s\n",seqname);
				while(numMems!=0){
					numMems--;
					refpos=memsArray[numMems].refPos;
					querypos=memsArray[numMems].queryPos;
					memsize=memsArray[numMems].size;
					if(formatNumFields==4) fprintf(sortedMemsFile," %s\t",(memsArray[numMems].refName));
					fprintf(sortedMemsFile,"%d\t%d\t%d\n",refpos,querypos,memsize);
				}
			}
			if(c==EOF) break;
			numMems=0;
			ReadSequenceName(memsFile,seqname);
			printf(":: '%s' ... ",seqname);
			fflush(stdout);
			numSeqs++;
			continue;
		} else ungetc(c,memsFile);
		if(numMems==maxNumMems){
			maxNumMems+=1024;
			memsArray=(MEMInfo *)realloc(memsArray,(maxNumMems*sizeof(MEMInfo)));
		}
		if(formatNumFields==4) n=fscanf(memsFile," %64[^\t ]",(memsArray[numMems].refName));
		else memsArray[numMems].refName[0]='\0';
		n=fscanf(memsFile," %d %d %d ",&refpos,&querypos,&memsize);
		if(n!=3){
			printf("\n> ERROR: Invalid format\n");
			exit(-1);
		}
		memsArray[numMems].refPos=refpos;
		memsArray[numMems].queryPos=querypos;
		memsArray[numMems].size=memsize;
		numMems++;
	}
	printf("> Saving sorted MEMs to <%s> ...\n",sortedMemsFilename);
	fflush(stdout);
	fclose(memsFile);
	fclose(sortedMemsFile);
	free(sortedMemsFilename);
	free(memsArray);
	printf("> Done!\n");
	#ifdef PAUSE_AT_EXIT
	getchar();
	#endif
	exit(0);
}

// TODO: when supporting multiple references, also support MEMs file in proper format (4 fields per line, starting with ref name)
void CreateMemMapImage(char *memsFilename){
	FILE *memsFile;
	char seqname[MAX_NAME_SIZE], **seqsNames, *imageFilename;
	int c, i, numSeqs, *seqsSizes, numMems, refPos, queryPos, memSize, partSize, strand, k;
	numSeqs=1;
	for(i=1;i<numSequences;i++){ // count number of references (seqs inside ref file)
		if((allSequences[i]->fileid)==(allSequences[0]->fileid)) numSeqs++;
	}
	if(numSeqs>1){
		printf("\n> ERROR: Support for visualizing multiple reference sequences is not implemented yet.\n");
		printf("\tIf you require this feature, please request it to the author.\n");
		exit(-1);
	}
	printf("> Processing MEMs from <%s> ...\n",memsFilename);
	fflush(stdout);
	if((memsFile=fopen(memsFilename,"r"))==NULL){
		printf("\n> ERROR: Cannot read file\n");
		exit(-1);
	}
	seqsSizes=(int *)malloc(numSequences*sizeof(int));
	seqsNames=(char **)malloc(numSequences*sizeof(char *));
	for(i=0;i<numSequences;i++){
		seqsSizes[i]=(allSequences[i]->size);
		seqsNames[i]=(allSequences[i]->name);
	}
	InitializeRefAlignmentImage(seqsSizes,numSequences);
	seqname[0]='\0';
	refPos=-1;
	queryPos=-1;
	memSize=-1;
	strand=0;
	numSeqs=0;
	numMems=0;
	while(1){
		c=fgetc(memsFile);
		if(c=='>' || c==EOF){
			if(numSeqs!=0){
				printf("(%d MEMs)\n",numMems);
				fflush(stdout);
			}
			if(c==EOF) break;
			numMems=0;
			ReadSequenceName(memsFile,seqname);
			printf(":: '%s' ... ",seqname);
			fflush(stdout);
			i=0; // check if seq name ends with string "Reverse"
			while(seqname[i]!='\0') i++;
			if(i>7) i-=7;
			for(k=0;k<8;k++,i++) if(("Reverse"[k])!=seqname[i]) break;
			if(k==8) strand=1; // reverse strand of the previous sequence
			else {
				strand=0;
				numSeqs++;
				if(numSeqs==numSequences){
					printf("\n> ERROR: MEMs file not generated from this query file (too many sequences)\n");
					exit(-1);
				}
				for(;numSeqs<numSequences;numSeqs++){ // get the sequence with the same name as in the MEMs file
					for(k=0;seqname[k]!='\0';k++) if((seqname[k])!=(seqsNames[numSeqs][k])) break;
					if((seqname[k])=='\0' && (seqsNames[numSeqs][k])=='\0') break;
				}
				if(numSeqs==numSequences){
					printf("\n> ERROR: Sequence name was not found in query file\n");
					exit(-1);
				}
			}
			continue;
		} else ungetc(c,memsFile);
		k=fscanf(memsFile," %d %d %d ",&refPos,&queryPos,&memSize);
		if(k!=3){
			printf("\n> ERROR: Invalid MEM format\n");
			exit(-1);
		}
		if( numSeqs==0 || refPos<=0 || queryPos<=0 || memSize<=0 ){
			printf("\n> ERROR: Invalid MEM values\n");
			exit(-1);
		}
		if( refPos>seqsSizes[0] || queryPos>seqsSizes[numSeqs] || memSize>seqsSizes[0] || memSize>seqsSizes[numSeqs] ){
			printf("\n> ERROR: MEMs file not generated from these sequence files (positions larger than the sequences)\n");
			exit(-1);
		}
		refPos--; // convert from 1-based position to 0-based position
		queryPos--;
		while(memSize!=0){ // circular MEMs can continue from the end to the beginning of the sequences, so draw each part separately
			partSize=memSize;
			if(partSize>(seqsSizes[0]-refPos)) partSize=(seqsSizes[0]-refPos);
			if(partSize>(seqsSizes[numSeqs]-queryPos)) partSize=(seqsSizes[numSeqs]-queryPos);
			if(strand==0) DrawRefAlignmentBlock(queryPos,refPos,partSize,numSeqs);
			else DrawRefAlignmentBlock((seqsSizes[numSeqs]-(queryPos+partSize)),refPos,(-partSize),numSeqs); // the position is relative to the rev strand, so convert it to fwd strand
			refPos=((refPos+partSize)%seqsSizes[0]);
			queryPos=((queryPos+partSize)%seqsSizes[numSeqs]);
			memSize-=partSize;
		}
		numMems++;
	}
	fclose(memsFile);
	imageFilename=AppendToBasename(memsFilename,".bmp");
	FinalizeRefAlignmentImage(seqsNames,imageFilename);
	free(imageFilename);
	free(seqsSizes);
	free(seqsNames);
	DeleteAllSequences();
	printf("> Done!\n");
	#ifdef PAUSE_AT_EXIT
	getchar();
	#endif
	exit(0);
}

// Cleans all invalid characters from a FASTA file (leaving only ACGT) and joins multiple sequences if present
void CleanFasta(char *fastafilename){
	FILE *fastafile, *cleanfile;
	char *cleanfilename;
	unsigned int charcount,invalidcharcount,sequencecount,linesize;
	int c;
	printf("> Opening FASTA file <%s> ... ",fastafilename);
	fflush(stdout);
	if((fastafile=fopen(fastafilename,"r"))==NULL){
		printf("\n> ERROR: FASTA file not found\n");
		exit(-1);
	}
	c=fgetc(fastafile);
	if(c!='>'){
		printf("\n> ERROR: Invalid FASTA file\n");
		exit(-1);
	}
	printf("OK\n");
	cleanfilename=AppendToBasename(fastafilename,"-clean.fasta");
	printf("> Creating clean FASTA file <%s> ... ",cleanfilename);
	fflush(stdout);
	if((cleanfile=fopen(cleanfilename,"w"))==NULL){
		printf("\n> ERROR: Can't write clean FASTA file\n");
		exit(-1);
	}
	fprintf(cleanfile,">%s\n",fastafilename); // filename as label
	linesize=0;
	charcount=0;
	invalidcharcount=0;
	sequencecount=0;
	while(c!=EOF){
		if(c=='A' || c=='C' || c=='G' || c=='T'){
			fputc(c,cleanfile);
			charcount++;
			linesize++;
			if(linesize==100){ // split sequence by lines of size 100
				fputc('\n',cleanfile);
				linesize=0;
			}
		} else if(c=='a' || c=='c' || c=='g' || c=='t'){
			fputc((c-32),cleanfile);
			charcount++;
			linesize++;
			if(linesize==100){ // split sequence by lines of size 100
				fputc('\n',cleanfile);
				linesize=0;
			}
		} else if(c=='>'){ // new sequence
			while(c!='\n' && c!=EOF) c=fgetc(fastafile); // skip description of sequence
			sequencecount++;
		} else if(c>32 && c<127) invalidcharcount++; // invalid alphanumeric character
		c=fgetc(fastafile);
	}
	if(linesize!=0) fputc('\n',cleanfile); // ending newline
	fclose(fastafile);
	fclose(cleanfile);
	free(cleanfilename);
	printf(" OK\n");
	printf(":: %u total chars",charcount);
	if(invalidcharcount!=0) printf(" (%u non ACGT chars removed)",invalidcharcount);
	if(sequencecount>1) printf(" ; %u sequences merged",sequencecount);
	printf("\n");
	printf("> Done!\n");
	#ifdef PAUSE_AT_EXIT
	getchar();
	#endif
	exit(0);
}

// Checks if a file that is going to be written is not one of the input files, because they are still needed
static void CheckOutputFile(char *filename, int argc, char *argv[], char *isArgFastaFile){
	int i;
	for(i=1;i<argc;i++){
		if(isArgFastaFile[i] && IsSameFile(filename,argv[i])){
			printf("> ERROR: The output file <%s> is also an input file\n",filename);
			exit(-1);
		}
	}
}

// TODO: if multiple refs exist draw all refs names bellow ref image, one name per row, and vertical lines on each split point extending to corresponding row (box around names or horizontal line above names right extended to the max of name length or split point; grey line when overlapping)
// TODO: enable option "-v" on normal mode to create image automatically after finding MEMs (directly draw each block inside MEMs finding function) (or if "-v" set, call function to check if any of the input files is a mems file, set new var "memsFile", and pass it to image function)
// TODO: draw gene annotations in image if GFF present (first detect type of all input files, set "memsFile"/"gffFile" variables, add all Fastas to a new array and use it as arg to loadSequences function)
// TODO: remove "baseBwtPos" field from SLCP structure to save memory and benchmark new running times
// TODO: output MUMs (only once in query) and Multi-MEMS (same number in ref and all queries)
int main(int argc, char *argv[]){
	int i, j, n, numFiles, numSeqsInFirstFile, refFileArgNum, memsFileArgNum, refNameSearchArgNum, noMatchesFileArgNum;
	int argMatchType, argBothStrands, argNoNs, argMinMemSize, argMinSeqLen, argCircular, argOnlyCommon, argSameFile;
	char *outFilename, *isArgFastaFile, *refNameSearch, optionChar;
	printf("[ slaMEM v%s ]\n\n",VERSION);
	if(argc<3){
		printf("Usage:\n");
		printf("\t%s (<options>) <reference_file> <query_file(s)>\n",argv[0]);
		printf("Options:\n");
		printf("\t-mem\tfind MEMs: any number of occurrences in both ref and query (default)\n");
		printf("\t-mam\tfind MAMs: unique in ref but any number in query\n");
		//printf("\t-mum\tfind MUMs: unique both in ref and query\n");
		printf("\t-l\tminimum match length (default=20)\n");
		printf("\t-o\toutput file name (default=\"*-mems.txt\")\n");
		printf("\t-b\tprocess both forward and reverse strands\n");
		printf("\t-q\tcircular mode: the matches can go from the end to the beginning of the sequences\n");
		printf("\t-k\tsave only the parts of the matches that are common to all the queries\n");
		printf("\t-n\tdiscard 'N' characters in the sequences\n");
		printf("\t-m\tminimum sequence size (e.g. to ignore small scaffolds)\n");
		printf("\t-r\tload only the reference(s) whose name(s) contain(s) this string\n");
		printf("\t-e\tcompare the sequences of a single file with each other\n");
		printf("\t-z\tsave the names of the queries without any matches in this file\n");
		printf("Extra:\n");
		printf("\t-v\tgenerate MEMs map image from this MEMs file\n");
		//printf("\t-s\tsort MEMs file\n");
		//printf("\t-c\tclean FASTA file\n");
		printf("Example:\n");
		printf("\t%s -b -l 10 ./ref.fna ./query.fna\n",argv[0]);
		printf("\t%s -q -l 10 ./ref.fna ./query.fna\n",argv[0]);
		printf("\t%s -v ./ref-mems.txt ./ref.fna ./query.fna\n",argv[0]);
		return (-1);
	}
	if( ParseArgument(argc,argv,"S",0) ){ // Sort MEMs
		if(argc!=3){
			printf("Usage: %s -s <mems_file>\n\n",argv[0]);
			return (-1);
		}
		SortMEMsFile(argv[2]);
		return 0;
	}
	if( ParseArgument(argc,argv,"C",0) ){ // Clean FASTA file
		if(argc!=3){
			printf("Usage: %s -c <fasta_file>\n\n",argv[0]);
			return (-1);
		}
		CleanFasta(argv[2]);
		return 0;
	}
	n=0;
	isArgFastaFile=(char *)calloc(argc,sizeof(char));
	numFiles=0;
	for(i=1;i<argc;i++){
		if(argv[i][0]=='-'){ // skip arguments for options
			optionChar=argv[i][1];
			if(optionChar>='A' && optionChar<='Z') optionChar=(char)('a' + (optionChar - 'A'));
			if(optionChar=='m' && (argv[i][2]=='e' || argv[i][2]=='E' || argv[i][2]=='a' || argv[i][2]=='A')) continue; // options "-mem" and "-mam"
			if(optionChar=='\0' || argv[i][2]!='\0' || strchr("lombqknrezv",optionChar)==NULL){
				printf("> ERROR: Unknown option \"%s\"\n",argv[i]);
				return (-1);
			}
			if(strchr("lomrzv",optionChar)!=NULL && (i+1)==argc){
				printf("> ERROR: No value for option \"%s\"\n",argv[i]);
				return (-1);
			}
			if(optionChar=='l' || optionChar=='o' || optionChar=='m' || optionChar=='z' || optionChar=='v') i++; // skip value of these options
			else if(optionChar=='r'){ // skip reference name string (can span through multiple args)
				i++;
				j=0;
				optionChar=argv[i][0];
				if(optionChar=='\'' || optionChar=='\"') j=1; // string can be enclosed in quotes
				else optionChar='\0';
				n=0;
				while(argv[i][j]!=optionChar){ // count chars of string
					if(argv[i][j]=='\0'){
						i++; // go to next argument
						if(i==argc) break;
						j=0;
					} else j++;
					n++;
				}
			}
			continue;
		}
		isArgFastaFile[i]=1;
		numFiles++;
	}
	argSameFile=ParseArgument(argc,argv,"E",0);
	if(argSameFile){
		if(numFiles!=1) exitMessage("Exactly one sequence file is needed when comparing its sequences with each other");
	} else if(numFiles<2) exitMessage("Not enough input sequence files provided");
	argNoNs=ParseArgument(argc,argv,"N",0);
	argMinSeqLen=ParseArgument(argc,argv,"M",1);
	if(argMinSeqLen<0) argMinSeqLen=0;
	refNameSearchArgNum=ParseArgument(argc,argv,"R",2);
	if(refNameSearchArgNum==(-1)) refNameSearch=NULL;
	else { // get reference name string
		if(n==0) exitMessage("No reference name string provided");
		refNameSearch=(char *)calloc((n+1),sizeof(char));
		i=refNameSearchArgNum;
		j=0;
		optionChar=argv[i][0];
		if(optionChar=='\'' || optionChar=='\"') j=1;
		else optionChar='\0';
		n=0;
		while(argv[i][j]!=optionChar){
			if(argv[i][j]=='\0'){
				i++;
				if(i==argc) break;
				j=0;
				refNameSearch[n]=' ';
			} else{
				refNameSearch[n]=argv[i][j];
				j++;
			}
			n++;
		}
		refNameSearch[n]='\0';
	}
	memsFileArgNum=ParseArgument(argc,argv,"V",2);
	refFileArgNum=(-1);
	numSeqsInFirstFile=0;
	numFiles=0;
	numSequences=0; // initialize global variable needed by sequence functions
	for(i=1;i<argc;i++){
		if(!isArgFastaFile[i]) continue; // skip options and their arguments
		n=LoadSequencesFromFile(argv[i],((numFiles==0 && memsFileArgNum==(-1))?1:0),((numFiles==0)?1:0),argNoNs,(unsigned int)argMinSeqLen,(numFiles==0)?refNameSearch:NULL);
		if(n!=0) numFiles++;
		if(numFiles==0) exitMessage("No valid sequences found in reference file");
		if(numFiles==1 && refFileArgNum==(-1)){ // reference file
			refFileArgNum=i;
			numSeqsInFirstFile=n;
			if(argSameFile && LoadSequencesFromFile(argv[i],0,0,argNoNs,(unsigned int)argMinSeqLen,NULL)!=0) numFiles++; // load it again as the query file
		}
	}
	if(refNameSearch!=NULL) free(refNameSearch);
	//if(numFiles==0) exitMessage("No reference or query files provided");
	n=(numSequences-numSeqsInFirstFile);
	if(numFiles==1 || n==0) exitMessage("No valid query sequences found");
	printf("> %d reference%s and %d quer%s successfully loaded\n",numSeqsInFirstFile,((numSeqsInFirstFile==1)?"":"s"),n,((n==1)?"y":"ies"));
	if(memsFileArgNum!=(-1)){ // Create MEMs image
		free(isArgFastaFile);
		CreateMemMapImage(argv[memsFileArgNum]);
		return 0;
	}
	argMatchType=0; // MEMs mode
	if( ParseArgument(argc,argv,"MA",0) ) argMatchType=1; // MAMs mode
	argBothStrands=ParseArgument(argc,argv,"B",0);
	argOnlyCommon=ParseArgument(argc,argv,"K",0);
	argCircular=ParseArgument(argc,argv,"Q",0);
	if(argCircular && numSeqsInFirstFile!=1) exitMessage("Circular mode needs a single reference sequence (option \"-r\" can be used to choose one by its name)");
	argMinMemSize=ParseArgument(argc,argv,"L",1);
	if(argMinMemSize==(-1)) argMinMemSize=20; // default minimum MEM length is 20
	if(argMinMemSize<=0) exitMessage("Invalid minimum match length");
	n=ParseArgument(argc,argv,"O",2);
	if(n==(-1)) outFilename=AppendToBasename(argv[refFileArgNum],"-mems.txt"); // default output base filename is the ref filename
	else outFilename=argv[n];
	noMatchesFileArgNum=ParseArgument(argc,argv,"Z",2);
	CheckOutputFile(outFilename,argc,argv,isArgFastaFile);
	if(noMatchesFileArgNum!=(-1)){
		CheckOutputFile(argv[noMatchesFileArgNum],argc,argv,isArgFastaFile);
		if(strcmp(argv[noMatchesFileArgNum],outFilename)==0) exitMessage("The two output files cannot be the same");
	}
	free(isArgFastaFile);
	GetMatches(numSeqsInFirstFile,numSequences,argMatchType,argMinMemSize,argBothStrands,argCircular,argOnlyCommon,argSameFile,outFilename,(noMatchesFileArgNum==(-1))?NULL:argv[noMatchesFileArgNum]);
	if(n==(-1)) free(outFilename);
	DeleteAllSequences();
	printf("> Done!\n");
	#ifdef PAUSE_AT_EXIT
	getchar();
	#endif
	return 0;
}
