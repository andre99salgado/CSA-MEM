/* ================================================================= *
 *  csamem.c : Main application of CSA-MEM                           *
 *                                                                   *
 *  CSA-MEM: Enhancing Circular DNA Multiple Alignment through Text  *
 *           Indexing Algorithms                                     *
 *                                                                   *
 *  Rotates a set of circular sequences so that all of them start at *
 *  the same place, before aligning them with any regular (linear)   *
 *  multiple sequence alignment tool.                                *
 *                                                                   *
 *  This file is subject to the terms and conditions defined in the  *
 *  file 'LICENSE', which is part of this source code package.       *
 * ================================================================= */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include "tools.h"
#include "sequence.h"
#include "alignment.h"
#include "rotation.h"
#include "circular.h"
#include "genes.h"

#define VERSION "1.0.0"
#define FASTA_LINE_SIZE 80
#define REVERSED_NAME " (reverse complement)" // added to the names of the sequences that were converted to the opposite strand
#define MIN_GENE_SIZE 8 // smaller sequences exist everywhere
#define NUM_START_LETTERS 1000 // if the start is a position, this number of letters after it are used in the same way as a gene

static Gene *genes = NULL; // there can be several versions of the same gene
static int numGenes = 0;

static void PrintUsage(char *programName){
	printf("Rotates circular sequences so that all of them start at the same place.\n");
	printf("Usage:\n");
	printf("\t%s (<options>) <fasta_file(s)>\n",programName);
	printf("Options:\n");
	printf("\t-o\toutput file name (default=\"*-rotated.fasta\")\n");
	printf("\t-s\tplace where all the sequences should start (default=automatic), which can be:\n");
	printf("\t\t- a position of the first sequence (\"-s 1\" to keep its current start)\n");
	printf("\t\t- one of the included genes: dnaA (bacteria), COX1 (mitochondria of animals) or tRNA-Phe (mitochondria of vertebrates)\n");
	printf("\t\t- any other gene (a FASTA file, or its letters), even if it is not exactly equal in the first sequence\n");
	printf("\t-l\tminimum MEM size (default=automatic)\n");
	printf("\t-b\tsave the positions of the chosen common blocks in this file\n");
	printf("\t-h\tshow this help\n");
	printf("\t-v\tshow the version\n");
	printf("Examples:\n");
	printf("\t%s mammals.fasta\n",programName);
	printf("\t%s -s 1 -o rotated.fasta reference.fasta others.fasta\n",programName);
	printf("\t%s -s dnaA bacteria.fasta\n",programName);
	printf("Note:\n");
	printf("\tThe first sequence is used as the reference. The ones in the opposite strand are converted to their reverse complement.\n");
}

// Converts a position in the chosen strand (starting at 0) to a position in the original sequence (starting at 1)
static unsigned int GetOriginalPosition(Rotation *rotation, int seqId, unsigned int pos){
	return ( rotation->isReversed[seqId] ) ? ( allSequences[seqId]->size - pos ) : ( pos + 1 );
}

// Writes all the sequences starting at their new first positions
static void SaveRotatedSequences(Rotation *rotation, char *filename){
	FILE *file;
	Sequence *seq;
	unsigned int i, size;
	int s;
	printf("> Saving rotated sequences to <%s> ... ",filename);
	fflush(stdout);
	if( (file=fopen(filename,"w")) == NULL ) exitMessage("Cannot create the output file");
	for( s = 0 ; s < numSequences ; s++ ){
		seq = allSequences[s];
		LoadOriginalSequenceChars(seq);
		if( rotation->isReversed[s] ) ReverseComplementSequence(seq->chars,seq->size);
		RotateText(seq->chars,seq->size,rotation->newStarts[s]);
		fprintf(file,">%s%s\n",seq->name,(rotation->isReversed[s])?REVERSED_NAME:"");
		for( i = 0 ; i < seq->size ; i += FASTA_LINE_SIZE ){
			size = (seq->size-i);
			if( size > FASTA_LINE_SIZE ) size = FASTA_LINE_SIZE;
			fprintf(file,"%.*s\n",(int)size,(seq->chars+i));
		}
		FreeSequenceChars(seq);
	}
	if( ferror(file) | fclose(file) ) exitMessage("Cannot write to the output file");
	printf("OK\n");
}

// Writes the positions (starting at 1) in the original sequences of all the blocks of the chain
// NOTE: in the reversed sequences, the blocks go backwards from these positions
static void SaveBlocks(Rotation *rotation, char *filename){
	FILE *file;
	int b, s;
	printf("> Saving common blocks to <%s> ... ",filename);
	fflush(stdout);
	if( (file=fopen(filename,"w")) == NULL ) exitMessage("Cannot create the blocks file");
	fprintf(file,"#size");
	for( s = 0 ; s < numSequences ; s++ ) fprintf(file,"\t%s%s",allSequences[s]->name,(rotation->isReversed[s])?REVERSED_NAME:"");
	fputc('\n',file);
	for( b = 0 ; b < rotation->chainSize ; b++ ){
		fprintf(file,"%d",rotation->chain[b].size);
		for( s = 0 ; s < numSequences ; s++ ) fprintf(file,"\t%u",GetOriginalPosition(rotation,s,rotation->chain[b].positions[s]));
		fputc('\n',file);
	}
	if( ferror(file) | fclose(file) ) exitMessage("Cannot write to the blocks file");
	printf("OK\n");
}

static void AddGene(const char *name, const char *letters, unsigned int size){
	Gene *gene;
	genes = (Gene *)realloc(genes,(size_t)(numGenes+1)*sizeof(Gene));
	if( genes == NULL ) exitMessage("Not enough memory");
	gene = &(genes[(numGenes++)]);
	gene->name = (char *)malloc(strlen(name)+1);
	gene->letters = (char *)malloc((size_t)size+1);
	if( gene->name == NULL || gene->letters == NULL ) exitMessage("Not enough memory");
	strcpy(gene->name,name);
	memcpy(gene->letters,letters,size);
	gene->letters[size] = '\0';
	gene->size = size;
}

static void FreeGenes(){
	int i;
	for( i = 0 ; i < numGenes ; i++ ){
		free(genes[i].name);
		free(genes[i].letters);
	}
	free(genes);
	genes = NULL;
	numGenes = 0;
}

// Checks if both names are equal, but ignoring the differences between uppercase and lowercase letters
static int IsSameName(const char *first, const char *second){
	while( (*first) != '\0' && toupper((unsigned char)(*first)) == toupper((unsigned char)(*second)) ){
		first++;
		second++;
	}
	return ( (*first) == '\0' && (*second) == '\0' );
}

// Gets the gene from the option set by the user, that can be the name of an included gene, the name of a FASTA file or the letters of the gene
// NOTE: this must be called before loading the other sequences
static void LoadGenes(char *option){
	FILE *file;
	int i;
	for( i = 0 ; includedGenes[i].gene != NULL ; i++ )
		if( IsSameName(option,includedGenes[i].gene) )
			AddGene(includedGenes[i].description,includedGenes[i].letters,(unsigned int)strlen(includedGenes[i].letters));
	if( numGenes != 0 ) return;
	if( (file=fopen(option,"r")) != NULL ){
		fclose(file);
		if( LoadSequencesFromFile(option,0,0,0,0,NULL) == 0 ){
			printf("> ERROR: No valid sequences found in <%s>\n",option);
			exit(-1);
		}
		for( i = 0 ; i < numSequences ; i++ ){
			LoadOriginalSequenceChars(allSequences[i]); // with the ambiguity codes
			AddGene(allSequences[i]->name,allSequences[i]->chars,allSequences[i]->size);
		}
		DeleteAllSequences();
	} else {
		if( strlen(option) < MIN_GENE_SIZE || strspn(option,"ACGTURYSWKMBDHVNacgturyswkmbdhvn") != strlen(option) ){ // names like "CYTB" also have only valid letters
			printf("> ERROR: The start \"%.100s\" is not a position, nor an included gene (dnaA, COX1 or tRNA-Phe), nor an existing file,\n",option);
			printf("         nor a DNA sequence with at least %d letters\n",MIN_GENE_SIZE);
			exit(-1);
		}
		AddGene(option,option,(unsigned int)strlen(option));
	}
	for( i = 0 ; i < numGenes ; i++ ){
		if( genes[i].size >= MIN_GENE_SIZE ) continue;
		printf("> ERROR: The sequence of the start must have at least %d letters\n",MIN_GENE_SIZE);
		exit(-1);
	}
}

// Finds the gene in the first sequence, and returns its position in the strand where it was found
static unsigned int FindStartGene(int *isReversed, unsigned int *size){
	GeneLocation location;
	Sequence *seq;
	int best;
	seq = allSequences[0];
	printf("> Searching for the start in the first sequence ... ");
	fflush(stdout);
	LoadSequenceChars(seq);
	best = FindMostSimilarGene(seq->chars,seq->size,genes,numGenes,&location);
	FreeSequenceChars(seq);
	if( best == (-1) ){
		printf("\n> ERROR: The gene chosen as the start was not found in the first sequence\n");
		printf("         Try the same gene of a closer species, or use a sequence that has it as the first one\n");
		exit(-1);
	}
	if( location.numCopies > 1 ){
		printf("\n> ERROR: The gene chosen as the start exists more than once in the first sequence\n");
		printf("         Choose another gene that is not repeated, or a position of the first sequence\n");
		exit(-1);
	}
	printf("OK\n");
	printf(":: \"%.70s\" (%u bp) : at position %u%s, %.1lf%% similar\n",genes[best].name,genes[best].size,
		(location.isReversed)?(seq->size-location.pos):(location.pos+1),(location.isReversed)?" (opposite strand)":"",
		100.0-100.0*(double)(location.numDifferences)/(double)(genes[best].size));
	if( location.otherDifferences != (-1) ){
		printf("> WARNING: There is another place almost as similar to it (at position %u%s, %.1lf%% similar)\n",
			(location.isOtherReversed)?(seq->size-location.otherPos):(location.otherPos+1),(location.isOtherReversed)?" (opposite strand)":"",
			100.0-100.0*(double)(location.otherDifferences)/(double)(genes[best].size));
	}
	(*isReversed) = location.isReversed;
	(*size) = genes[best].size;
	return location.pos;
}

// Checks if a file that is going to be written is not one of the input files, because they are still needed
static void CheckOutputFile(char *filename, int argc, char *argv[]){
	int i;
	for( i = 1 ; i < argc ; i++ ){
		if( argv[i][0] == '-' ) i++; // skip the options and their values
		else if( IsSameFile(filename,argv[i]) ){
			printf("> ERROR: The output file <%s> is also an input file\n",filename);
			exit(-1);
		}
	}
}

int main(int argc, char *argv[]){
	int i, n, minMemSize, numFiles, outputArg, blocksArg, startArg, isStartReversed;
	unsigned long int startNumber;
	unsigned int start, startSize;
	char *outputFilename, *firstFilename;
	Rotation *rotation;
	for( i = 1 ; i < argc ; i++ ){
		if( strcmp(argv[i],"-v") == 0 || strcmp(argv[i],"-V") == 0 || strcmp(argv[i],"--version") == 0 ){
			printf("CSA-MEM v%s\n",VERSION);
			return 0;
		}
		if( strcmp(argv[i],"-h") == 0 || strcmp(argv[i],"-H") == 0 || strcmp(argv[i],"--help") == 0 ){
			PrintUsage("csa-mem");
			return 0;
		}
	}
	printf("[ CSA-MEM v%s ]\n\n",VERSION);
	minMemSize = 0;
	outputArg = 0;
	blocksArg = 0;
	startArg = 0;
	numFiles = 0;
	firstFilename = NULL;
	for( i = 1 ; i < argc ; i++ ){ // check all the arguments before starting
		if( argv[i][0] != '-' ){
			if( firstFilename == NULL ) firstFilename = argv[i];
			numFiles++;
			continue;
		}
		if( argv[i][1] == '\0' || argv[i][2] != '\0' || strchr("lLoObBsS",argv[i][1]) == NULL ){
			PrintUsage(argv[0]);
			printf("\n> ERROR: Unknown option \"%s\"\n",argv[i]);
			return (-1);
		}
		if( (i+1) == argc ){
			printf("> ERROR: No value for option \"%s\"\n",argv[i]);
			return (-1);
		}
		if( argv[i][1] == 'l' || argv[i][1] == 'L' ){
			minMemSize = atoi(argv[(i+1)]);
			if( minMemSize <= 0 ) exitMessage("Invalid minimum MEM size");
		} else if( argv[i][1] == 'o' || argv[i][1] == 'O' ) outputArg = (i+1);
		else if( argv[i][1] == 's' || argv[i][1] == 'S' ) startArg = (i+1);
		else blocksArg = (i+1);
		i++; // skip the value of the option
	}
	if( numFiles == 0 ){
		PrintUsage(argv[0]);
		return (-1);
	}
	if( outputArg ) outputFilename = argv[outputArg];
	else outputFilename = AppendToBasename(firstFilename,"-rotated.fasta");
	CheckOutputFile(outputFilename,argc,argv);
	if( startArg && IsSameFile(outputFilename,argv[startArg]) ) exitMessage("The output file and the file of the start cannot be the same");
	if( blocksArg ){
		if( startArg ) exitMessage("The common blocks (\"-b\") are not used when the start is already chosen (\"-s\")");
		CheckOutputFile(argv[blocksArg],argc,argv);
		if( strcmp(outputFilename,argv[blocksArg]) == 0 ) exitMessage("The output file and the blocks file cannot be the same");
	}
	startNumber = 0;
	if( startArg ){
		if( argv[startArg][0] != '\0' && strspn(argv[startArg],"0123456789") == strlen(argv[startArg]) ){
			startNumber = strtoul(argv[startArg],NULL,10);
			if( startNumber == 0 ) exitMessage("The first position of the sequences is 1");
		} else LoadGenes(argv[startArg]);
	}
	for( i = 1 ; i < argc ; i++ ){
		if( argv[i][0] == '-' ){
			i++;
			continue;
		}
		if( LoadSequencesFromFile(argv[i],0,0,0,0,NULL) == 0 ){
			printf("> ERROR: No valid sequences found in <%s>\n",argv[i]);
			exit(-1);
		}
	}
	if( numSequences < 2 ) exitMessage("At least two sequences are needed");
	if( startArg ){
		isStartReversed = 0;
		if( startNumber != 0 ){
			if( startNumber > (unsigned long int)(allSequences[0]->size) ){
				printf("> ERROR: The first sequence only has %u bp\n",allSequences[0]->size);
				exit(-1);
			}
			start = (unsigned int)(startNumber-1);
			startSize = NUM_START_LETTERS;
		} else start = FindStartGene(&isStartReversed,&startSize);
		rotation = FindChosenRotation(start,isStartReversed,startSize,genes,numGenes,minMemSize,1);
	} else {
		rotation = FindBestRotation(minMemSize,1);
		if( rotation == NULL ){
			printf("> ERROR: No blocks common to all the sequences were found\n");
			printf("         Check if all the sequences are really related, or try a smaller minimum MEM size (\"-l\")\n");
			exit(-1);
		}
		printf("> The chosen chain has %d block%s (%lld bp)%s\n",rotation->chainSize,(rotation->chainSize==1)?"":"s",rotation->chainBasePairs,(rotation->isClosedChain)?" all around the sequences":"");
	}
	printf("> New first position of each sequence:\n");
	for( i = 0 ; i < numSequences ; i++ ){
		printf("%10u\t%.60s",GetOriginalPosition(rotation,i,rotation->newStarts[i]),allSequences[i]->name);
		printf("%s%s\n",(rotation->isReversed[i])?" (-)":"",(rotation->isReliable[i])?"":" (?)");
	}
	if( rotation->numReversed != 0 ) printf("> NOTE: The sequences marked with (-) were in the opposite strand, and were converted to their reverse complement\n");
	if( rotation->numUnreliable != 0 ){
		if( startArg ){
			printf("> WARNING: The positions marked with (?) are less certain, because there the sequences are not similar to the first one\n");
			printf("           Check if these sequences are really related to it, or choose another start inside a more conserved region\n");
		} else {
			printf("> WARNING: The positions marked with (?) are less certain, because there is little similarity around them or they are inside repeats\n");
			printf("           Check if these sequences are really related to the others, or try another minimum MEM size (\"-l\")\n");
		}
	}
	SaveRotatedSequences(rotation,outputFilename);
	if( blocksArg ) SaveBlocks(rotation,argv[blocksArg]);
	if( !outputArg ) free(outputFilename);
	FreeRotation(rotation);
	FreeGenes();
	n = numSequences;
	DeleteAllSequences();
	printf("> Done! (%d sequences)\n",n);
	return 0;
}
