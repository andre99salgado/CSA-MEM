typedef struct Sequence {
	unsigned int size;
	char *name;
	char *chars;
	//int rotation;
	int order; // number of the sequence inside its file
	char strand;
	unsigned char fileid;
	fpos_t sourcefilepos;
	//char *sourcefilename;
	//FILE *sourcefile;
} Sequence;

extern int numSequences;
extern Sequence **allSequences;

int LoadSequencesFromFile(char *inputfilename, int loadchars, int mergeseqs, int acgtonly, unsigned int minlength, char *seqnamestring);
void DeleteAllSequences();
void LoadSequenceChars(Sequence *seq);
void LoadOriginalSequenceChars(Sequence *seq);
void FreeSequenceChars(Sequence *seq);
int GetSeqIdFromSeqName(char *seqname);
int GetSeqIdFromMergedSeqsPos(unsigned int *pos);
unsigned int GetMergedSeqSize(int seqid);
/*
char CharAt(int pos, int seqid);
char GetNextChar(int seqid);
int GetNextCharCode(int seqid);
*/
void SortSequences(int *seqsizes, int *sortedseqs, int numseqs);
void ReverseComplementSequence(char *text, unsigned int textsize);
