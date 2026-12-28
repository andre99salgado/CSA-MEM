/* ================================================================= *
 *  genes.h : Genes that can be chosen by their names (CSA-MEM)      *
 *                                                                   *
 *  CSA-MEM: Enhancing Circular DNA Multiple Alignment through Text  *
 *           Indexing Algorithms                                     *
 *                                                                   *
 *  This file is subject to the terms and conditions defined in the  *
 *  file 'LICENSE', which is part of this source code package.       *
 * ================================================================= */

// One version of a gene where circular sequences usually start
typedef struct _IncludedGene {
	const char *gene; // name used to choose it
	const char *description; // species and place where this version came from
	const char *letters;
} IncludedGene;

extern const IncludedGene includedGenes[]; // the last one is empty
