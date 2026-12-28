#!/usr/bin/env python3
"""
Creates the file src/genes.c with the genes of this folder, so that the program can find them by their names even if this folder does not
exist in the computer. It is only needed after changing the FASTA files:

    python3 genes/update_genes.py
    make
"""

import os

FOLDER = os.path.dirname(os.path.abspath(__file__))
OUTPUT = os.path.join(FOLDER, '..', 'src', 'genes.c')
GENES = ['dnaA', 'COX1', 'tRNA-Phe']  # the name of each gene is also the name of its file

HEADER = '''/* ================================================================= *
 *  genes.c : Genes that can be chosen by their names (CSA-MEM)      *
 *                                                                   *
 *  CSA-MEM: Enhancing Circular DNA Multiple Alignment through Text  *
 *           Indexing Algorithms                                     *
 *                                                                   *
 *  This file is subject to the terms and conditions defined in the  *
 *  file 'LICENSE', which is part of this source code package.       *
 * ================================================================= */

// NOTE: this file was created by genes/update_genes.py from the FASTA files of that folder, do not change it here

#include <stddef.h>
#include "genes.h"

const IncludedGene includedGenes[] = {
'''


def main():
    with open(OUTPUT, 'w') as output:
        output.write(HEADER)
        for gene in GENES:
            with open(os.path.join(FOLDER, gene + '.fasta')) as file:
                records = file.read().split('>')[1:]
            for record in records:
                name, *lines = record.split('\n')
                lines = [line.strip().upper() for line in lines if line.strip()]
                output.write('\t{"%s","%s",\n' % (gene, name.strip()))
                output.write('\n'.join('\t\t"%s"' % line for line in lines) + '},\n')
            print('%s: %d versions' % (gene, len(records)))
        output.write('\t{NULL,NULL,NULL}\n};\n')


if __name__ == '__main__':
    main()
