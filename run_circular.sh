#!/bin/bash
# Rotates circular sequences with CSA-MEM, so that all of them start at the same place, and then aligns them with MAFFT or ClustalW
#
# Usage:    ./run_circular.sh <fasta_file> (<options_of_csa-mem>)
# Examples: ./run_circular.sh datasets/Primates.txt
#           ./run_circular.sh datasets/Primates.txt -s COX1
#           ALIGNER=clustalw ./run_circular.sh datasets/Primates.txt
#
# It creates two files in the folder of the first one, with the same name but ending in "-rotated.fasta" and "-aligned.fasta"

fail(){
	echo "ERROR: $1" >&2
	exit 1
}

# Returns the first of these programs that is installed
find_program(){
	for name in "$@"; do
		command -v "$name" && return
	done
	return 1
}

if [ $# -eq 0 ] || [ "$1" == "-h" ] || [ "$1" == "--help" ]; then
	sed -n '2,/^$/s/^# \{0,1\}//p' "$0"
	exit 1
fi
input="$1"
shift
[ -f "$input" ] || fail "The file \"$input\" does not exist"
name="$(basename "$input")"
output="$(dirname "$input")/${name%.*}"

csamem="$(dirname "$0")/csa-mem"
[ -x "$csamem" ] || csamem="$(find_program csa-mem)" || fail "csa-mem was not found (compile it with: make)"

case "${ALIGNER:-mafft}" in
	mafft) aligner="$(find_program mafft)" || fail "MAFFT was not found (see https://mafft.cbrc.jp/alignment/software/)" ;;
	clustalw) aligner="$(find_program clustalw2 clustalw)" || fail "ClustalW was not found (see https://bioconda.github.io/recipes/clustalw/README.html)" ;;
	*) fail "Unknown program \"$ALIGNER\" (use ALIGNER=mafft or ALIGNER=clustalw)" ;;
esac

"$csamem" "$@" -o "$output-rotated.fasta" "$input" || exit 1

echo "> Aligning the rotated sequences with $aligner ..."
if [ "${ALIGNER:-mafft}" == "mafft" ]; then
	"$aligner" --auto --quiet "$output-rotated.fasta" > "$output-aligned.fasta" || fail "MAFFT did not finish"
else
	"$aligner" -INFILE="$output-rotated.fasta" -ALIGN -TYPE=DNA -OUTPUT=FASTA -OUTFILE="$output-aligned.fasta" > /dev/null || fail "ClustalW did not finish"
fi
echo "> The alignment was saved to <$output-aligned.fasta>"
