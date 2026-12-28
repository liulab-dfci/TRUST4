#!/bin/bash

# Check the CIGAR, sequence_alignment and germline_alignment columns for assemblies 
# where the V gene overlaps the D or J gene, or where a gene has an indel. 
./annotator -f human_IMGT+C.fa -a example/airr_align_test.fa --fasta --airrAlignment -o airr_test > airr_test_annot.fa

if [ ! -e "airr_test_airr_align.tsv" ]; then
	echo "Failed to run annotator. Please check whether TRUST4 is compiled with command 'make'."
	exit 1
fi

if ! diff airr_test_airr_align.tsv example/airr_align_test.tsv ; then
	echo "AIRR alignments do not match the expected results."
	exit 1
fi

rm airr_test_*

echo "AIRR alignments are correct."
