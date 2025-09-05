#!/bin/bash

#cat file1 file2 file3 > /path/to/merged/file" or "cat *.fasta > /path/to/merged/file

fasta1="/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/2025-07-21-decoys-reviewed-contam-UP000005640.fas"
fasta2="/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/PXD000138_phosphorylation_raw/009606_IPI_v3_72_with_P_Lib_062111.fasta"



cat "/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/sequences.fasta" "/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/PXD000138_phosphorylation_raw/009606_IPI_v3_72_with_P_Lib_062111.fasta" > PTM_phospho.fasta 

