process REISOTOPE {
    tag  'reisotope'
    label 'reisotope'

    publishDir "${params.outdir}/reisotope", mode: 'symlink'

    input: 
    tuple path(raw_file), path(deisotoped_msp), path(filtered_msp) 

    output: 
    path "*.tsv"

    script: 
    """
    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/modules/backpack/reisotope.py ${filtered_msp} ${deisotoped_msp} .
    """
}