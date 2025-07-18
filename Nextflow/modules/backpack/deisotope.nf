
process DEISOTOPE {
    tag 'deisotope'
    label 'deisotope'

    publishDir "${params.outdir}/deisotoped", mode: 'symlink'

    input: 
    tuple path(raw_file), path(filtered_msp)

    output: 
    tuple path(raw_file), path("*.deisotoped"), path(filtered_msp)

    script: 
    """
    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/modules/backpack/deisotope.py ${filtered_msp} ${filtered_msp.baseName}.deisotoped
    """
}