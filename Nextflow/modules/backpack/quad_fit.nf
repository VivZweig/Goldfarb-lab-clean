process QUAD_FIT {
    tag 'quad_fit'
    label 'quad_fit'

    publishDir "${params.outdir}/quad_fit", mode: 'symlink'

    input: 
    tuple path(raw_file), path(filtered_msp)

    output: 
    tuple path(raw_file), path("*.quad")

    script: 
    """
    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/modules/backpack/quad_fit.py ${filtered_msp} ${raw_file} .
    """
}