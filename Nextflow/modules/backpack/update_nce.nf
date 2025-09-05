process UPDATE_NCE {
    tag "update_NCEs"
    label 'update_NCEs'

    publishDir "${params.outdir}/updated_NCEs", mode: 'symlink'

    input: 
    tuple path(align_tsv), path(debug_csv), path(deisotoped_msp)

    output: 
    path("*.msp")

    script: 
    """
    cat ${deisotoped_msp}

    python3 ${projectDir}/modules/backpack/update_nce.py ${align_tsv} ${deisotoped_msp} ./
    """
}