process UPDATE_NCE {
    tag "update_NCEs"
    label 'update_NCEs'

    publishDir "${params.outdir}/updated_NCEs", mode: 'symlink'

    input: 
    tuple path(nce_align_tsv), path(deisotoped_msp)  

    output: 
    path("*.msp"), emit: updated_nce

    script: 
    """
    cat ${deisotoped_msp}

    python3 ${projectDir}/modules/backpack/update_nce.py ${nce_align_tsv} ${deisotoped_msp} ./
    """
}