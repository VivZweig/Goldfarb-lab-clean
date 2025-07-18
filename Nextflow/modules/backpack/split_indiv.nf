process SPLIT_INDIV {
    tag 'split_indiv'
    label 'split_indiv'

    publishDir "${params.outdir}/split", mode: 'symlink'

    input: 
    tuple path(updated_NCE_msp), path(peptide_lists)

    output: 
    path '*.msp', emit: split_msp 

    script: 
    """
    python3 ${projectDir}/modules/backpack/split_indiv.py ./ ${updated_NCE_msp} ./ ${task.index}
    """
}