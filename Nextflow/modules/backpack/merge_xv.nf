process MERGE_XV {
    tag 'merge_xv'
    label 'merge_xv'

    publishDir "${params.outdir}/final_xvt", mode: 'symlink'

    input: 
    path xvt_msp

    output: 
    path "*.msp", emit: train_test_val

    script: 
    """
    cat pep.*test.msp > test.msp
    cat pep.*val.msp > val.msp
    cat pep.*train.msp > train.msp
    """
}