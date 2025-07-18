process SUBMIT_TRAINING {
    tag 'submit_training'
    label 'submit_training'

    publishDir "${params.outdir}/training_job", mode: 'symlink'

    input: 
    path aidata 

    output: 
    path './'

    script: 
    """
    #python3 ${projectDir}/modules/backpack/train.py /storage1/fs1/d.goldfarb/Active/Projects/Backpack/config/train/data1.yaml
    python3 ${projectDir}/modules/backpack/train.py ${projectDir}/modules/backpack/config/data.yaml
    """
}