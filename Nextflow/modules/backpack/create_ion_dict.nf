process CREATE_ION_DICT {
    tag 'create_ion_dict'
    publishDir "${params.outdir}/ion_dict"

    script:
    """
    python3 ${projectDir}/create_ion_dict.py
    """
}