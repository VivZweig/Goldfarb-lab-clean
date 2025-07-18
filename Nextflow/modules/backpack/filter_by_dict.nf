process FILTER_BY_DICT {
    tag 'filter_by_dict'
    label 'filter_by_dict'
    
    publishDir  "${params.outdir}/filter_by_dict", mode: 'symlink'

    input:
    tuple path(raw_file), path(msp_file)
    
    output:
    tuple path(raw_file), path("*.filtered.msp") 
    
    script:
    def dict_file = params.dict_file ?: "auto"
    def module_path = params.msp_path ?: "auto"  
    """
    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/modules/backpack/filter_by_dict.py ${dict_file} ${msp_file} ${msp_file.baseName}.filtered.msp
    """
}