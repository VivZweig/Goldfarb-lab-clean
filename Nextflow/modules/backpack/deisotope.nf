process DEISOTOPE {
    tag 'deisotope'
    label 'deisotope'

    publishDir "${params.outdir}/deisotoped", mode: 'symlink'

    input: 
    tuple path(raw_file), path(converted_msp), path(reannotated_msp) 

    output: 
    tuple path(raw_file), path("*.deisotoped"), path("*.msp")

    script: 
    def base_name = raw_file.baseName
    """
    # Check if reannotated MSP file exists and copy the appropriate one
    if [ -f "${base_name}_reannotated.msp" ]; then
        echo "Using reannotated MSP file: ${base_name}_reannotated.msp"
        cp "${base_name}_reannotated.msp" "${base_name}_annotated.msp"
        INPUT_MSP="${base_name}_reannotated.msp"
    else
        echo "Using original annotated MSP file: ${converted_msp}"
        cp "${converted_msp}" "${base_name}_annotated.msp"
        INPUT_MSP="${converted_msp}"
    fi

    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/modules/backpack/convert_msp_modifications.py "\$INPUT_MSP" --in-place
    
    # Run deisotope on the selected file
    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/modules/backpack/deisotope.py "\$INPUT_MSP" "${base_name}.deisotoped"
    """
}