process PROCESS_MSFRAGGER {
    tag 'process_msfragger'
    label 'process_msfragger'

    container 'fcyucn/fragpipe:22.0'
    publishDir "${params.outdir}/processed_data/", mode: 'symlink'

    input: 
    tuple path(raw_file), path(parsed_file)

    output: 
    tuple path(raw_file), path("*.processed_data.csv")

    script: 
    def output_file = "${parsed_file.simpleName}.processed_data.csv"
    
    """
    echo "Starting MSFragger data processing..."
    echo "Input parsed file: ${parsed_file}"
    echo "Output will be: ${output_file}"
    
    # Check input file
    ls -la ${parsed_file}
    echo "Input file size: \$(wc -l < ${parsed_file}) lines"
    
    echo "Running processing script..."
    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/modules/process_msfragger.py --input-file ${parsed_file} --output-file ${output_file}
    
    echo "Processing completed"
    echo "Output file:"
    ls -la ${output_file}
    echo "Output file size: \$(wc -l < ${output_file}) lines"
    
    # Verify the output file was created
    if [ ! -f "${output_file}" ]; then
        echo "ERROR: Output file ${output_file} was not created!"
        exit 1
    fi
    """
}