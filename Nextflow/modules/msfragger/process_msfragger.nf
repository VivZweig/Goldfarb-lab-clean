process PROCESS_MSFRAGGER {
    tag 'filter_msfragger'
    label 'filter_msfragger'

    container 'fcyucn/fragpipe:22.0'
    publishDir "${params.outdir}/filtered_data/", mode: 'symlink'

    input: 
    tuple val(sample_id), path(parsed_file), path(raw_file)

    output: 
    tuple val(sample_id), path("*.filtered_data.csv"), path(raw_file), emit: filtered_results

    script: 
    def output_file = "${sample_id}.filtered_data.csv"
    
    """
    echo "Starting MSFragger data processing..."
    echo "Sample ID: ${sample_id}"
    echo "Input parsed file: ${parsed_file}"
    echo "Original raw file: ${raw_file}"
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