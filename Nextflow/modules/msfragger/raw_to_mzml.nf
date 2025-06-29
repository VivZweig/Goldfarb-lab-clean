process RAW_TO_MZML {
    tag "raw_to_mzml"
    label 'raw_convert'

    publishDir "${params.outdir}/mzml", mode: 'symlink'

    input: 
    tuple val(sample_id), path(input_file)

    output:
    tuple val(sample_id), path("*.mzML"), path(input_file), emit: converted_files

    script:
    """
    # Quick container check
    echo "Hostname: \$(hostname)"
    echo "Converting: ${input_file}"
    
    # Convert RAW to mzML
    ThermoRawFileParser.sh -i=${input_file} -o=./ -f=2
    
    # Check if output was created
    if [ ! -f *.mzML ]; then
        echo "ERROR: No mzML file created"
        exit 1
    fi
    
    echo "Success: \$(ls *.mzML)"
    """
}
