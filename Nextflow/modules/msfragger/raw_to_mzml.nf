/*process RAW_TO_MZML {
    tag "raw_to_mzml"
    label 'raw_convert'

    publishDir "${params.outdir}/mzml", mode: 'copy'

    input: 
    path input_file

    output:
    path "*.mzML", emit: converted_files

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

*/ 

process RAW_TO_MZML {
    tag "raw_to_mzml"
    label 'raw_convert'

    publishDir "${params.outdir}/mzml", mode: 'copy'

    input: 
    path raw_file  

    output:
    tuple path(raw_file), path("*.mzML") 

    script:
    """
    echo "Hostname: \$(hostname)"
    echo "Converting: ${raw_file}"
    
    # Convert RAW to mzML
    ThermoRawFileParser.sh -i=${raw_file} -o=./ -f=2
    
    # Check if output was created
    if [ ! -f *.mzML ]; then
        echo "ERROR: No mzML file created"
        echo "Final directory contents:"
        ls -la
        exit 1
    fi
    
    echo "Success: \$(ls *.mzML)"
    """
}

