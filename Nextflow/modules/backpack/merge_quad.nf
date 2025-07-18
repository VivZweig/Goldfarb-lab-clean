process MERGE_QUAD {
    publishDir "${params.outdir}/merged_results", mode: 'copy'
    
    input:
    path quad_files
    
    output:
    path "quad_25.tsv"
    path "quad_models.tsv", optional: true
    path "quad.pdf", optional: true
    
    script:
    """
    # Set matplotlib backend before running Python
    export MPLBACKEND=Agg 

    # Create header for merged file
    echo -e "date\\tmz\\tz\\tcal\\toffset\\tratio" > quad_25.tsv
    
    # Only concatenate files that end with .quad (filter out .raw files)
    for file in ${quad_files.join(' ')}; do
        if [[ "\$file" == *.quad ]]; then
            cat "\$file" >> quad_25.tsv
        fi
    done
    
    # Run consolidation script
    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/modules/backpack/merge_quad.py \\
        quad_25.tsv \\
        ./
    """
}