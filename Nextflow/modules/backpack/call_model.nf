
process RUN_TRITON {
    tag "triton"
    publishDir "${params.outdir}/triton", mode: 'copy'
    
    input:
    // tuple val(sample_id), val(peptides), val(charges)
    tuple path(raw_file), path(deisotoped_msp), path(filtered_msp)  
    
    output:
    tuple path("batch*input.json"), path("*_response.json"), path("triton_server.log"), path(deisotoped_msp)

    script:
    """
    # Set LSF Docker environment variables (from your original setup)
    export LSF_DOCKER_PORTS='8000-8002'
    export LSF_DOCKER_SHM_SIZE=8g
    
    # Create output directory in work space
    OUTPUT_DIR="\$NXF_TASK_WORKDIR"
    
    # CRITICAL: Change to directory where model files are located
    cd /storage1/fs1/d.goldfarb/Active/Projects/AltimeterTriton
    
    echo "Processing MSP file: ${deisotoped_msp}" | tee "\$OUTPUT_DIR/triton_server.log"
    
    # Start Triton server in background
    echo "Starting Triton server..." | tee -a "\$OUTPUT_DIR/triton_server.log"
    /opt/tritonserver/bin/tritonserver --model-repository=model_repository/altimeter >> "\$OUTPUT_DIR/triton_server.log" 2>&1 &
    SERVER_PID=\$!
    
    echo "Triton server PID: \$SERVER_PID" | tee -a "\$OUTPUT_DIR/triton_server.log"
    
    # Wait for server to be ready
    echo "Waiting for server to be ready..." | tee -a "\$OUTPUT_DIR/triton_server.log"
    for i in {1..60}; do
        if curl -s localhost:8000/v2/health/ready >/dev/null 2>&1; then
            echo "Server ready!" | tee -a "\$OUTPUT_DIR/triton_server.log"
            break
        fi
        echo "Attempt \$i/60..." | tee -a "\$OUTPUT_DIR/triton_server.log"
        sleep 5
    done
    
    # Parse MSP file using Python script with batching
    echo "Parsing MSP file and creating batches..." | tee -a "\$OUTPUT_DIR/triton_server.log"
    python3 ${projectDir}/modules/backpack/parse_msp.py \$OUTPUT_DIR/${deisotoped_msp} \$OUTPUT_DIR 1000
    
    # Process each batch file
    echo "Processing batch files..." | tee -a "\$OUTPUT_DIR/triton_server.log"
    
    for batch_file in \$OUTPUT_DIR/batch_*_input.json; do
        if [ -f "\$batch_file" ]; then
            batch_name=\$(basename "\$batch_file" .json)
            echo "Processing \$batch_name..." | tee -a "\$OUTPUT_DIR/triton_server.log"
            
            # Read the batch file and extract the JSON payload
            BATCH_JSON=\$(cat "\$batch_file")
            
            # Make curl request with the entire batch
            echo "Making batch inference request for \$batch_name..." | tee -a "\$OUTPUT_DIR/triton_server.log"
            curl "localhost:8000/v2/models/Altimeter_2024_splines/infer" \
                -H "Content-Type: application/json" \
                -d "\$BATCH_JSON" \
                > "\$OUTPUT_DIR/\${batch_name}_response.json"
            
            echo "  Saved: \${batch_name}_response.json" | tee -a "\$OUTPUT_DIR/triton_server.log"
        fi
    done
    
    echo "Batch processing completed" | tee -a "\$OUTPUT_DIR/triton_server.log"
    
    # Stop the server
    kill \$SERVER_PID 2>/dev/null || true
    echo "Server stopped" | tee -a "\$OUTPUT_DIR/triton_server.log"
    """
}
