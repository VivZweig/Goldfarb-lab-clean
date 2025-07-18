process TRAIN_TEST_VAL_LIST {
    tag 'split_indiv'
    label 'split_indiv'

    publishDir "${params.outdir}/train_test_val", mode: 'symlink'

    input: 
    path updated_NCE

    output: 
    tuple path(updated_NCE), path('pep.*.msp'), emit: split_data

    script: 
    def train_ratio = params.train_ratio ?: "auto"
    def val_ratio = params.val_ratio ?: "auto"
    def test_ratio = params.test_ratio ?: "auto"
    """
    # Extract peptides
    grep '^Name:' '${updated_NCE}' | cut -d' ' -f2 | cut -d'/' -f1 > all_peptides.txt
    
    # Calculate split sizes using awk for floating point math
    total=\$(wc -l < all_peptides.txt)
    train_end=\$(awk "BEGIN {print int(\$total * ${params.train_ratio})}")
    val_size=\$(awk "BEGIN {print int(\$total * ${params.val_ratio})}")
    
    # Shuffle with seed 42 and split
    RANDOM=42; shuf all_peptides.txt > shuffled_peptides.txt
    
    # Create train set
    head -n \$train_end shuffled_peptides.txt > pep.train2.msp
    
    # Create val set  
    tail -n +\$((\$train_end + 1)) shuffled_peptides.txt | head -n \$val_size > pep.val2.msp
    
    # Create test set (remainder)
    tail -n +\$((\$train_end + \$val_size + 1)) shuffled_peptides.txt > pep.test2.msp
    
    # Clean up
    rm all_peptides.txt shuffled_peptides.txt
    """
}