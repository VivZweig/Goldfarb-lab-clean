#!/usr/bin/env python3
"""
Simple MSP File Parser with Batching Support - FIXED
Extracts peptide sequences and charges from MSP files
Deduplicates based on peptide sequence, charge, and modifications
Creates batched JSON files for Triton inference
Only includes peptides with no modifications or supported modifications (UNIMOD:4 and UNIMOD:35)
"""

import re
import sys
import json
import os
import math

def convert_modifications_to_unimod(peptide, mod_part):
    """
    Convert peptide modifications from mass shift format to UNIMOD format
    Only processes supported modifications (UNIMOD:4 and UNIMOD:35)
    Returns None if peptide has unsupported modifications
    """
    if not mod_part:
        return peptide
    
    # ONLY SUPPORTED MODIFICATIONS for Altimeter model
    supported_mod_mapping = {
        '+57.0214': 'UNIMOD:4',    # Carbamidomethyl (C) - SUPPORTED
        '+57.021': 'UNIMOD:4',     # Carbamidomethyl (C) - SUPPORTED
        '+57.02': 'UNIMOD:4',      # Carbamidomethyl (C) - SUPPORTED
        '+57': 'UNIMOD:4',         # Carbamidomethyl (C) - SUPPORTED
        '+15.9949': 'UNIMOD:35',   # Oxidation (M) - SUPPORTED
        '+15.995': 'UNIMOD:35',    # Oxidation (M) - SUPPORTED
        '+15.99': 'UNIMOD:35',     # Oxidation (M) - SUPPORTED
        '+16': 'UNIMOD:35',        # Oxidation (M) - SUPPORTED
    }
    
    #print("DEBUG convert_modifications: peptide={}, mod_part={}".format(peptide, mod_part), file=sys.stderr)
    
    # Remove leading digits and underscores
    clean_mod_part = re.sub(r'^\d+_?', '', mod_part)
    #print("DEBUG: Cleaned mod_part: {}".format(clean_mod_part), file=sys.stderr)
    
    # Extract individual modifications
    supported_modifications = []
    
    # FIXED: Updated regex to handle N-term (+), C-term (-), and regular residues
    # Pattern now matches: (position, residue_or_terminus, modification)
    # Examples: (7,Y,+15.99), (0,+,Phospho), (10,-,Amidated)
    mod_pattern = r'\((\d+),([A-Z+\-]),([^)]+)\)'
    matches = re.findall(mod_pattern, clean_mod_part)
    
    #print("DEBUG: Found {} total modifications: {}".format(len(matches), matches), file=sys.stderr)
    
    # Process each modification
    for position, residue_or_terminus, modification in matches:
        pos = int(position)
        
        #print("DEBUG: Checking mod: {} at position {} on {}".format(modification, position, residue_or_terminus), file=sys.stderr)
        
        # FIXED: Check for terminal modifications and reject them
        if residue_or_terminus in ['+', '-']:
            print("Error: Peptide {} has terminal modification {} at position {} - terminal modifications not supported".format(
                peptide, modification, position), file=sys.stderr)
            return None
        
        # Check if this is a supported modification
        if modification in supported_mod_mapping:
            unimod_id = supported_mod_mapping[modification]
            supported_modifications.append((pos, residue_or_terminus, unimod_id))
            print("SUPPORTED: Converting {}{}[{}] -> {}{}[{}]".format(
                residue_or_terminus, pos, modification, residue_or_terminus, pos, unimod_id), file=sys.stderr)
        else:
            # Unsupported modification found - reject the entire peptide
            print("Error: Peptide {} has unsupported modification {} on {} at position {} - peptide will be excluded".format(
                peptide, modification, residue_or_terminus, position), file=sys.stderr)
            return None
    
    # FIXED: Check if ANY modifications were found when mod_part indicates modifications
    # mod_part can be:
    # - Empty string or None: no modifications
    # - Just a number (like "0", "1"): no modifications (just indicates position in some naming schemes)
    # - Contains parentheses: actual modifications
    if mod_part and '(' in mod_part and not matches:
        # mod_part contains parentheses (indicating modifications) but no modifications were parsed
        # This means there are modifications in an unrecognized format
        print("Error: Peptide {} has modifications in unrecognized format: {} - peptide will be excluded".format(
            peptide, mod_part), file=sys.stderr)
        return None
    
    # Apply supported modifications to peptide sequence
    if supported_modifications:
        print("INFO: Applying {} supported modifications".format(len(supported_modifications)), file=sys.stderr)
        
        # Sort modifications by position (descending to avoid index shifts)
        supported_modifications.sort(key=lambda x: x[0], reverse=True)
        
        peptide_list = list(peptide)
        for pos, residue, mod in supported_modifications:
            # FIXED: Improved position mapping
            # Position should be 1-indexed in the modification, convert to 0-indexed for peptide
            peptide_pos = pos - 1
            
            if 0 <= peptide_pos < len(peptide) and peptide[peptide_pos] == residue:
                peptide_list[peptide_pos] = "{}[{}]".format(residue, mod)
                print("Applied modification: {} at position {} (0-indexed: {}) -> {}".format(
                    residue, pos, peptide_pos, peptide_list[peptide_pos]), file=sys.stderr)
            else:
                print("WARNING: Modification position mismatch - expected {} at position {} but found {} in peptide {}".format(
                    residue, pos, peptide[peptide_pos] if 0 <= peptide_pos < len(peptide) else "OUT_OF_RANGE", peptide), file=sys.stderr)
                # This is a mismatch, reject the peptide
                return None
        
        result = ''.join(peptide_list)
        #print("DEBUG: Final peptide with supported modifications: {}".format(result), file=sys.stderr)
        return result
    else:
        #print("DEBUG: No modifications found, returning unmodified peptide: {}".format(peptide), file=sys.stderr)
        return peptide

def parse_msp_file(filename):
    """Parse MSP file and extract peptide information"""
    entries = []
    seen_combinations = set()  # Track unique peptide+charge+modification combinations
    rejected_count = 0
    
    with open(filename, 'r') as f:
        content = f.read()
    
    # Split by entries (each starts with "Name:")
    msp_entries = re.split(r'(?=Name:)', content)
    
    for entry in msp_entries:
        if not entry.strip():
            continue
            
        # Extract Name line
        name_match = re.search(r'Name:\s*(.+)', entry)
        if not name_match:
            continue
            
        name = name_match.group(1).strip()
        
        # Parse the name: PEPTIDE/CHARGE_modifications_NCE_info
        # Example: ALLSLPTYK/2_1(7,Y,Phospho)_NCE40.00_100.0-1100.0_0.0024478
        name_parts = name.split('/')
        if len(name_parts) < 2:
            print("Warning: Could not parse name format: {}".format(name), file=sys.stderr)
            continue
            
        peptide = name_parts[0]
        charge_and_mods = name_parts[1]
        
        # Split by underscore to get charge and modification parts
        parts = charge_and_mods.split('_')
        charge_str = parts[0]
        
        try:
            charge = int(charge_str)
        except ValueError:
            print("Warning: Could not parse charge from: {}".format(charge_str), file=sys.stderr)
            continue
        
        # Extract modification information (everything before NCE)
        # Find the NCE part and take everything before it
        nce_match = re.search(r'_NCE\d+', charge_and_mods)
        if nce_match:
            mod_part = charge_and_mods[:nce_match.start()]
        else:
            mod_part = charge_and_mods
        
        # Remove the charge part from the beginning
        mod_part = mod_part[len(charge_str):].lstrip('_')
        
        # Create a unique key for deduplication
        unique_key = "{}_{}_{}_".format(peptide, charge, mod_part)
        
        if unique_key in seen_combinations:
            print("Skipping duplicate: {}".format(unique_key), file=sys.stderr)
            continue
        
        seen_combinations.add(unique_key)
        
        # Convert peptide modifications to UNIMOD format (only supported ones)
        # Returns None if peptide has unsupported modifications
        processed_peptide = convert_modifications_to_unimod(peptide, mod_part)
        
        if processed_peptide is None:
            # Peptide has unsupported modifications, exclude it
            rejected_count += 1
            print("EXCLUDED: Peptide {} rejected due to unsupported modifications".format(unique_key), file=sys.stderr)
            continue
        
        # Debug output to see what's happening
        #if mod_part:
            #print("DEBUG: Original peptide: {}".format(peptide), file=sys.stderr)
            #print("DEBUG: Modifications: {}".format(mod_part), file=sys.stderr)
            #print("DEBUG: Processed peptide: {}".format(processed_peptide), file=sys.stderr)
            #print("DEBUG: ---", file=sys.stderr)
        
        # Create clean sample_id from peptide, charge, and modifications only
        sample_id = re.sub(r'[^a-zA-Z0-9_-]', '_', unique_key)
        
        entries.append({
            'sample_id': sample_id,
            'peptide': processed_peptide,  # Use processed peptide with only supported UNIMOD modifications
            'original_peptide': peptide,   # Keep original for reference
            'charge': charge,
            'modifications': mod_part if mod_part else None,
            'original_name': name,
            'unique_key': unique_key
        })
    
    print("INFO: Processed {} entries, accepted {} entries, rejected {} entries with unsupported modifications".format(
        len(seen_combinations), len(entries), rejected_count), file=sys.stderr)
    
    return entries

def create_batch_json(entries, batch_id):
    """Create a JSON payload for a batch of entries"""
    peptides = [entry['peptide'] for entry in entries]
    charges = [entry['charge'] for entry in entries]
    sample_ids = [entry['sample_id'] for entry in entries]
    
    # Create the batch request JSON
    batch_request = {
        "id": "batch_{}".format(batch_id),
        "inputs": [
            {
                "name": "peptide_sequences",
                "shape": [len(entries), 1],
                "datatype": "BYTES",
                "data": peptides
            },
            {
                "name": "precursor_charges", 
                "shape": [len(entries), 1],
                "datatype": "INT32",
                "data": charges
            }
        ],
        "metadata": {
            "sample_ids": sample_ids,
            "batch_size": len(entries),
            "original_names": [entry['original_name'] for entry in entries],
            "original_peptides": [entry['original_peptide'] for entry in entries]
        }
    }
    
    # Convert to JSON string and validate
    try:
        json_str = json.dumps(batch_request)
        # Test parse to make sure it's valid
        json.loads(json_str)
        #print("DEBUG: Successfully created valid JSON for batch {}".format(batch_id), file=sys.stderr)
    except (TypeError, ValueError) as e:
        print("ERROR: Invalid JSON created for batch {}: {}".format(batch_id, e), file=sys.stderr)
        return None
    
    return json_str

def create_batches(entries, output_dir, batch_size=1000):
    """Create batch files for processing"""
    total_entries = len(entries)
    num_batches = int(math.ceil(float(total_entries) / batch_size))
    
    print("Creating {} batches of size {} for {} entries".format(num_batches, batch_size, total_entries), file=sys.stderr)
    
    batch_files = []
    
    for i in range(num_batches):
        start_idx = i * batch_size
        end_idx = min((i + 1) * batch_size, total_entries)
        batch_entries = entries[start_idx:end_idx]
        
        batch_json = create_batch_json(batch_entries, i + 1)
        
        if batch_json is None:
            print("ERROR: Failed to create JSON for batch {}".format(i + 1), file=sys.stderr)
            continue
        
        # Write batch file
        batch_filename = os.path.join(output_dir, "batch_{:03d}_input.json".format(i + 1))
        try:
            with open(batch_filename, 'w') as f:
                f.write(batch_json)
            
            batch_files.append(batch_filename)
            print("Created batch {}/{}: {} entries -> {}".format(i+1, num_batches, len(batch_entries), batch_filename), file=sys.stderr)
        except IOError as e:
            print("ERROR: Failed to write batch file {}: {}".format(batch_filename, e), file=sys.stderr)
    
    return batch_files

def main():
    if len(sys.argv) < 3:
        print("Usage: python3 parse_msp.py <msp_file> <output_dir> [batch_size]", file=sys.stderr)
        print("  msp_file: Path to the MSP file to parse", file=sys.stderr)
        print("  output_dir: Directory to write batch files", file=sys.stderr)
        print("  batch_size: Number of entries per batch (default: 1000)", file=sys.stderr)
        sys.exit(1)
    
    msp_file = sys.argv[1]
    output_dir = sys.argv[2]
    batch_size = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
    
    try:
        # Parse MSP file
        entries = parse_msp_file(msp_file)
        print("Found {} unique entries in MSP file (after filtering unsupported modifications)".format(len(entries)), file=sys.stderr)
        
        if not entries:
            print("No entries found in MSP file", file=sys.stderr)
            sys.exit(1)
        
        # Create output directory if it doesn't exist
        try:
            if not os.path.exists(output_dir):
                os.makedirs(output_dir)
        except OSError as e:
            print("ERROR: Could not create output directory {}: {}".format(output_dir, e), file=sys.stderr)
            sys.exit(1)
        
        # Create batches
        batch_files = create_batches(entries, output_dir, batch_size)
        
        print("Successfully created {} batch files".format(len(batch_files)), file=sys.stderr)
        
        # Also output a summary JSON for reference
        summary = {
            "total_entries": len(entries),
            "batch_size": batch_size,
            "num_batches": len(batch_files),
            "batch_files": [os.path.basename(f) for f in batch_files]
        }
        
        summary_file = os.path.join(output_dir, "batch_summary.json")
        try:
            with open(summary_file, 'w') as f:
                json.dump(summary, f, indent=2)
            print("Summary written to: {}".format(summary_file), file=sys.stderr)
        except IOError as e:
            print("WARNING: Could not write summary file: {}".format(e), file=sys.stderr)
        
    except Exception as e:
        print("Error processing MSP file: {}".format(e), file=sys.stderr)
        # Print more detailed error information
        import traceback
        traceback.print_exc(file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()