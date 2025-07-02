import pandas as pd
import numpy as np
import os
import re
import sys
from typing import List, Tuple

# Modification map
modification_map = {
    "Acetyl": (42.0106, "K"),
    "Biotinyl": (226.0776, "K"),
    "Butyryl": (56.0262, "K"), 
    "Crotonyl": (70.0419, "K"),
    "Citrullin": (0.9840, "R"),
    "Dimethyl": (28.0313, "KR"),
    "Formyl": (27.9949, "K"),
    "Glutaryl": (82.0524, "K"), 
    "Hydroxyisobutyryl": (86.0368, "K"),
    "Hydroxyproline": (15.9949, "P"),
    "Methyl": (14.0157, "K"),
    "Nitrotyr": (44.9851, "Y"),
    "Phosphorylation": (79.9663, "Y"),
    "Propionyl": (58.0055, "K"),
    "Succinyl": (100.0160, "K"),
    "Trimethyl": (42.0469, "K"),
    "Ubiquitinyl": (114.0429, "K"),
    "Malonyl": (86.0004, "K"),
    "Unmodified": (0.0, ""),
    "N-term-Acetyl": (42.0106, "n"),
}

# Pre-compiled regex patterns
MOD_PATTERN = re.compile(r'(\d+)([A-Z])\((\d+\.\d+)\)')
NTERM_PATTERN = re.compile(r'N-term\((\d+\.\d+)\)')

def determine_modification_from_context(residue: str, mass: float, mass_tolerance: float = 0.01) -> str:
    """Determine modification type based on residue context and mass."""
    mass_matches = []
    for mod_name, (mod_mass, allowed_residues) in modification_map.items():
        if abs(mass - mod_mass) <= mass_tolerance:
            mass_matches.append((mod_name, mod_mass, allowed_residues))
    
    if not mass_matches:
        return f"Unknown-{mass}"
    
    if len(mass_matches) == 1:
        return mass_matches[0][0]
    
    # Multiple mass matches - prefer those compatible with the residue
    for mod_name, mod_mass, allowed_residues in mass_matches:
        if not allowed_residues or residue in allowed_residues:
            return mod_name
    
    return mass_matches[0][0]

def extract_assigned_modifications(assigned_modifications: str) -> Tuple[List, List, List, List]:
    """Extract modification information from assigned modifications string."""
    if pd.isna(assigned_modifications) or not str(assigned_modifications).strip():
        return [], [], [], []
    
    assigned_str = str(assigned_modifications)
    locations, residues_list, modification_masses, modification_names = [], [], [], []
    
    try:
        # Standard modifications: 13K(42.0106)
        matches = MOD_PATTERN.findall(assigned_str)
        for match in matches:
            location = int(match[0])
            residue = match[1]
            modification_mass = float(match[2])
            modification_name = determine_modification_from_context(residue, modification_mass)
            
            locations.append(location)
            residues_list.append(residue)
            modification_masses.append(modification_mass)
            modification_names.append(modification_name)
        
        # N-terminal modifications: n(42.0106) or N-term(42.0106)
        nterm_match = NTERM_PATTERN.search(assigned_str)
        if nterm_match:
            nterm_mass = float(nterm_match.group(1))
            modification_name = determine_modification_from_context('n', nterm_mass)
            
            locations.append(0)
            residues_list.append('n')
            modification_masses.append(nterm_mass)
            modification_names.append(modification_name)
        
    except Exception:
        return [], [], [], []
    
    return locations, residues_list, modification_masses, modification_names

def parse_assigned_modifications_for_modseq(assigned_mods: str) -> List[Tuple[int, str, float]]:
    """
    Parse the 'Assigned Modifications' string to extract modification information for PeptideModSeq.
    
    Args:
        assigned_mods: String in format like "1M(15.9949), 5C(57.0215)"
    
    Returns:
        List of tuples (position, residue, mass_shift)
    """
    if pd.isna(assigned_mods) or assigned_mods == "" or assigned_mods == "-":
        return []
    
    modifications = []
    # Pattern to match: position + residue + (mass)
    pattern = r'(\d+)([A-Z])\(([-+]?\d*\.?\d+)\)'
    
    matches = re.findall(pattern, str(assigned_mods))
    for match in matches:
        position = int(match[0]) - 1  # Convert to 0-based indexing
        residue = match[1]
        mass_shift = float(match[2])
        modifications.append((position, residue, mass_shift))
    
    return modifications

def create_peptide_mod_seq(peptide: str, modifications: List[Tuple[int, str, float]]) -> str:
    """
    Create EncyclopeDIA-style modified peptide sequence.
    
    Args:
        peptide: Base peptide sequence
        modifications: List of (position, residue, mass_shift) tuples
    
    Returns:
        Modified peptide sequence with mass shifts in brackets
    """
    if not modifications or pd.isna(peptide):
        return peptide
    
    # Sort modifications by position (descending) to insert from right to left
    sorted_mods = sorted(modifications, key=lambda x: x[0], reverse=True)
    
    # Convert peptide to list for easier manipulation
    peptide_list = list(str(peptide))
    
    for position, residue, mass_shift in sorted_mods:
        if 0 <= position < len(peptide_list):
            # Verify the residue matches (optional validation)
            if peptide_list[position] == residue:
                # Format mass shift with appropriate sign and precision
                if mass_shift >= 0:
                    mass_str = f"[+{mass_shift:.4f}]"
                else:
                    mass_str = f"[{mass_shift:.4f}]"
                
                # Insert the mass shift after the residue
                peptide_list[position] = residue + mass_str
            else:
                # If residue doesn't match, still add modification but with warning
                print(f"WARNING: Residue mismatch at position {position+1}: expected {residue}, found {peptide_list[position] if position < len(peptide_list) else 'N/A'}")
                if mass_shift >= 0:
                    mass_str = f"[+{mass_shift:.4f}]"
                else:
                    mass_str = f"[{mass_shift:.4f}]"
                peptide_list[position] = peptide_list[position] + mass_str
    
    return ''.join(peptide_list)

def extract_best_localization(df: pd.DataFrame, row: pd.Series, modification_masses: List[float]) -> List:
    """Extract localization scores for modifications."""
    localization_columns = {}
    for col in df.columns:
        if "Best Localization" in col and ':' in col:
            try:
                prefix_part, mass_part = col.split(":", 1)
                if " Best Localization" in mass_part:
                    mass_str = mass_part.split(" Best Localization")[0]
                    mass = float(mass_str)
                    localization_columns[mass] = col
            except (ValueError, IndexError):
                continue
    
    localization_scores = []
    for mod_mass in modification_masses:
        score = None
        if mod_mass in localization_columns:
            col = localization_columns[mod_mass]
            if pd.notna(row[col]):
                score = row[col]
        else:
            # Try approximate match
            for mass, col in localization_columns.items():
                if abs(mass - mod_mass) < 0.01 and pd.notna(row[col]):
                    score = row[col]
                    break
        localization_scores.append(score)
    
    return localization_scores

def process_single_psm_file(psm_file: str, output_file: str):
    """Process a single PSM file and save results."""
    print(f"Processing file: {psm_file}")
    
    # Check if file exists and is not empty
    if not os.path.exists(psm_file):
        print(f"WARNING: File does not exist: {psm_file}")
        return False
    
    if os.path.getsize(psm_file) == 0:
        print(f"WARNING: File is empty: {psm_file}")
        return False
    
    try:
        # Try tab separator first, then comma
        df = None
        read_error = None
        
        try:
            df = pd.read_csv(psm_file, sep='\t', low_memory=False, on_bad_lines='skip')
            print(f"Successfully read with tab separator")
        except Exception as e:
            read_error = str(e)
            try:
                df = pd.read_csv(psm_file, sep=',', low_memory=False, on_bad_lines='skip')
                print(f"Successfully read with comma separator")
            except Exception as e2:
                print(f"WARNING: Cannot read file {psm_file} with either separator")
                print(f"Tab separator error: {read_error}")
                print(f"Comma separator error: {str(e2)}")
                
                # Try to peek at file content for debugging
                try:
                    with open(psm_file, 'r') as f:
                        first_lines = [f.readline().strip() for _ in range(3)]
                    print(f"First 3 lines of file:")
                    for i, line in enumerate(first_lines):
                        print(f"  Line {i+1}: {line[:100]}...")
                except:
                    pass
                return False
        
        if df is None:
            print(f"WARNING: Could not read {psm_file}")
            return False
            
        if len(df) == 0:
            print(f"WARNING: No data rows in {psm_file}")
            return False
            
        # Check for required columns
        required_columns = ['Peptide']
        missing_columns = [col for col in required_columns if col not in df.columns]
        
        if missing_columns:
            print(f"WARNING: Missing required columns in {psm_file}: {missing_columns}")
            print(f"Available columns: {list(df.columns)}")
            return False
        
        print(f"Read {len(df)} rows from {psm_file}")
        
        # Get source name - try multiple approaches
        source_name = None
        
        # Method 1: Extract from Spectrum column (most reliable)
        if len(df) > 0 and 'Spectrum' in df.columns:
            first_spectrum = df['Spectrum'].iloc[0]
            if pd.notna(first_spectrum):
                spectrum_str = str(first_spectrum)
                # Pattern: filename.scan1.scan2.charge
                parts = spectrum_str.split('.')
                if len(parts) >= 3:
                    # Take everything except the last 3 parts (scan1.scan2.charge)
                    source_name = '.'.join(parts[:-3])
        
        # Method 2: Fallback to working directory name
        if not source_name:
            current_dir = os.getcwd()
            source_name = os.path.basename(current_dir)
        
        # Method 3: Final fallback to PSM filename
        if not source_name:
            source_name = os.path.splitext(os.path.basename(psm_file))[0]
        
        print(f"Determined source name: '{source_name}'")
        
        # Prepare output data
        output_rows = []
        
        # Track modification statistics
        total_peptides = 0
        modified_peptides = 0
        
        # Process each row
        for idx, row in df.iterrows():
            total_peptides += 1
            peptide = row['Peptide']
            # You need to extract the peptide row with the correct modification format: PEP(56.000)
            observed_modifications = row.get('Observed Modifications')
            assigned_modifications = row.get('Assigned Modifications')
            probability = row.get('Probability')
            delta_mass = row.get('Delta Mass')
            retention = row.get('Retention')
            spectrum = row.get('Spectrum')
            hyperscore = row.get('Hyperscore') 
            
            # Create PeptideModSeq using assigned modifications
            peptide_mod_seq = peptide  # Default to unmodified
            if pd.notna(assigned_modifications):
                modifications = parse_assigned_modifications_for_modseq(assigned_modifications)
                if modifications:
                    modified_peptides += 1
                    peptide_mod_seq = create_peptide_mod_seq(peptide, modifications)
            
            if pd.isna(observed_modifications) and pd.isna(assigned_modifications):
                # Unmodified peptide
                output_rows.append({
                    'Peptide': peptide,
                    'PeptideModSeq': peptide_mod_seq,
                    'Observed Modifications': observed_modifications,
                    'Location': None,
                    'Residue': None,
                    'Modification Mass': None,
                    'Assigned Modifications': assigned_modifications,
                    'Parsed Modification': "Unmodified",
                    'Probability': probability,
                    'Delta Mass': delta_mass,
                    'Retention': retention,
                    'Hyperscore': hyperscore, 
                    'Best Localization': None,
                    'Source File': source_name,
                    'Spectrum': spectrum
                })
                
            elif pd.notna(assigned_modifications):
                # Process assigned modifications
                locations_list, residues_list, modification_masses_list, modification_names = \
                    extract_assigned_modifications(assigned_modifications)
                
                best_localization_values = extract_best_localization(df, row, modification_masses_list)
                
                for i in range(len(locations_list)):
                    best_loc = best_localization_values[i] if i < len(best_localization_values) else None
                    output_rows.append({
                        'Peptide': peptide,
                        'PeptideModSeq': peptide_mod_seq,
                        'Observed Modifications': observed_modifications,
                        'Location': locations_list[i],
                        'Residue': residues_list[i],
                        'Modification Mass': modification_masses_list[i],
                        'Assigned Modifications': assigned_modifications,
                        'Parsed Modification': modification_names[i],
                        'Probability': probability,
                        'Delta Mass': delta_mass,
                        'Retention': retention,
                        'Hyperscore': hyperscore, 
                        'Best Localization': best_loc,
                        'Source File': source_name,
                        'Spectrum': spectrum
                    })
                    
            elif pd.notna(observed_modifications):
                # Process observed modifications only
                output_rows.append({
                    'Peptide': peptide,
                    'PeptideModSeq': peptide_mod_seq,
                    'Observed Modifications': observed_modifications,
                    'Location': None,
                    'Residue': None,
                    'Modification Mass': None,
                    'Assigned Modifications': assigned_modifications,
                    'Parsed Modification': None,
                    'Probability': probability,
                    'Delta Mass': delta_mass,
                    'Retention': retention,
                    'Hyperscore': hyperscore, 
                    'Best Localization': None,
                    'Source File': source_name,
                    'Spectrum': spectrum
                })
        
        # Create output DataFrame and save
        if output_rows:
            result_df = pd.DataFrame(output_rows)
            
            # Create output directory if it doesn't exist (only if there's a directory path)
            output_dir = os.path.dirname(output_file)
            if output_dir:  # Only create directory if there's actually a directory path
                os.makedirs(output_dir, exist_ok=True)
            
            # Save to TSV to maintain consistency throughout pipeline
            result_df.to_csv(output_file, index=False, sep='\t')
            print(f"Saved {len(result_df)} rows to {output_file}")
            print(f"PeptideModSeq statistics: {modified_peptides} modified peptides out of {total_peptides} total")
            
            # Show some example PeptideModSeq entries
            if modified_peptides > 0:
                print("Sample PeptideModSeq entries:")
                mod_sequences = result_df[result_df['PeptideModSeq'].str.contains(r'\[', na=False)]['PeptideModSeq'].drop_duplicates().head(5)
                for seq in mod_sequences:
                    print(f"  {seq}")
            
            return True
        else:
            print(f"No data to save from {psm_file}")
            return False
            
    except Exception as e:
        print(f"WARNING: Error processing {psm_file}: {e}")
        return False

def main():
    """Main function for single PSM file processing."""
    import argparse
    
    parser = argparse.ArgumentParser(description='Single MSFragger PSM Parser for Nextflow')
    parser.add_argument('--input-file', '-i', required=True,
                       help='Input PSM file to process')
    parser.add_argument('--output-file', '-o', required=True,
                       help='Output TSV file path')
    
    args = parser.parse_args()
    
    if not os.path.exists(args.input_file):
        print(f"WARNING: Input file does not exist: {args.input_file}")
        sys.exit(0)  # Exit gracefully, not with error
    
    try:
        success = process_single_psm_file(args.input_file, args.output_file)
        
        if success:
            print(f"SUCCESS: Results saved to {args.output_file}")
            sys.exit(0)
        else:
            print("WARNING: Processing failed, but continuing workflow...")
            sys.exit(0)  # Exit gracefully to allow workflow to continue
            
    except Exception as e:
        print(f"WARNING: Unexpected error: {e}")
        sys.exit(0)  # Exit gracefully

if __name__ == "__main__":
    main()