#!/usr/bin/env python3
"""
MSP Modification Converter
Converts modification formats in MSP files from (ModName) to [+mass] format for OpenMS compatibility.
"""

import sys
import os
import re
import argparse
from typing import Dict, Tuple

# Modification map: name -> (mass, allowed_residues)
MODIFICATION_MAP = {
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
    "Phospho": (79.9663, "Y"),
    "Propionyl": (58.0055, "K"),
    "Succinyl": (100.0160, "K"),
    "Trimethyl": (42.0469, "K"),
    "Ubiquitinyl": (114.0429, "K"),
    "Malonyl": (86.0004, "K"),
    "Unmodified": (0.0, ""),
    "N-term-Acetyl": (42.0106, "n"),
    # Common additional modifications
    "Oxidation": (15.9949, "M"),
    "Carbamidomethyl": (57.0215, "C"),
    "Phospho": (79.9663, "STY"),
    "Deamidated": (0.9840, "NQ"),
    "Gln->pyro-Glu": (-17.0265, "Q"),
    "Glu->pyro-Glu": (-18.0106, "E"),
}

def convert_modification_format(sequence: str) -> str:
    """
    Convert peptide sequence modifications from names to masses, keeping the format.
    
    Only converts when modification names are found, not when masses are already present.
    Keeps the original format structure.
    
    Args:
        sequence: Peptide sequence with modifications
        
    Returns:
        Peptide sequence with modification names converted to masses
    """
    if not sequence or sequence.strip() == "":
        return sequence
    
    # Pattern to match different modification formats
    pattern = r'\(([^)]+)\)'
    
    def replace_modification(match):
        mod_content = match.group(1)
        
        # Check if it's position-based format: position,residue,name_or_mass
        if ',' in mod_content:
            parts = mod_content.split(',')
            if len(parts) == 3:
                try:
                    position = parts[0]  # Keep as string
                    residue = parts[1]
                    mass_or_name = parts[2]
                    
                    # Try to parse as float - if successful, it's already a mass
                    try:
                        float(mass_or_name)
                        # Already a mass - keep original
                        return match.group(0)
                    except ValueError:
                        # It's a name - convert to mass
                        if mass_or_name in MODIFICATION_MAP:
                            mass, _ = MODIFICATION_MAP[mass_or_name]
                            if mass >= 0:
                                return "({},{},+{:.6f})".format(position, residue, mass)
                            else:
                                return "({},{},{:.6f})".format(position, residue, mass)
                        else:
                            # Unknown modification name
                            print("WARNING: Unknown modification name '{}' in position-based format - keeping original".format(mass_or_name))
                            return match.group(0)
                except (ValueError, IndexError):
                    # If parsing fails, keep original
                    return match.group(0)
        
        # Check if it's a simple name (not position-based)
        if mod_content in MODIFICATION_MAP:
            mass, _ = MODIFICATION_MAP[mod_content]
            if mass >= 0:
                return "(+{:.6f})".format(mass)
            else:
                return "({:.6f})".format(mass)
        
        # Check if it's already just a mass
        try:
            mass = float(mod_content)
            # Already a mass - keep original
            return match.group(0)
        except ValueError:
            pass
        
        # Unknown modification - keep original
        print("WARNING: Unknown modification '{}' - keeping original format".format(mod_content))
        return match.group(0)
    
    # Apply the conversion
    converted = re.sub(pattern, replace_modification, sequence)
    return converted

def process_msp_file(input_file: str, output_file: str) -> None:
    """
    Process MSP file and convert modification formats.
    
    Args:
        input_file: Path to input MSP file
        output_file: Path to output MSP file with converted modifications
    """
    if not os.path.exists(input_file):
        raise FileNotFoundError("Input file not found: {}".format(input_file))
    
    modifications_converted = 0
    lines_processed = 0
    
    print("Converting MSP file: {} -> {}".format(input_file, output_file))
    
    with open(input_file, 'r', encoding='utf-8') as infile, \
         open(output_file, 'w', encoding='utf-8') as outfile:
        
        for line_num, line in enumerate(infile, 1):
            lines_processed += 1
            original_line = line.rstrip('\n\r')
            
            # Check if this line contains a Name field (where peptide sequences are typically stored)
            if line.startswith('Name:') or line.startswith('NAME:'):
                # Extract the value after the colon
                if ':' in line:
                    prefix, content = line.split(':', 1)
                    content = content.strip()
                    
                    # Check if content contains modifications
                    if '(' in content and ')' in content:
                        converted_content = convert_modification_format(content)
                        if converted_content != content:
                            modifications_converted += 1
                            print("Line {}: {} -> {}".format(line_num, content, converted_content))
                        
                        outfile.write("{}: {}\n".format(prefix, converted_content))
                    else:
                        outfile.write(original_line + '\n')
                else:
                    outfile.write(original_line + '\n')
            
            # Also check other fields that might contain peptide sequences
            elif any(line.upper().startswith(field) for field in ['PEPTIDE:', 'SEQUENCE:', 'MODIFIED_SEQUENCE:']):
                if ':' in line:
                    prefix, content = line.split(':', 1)
                    content = content.strip()
                    
                    if '(' in content and ')' in content:
                        converted_content = convert_modification_format(content)
                        if converted_content != content:
                            modifications_converted += 1
                            print("Line {}: {} -> {}".format(line_num, content, converted_content))
                        
                        outfile.write("{}: {}\n".format(prefix, converted_content))
                    else:
                        outfile.write(original_line + '\n')
                else:
                    outfile.write(original_line + '\n')
            else:
                # For all other lines, just copy as-is
                outfile.write(original_line + '\n')
    
    print("Processing complete:")
    print("  Lines processed: {}".format(lines_processed))
    print("  Modifications converted: {}".format(modifications_converted))
    print("  Output written to: {}".format(output_file))

def main():
    """Main function for command-line usage."""
    parser = argparse.ArgumentParser(
        description='Convert MSP file modifications from (ModName) to [+mass] format',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python convert_msp_modifications.py input.msp output.msp
  python convert_msp_modifications.py --input-file input.msp --output-file output.msp
  
This script converts modifications like:
  PEPTIDE(1,K,Acetyl) -> PEPTIDE(1,K,+42.010600)
  PEPTIDE(1,K,+42.0106) -> PEPTIDE(1,K,+42.010600) [unchanged if already mass]
  PEPTIDE(Acetyl) -> PEPTIDE(+42.010600)
        """
    )
    
    parser.add_argument('input_file', nargs='?', help='Input MSP file')
    parser.add_argument('output_file', nargs='?', help='Output MSP file')
    parser.add_argument('--input-file', '-i', help='Input MSP file (alternative syntax)')
    parser.add_argument('--output-file', '-o', help='Output MSP file (alternative syntax)')
    parser.add_argument('--in-place', action='store_true', 
                       help='Modify the input file in place (creates backup with .bak extension)')
    parser.add_argument('--test', action='store_true',
                       help='Test mode: show what would be converted without writing output')
    
    args = parser.parse_args()
    
    # Determine input and output files
    input_file = args.input_file or args.input_file
    output_file = args.output_file or args.output_file
    
    if not input_file:
        parser.error("Input file must be specified")
    
    if args.in_place:
        if not output_file:
            # Create backup
            backup_file = input_file + '.bak'
            print("Creating backup: {}".format(backup_file))
            import shutil
            shutil.copy2(input_file, backup_file)
            output_file = input_file
        else:
            parser.error("Cannot use --in-place with explicit output file")
    elif not output_file:
        parser.error("Output file must be specified (or use --in-place)")
    
    if args.test:
        print("TEST MODE: Analyzing modifications that would be converted...")
        # Read and analyze without writing
        with open(input_file, 'r', encoding='utf-8') as f:
            for line_num, line in enumerate(f, 1):
                if any(line.upper().startswith(field) for field in ['NAME:', 'PEPTIDE:', 'SEQUENCE:', 'MODIFIED_SEQUENCE:']):
                    if ':' in line and '(' in line and ')' in line:
                        prefix, content = line.split(':', 1)
                        content = content.strip()
                        converted = convert_modification_format(content)
                        if converted != content:
                            print("Line {}: {} -> {}".format(line_num, content, converted))
        print("Test complete - no files were modified")
    else:
        try:
            process_msp_file(input_file, output_file)
            print("Conversion successful!")
        except Exception as e:
            print("Error: {}".format(e), file=sys.stderr)
            sys.exit(1)

if __name__ == "__main__":
    main()