import re
import sys
import os

def extract_mod_string(filename):
    """Extracts modification name from a filename using regex."""
    match = re.search(r'mod_([^_]+)', filename)
    return match.group(1) if match else None

# Updated modification map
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
    "Phospho": (79.9663, "Y"),
    "Propionyl": (58.0055, "K"),
    "Succinyl": (100.0160, "K"),
    "Trimethyl": (42.0469, "K"),
    "Ubiquitinyl": (114.0429, "K"),
    "Malonyl": (86.0004, "K"),
    "Unmod": (0.0, "")
}

def get_modification_info(search_type, filename):
    """
    Determine which modification to use based on search_type parameter.
    Priority: 1) search_type parameter, 2) filename extraction
    Fails if neither method returns a valid modification.
    """
    mod_name = None
    
    # First priority: search_type parameter (if not "auto")
    if search_type and search_type != "auto":
        if search_type in modification_map:
            mod_name = search_type
            print(f"Using search_type parameter: {search_type}")
        else:
            print(f"Error: search_type '{search_type}' not found in modification_map.")
            print(f"Available modifications: {list(modification_map.keys())}")
            sys.exit(1)
    
    # Second priority: extract from filename
    if not mod_name:
        mod_name = extract_mod_string(filename)
        if mod_name:
            if mod_name in modification_map:
                print(f"Using modification from filename: {mod_name}")
            else:
                print(f"Error: Modification '{mod_name}' extracted from filename not found in modification_map.")
                print(f"Available modifications: {list(modification_map.keys())}")
                sys.exit(1)
    
    # Fail if no modification found
    if not mod_name:
        print(f"Error: No modification could be determined.")
        print(f"- search_type: {search_type}")
        print(f"- filename: {filename}")
        print(f"- Available modifications: {list(modification_map.keys())}")
        print(f"Either provide a valid search_type parameter or use a filename with 'mod_<modification>' pattern.")
        sys.exit(1)
    
    mass_shift, target_residues = modification_map[mod_name]
    return mass_shift, target_residues

def create_ptm_entries_for_ptmprophet(mass_shift, target_residues):
    """
    Create PTM entries for ptmprophet in the format: residue\:mass,residue\:0.0
    This creates entries for EACH target residue at both the modification mass and 0.0
    """
    if not target_residues:  # Handle "Unmod" case
        return ""
    
    ptm_entries = []
    
    # For each target residue, add both the modified and unmodified forms
    for residue in target_residues:
        ptm_entries.append(f"{residue}\\:{mass_shift}")
        ptm_entries.append(f"{residue}\\:0.0")
    
    return ",".join(ptm_entries)

def create_msfragger_modification(mass_shift, target_residues):
    """
    Create MSFragger variable modification entry.
    Format: mass,residue,true/false,max_occurrences
    Multiple entries are separated by semicolons.
    Creates both modified and unmodified forms for each target residue.
    """
    if not target_residues:  # Handle "Unmod" case
        return ""
    
    mod_entries = []
    
    # For each target residue, add both the modified and unmodified forms
    for residue in target_residues:
        mod_entries.append(f"{mass_shift},{residue},true,1")
        mod_entries.append(f"0.0,{residue},true,1")
    
    return ";".join(mod_entries)

def get_database_path(database_path_param):
    """
    Determine which database path to use based on database_path parameter.
    If 'auto' or not provided, uses default path.
    """
    default_db_path = "/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/2024-11-15-decoys-reviewed-contam-UP000005640.fas"
    
    if database_path_param and database_path_param != "auto":
        # Validate that the specified database file exists
        if os.path.exists(database_path_param):
            print(f"Using specified database path: {database_path_param}")
            return database_path_param
        else:
            print(f"Warning: Specified database path '{database_path_param}' does not exist.")
            print(f"Using default database path: {default_db_path}")
            return default_db_path
    else:
        print(f"Using default database path: {default_db_path}")
        return default_db_path

def update_workflow(workflow_file, filename, search_type=None, database_path=None):
    """Updates the workflow file with the correct modification, PTM localization, and database path."""
    
    # Ensure the workflow file exists
    if not os.path.exists(workflow_file):
        print(f"Error: Workflow file '{workflow_file}' not found.")
        sys.exit(1)
    
    # Get modification info based on search_type and filename
    mass_shift, target_residues = get_modification_info(search_type, filename)
    
    # Get database path
    db_path = get_database_path(database_path)
    
    # Create modification entries for different tools
    msfragger_mod = create_msfragger_modification(mass_shift, target_residues)
    ptmprophet_entries = create_ptm_entries_for_ptmprophet(mass_shift, target_residues)
    
    print(f"Mass shift: {mass_shift}, Target residues: {target_residues}")
    print(f"MSFragger modification: {msfragger_mod}")
    print(f"PTMProphet entries: {ptmprophet_entries}")
    print(f"Database path to use: {db_path}")
    
    # Process the file line-by-line
    updated_lines = []
    mod_updated = False
    ptm_updated = False
    db_updated = False
    
    with open(workflow_file, "r") as f:
        for line in f:
            original_line = line
            
            # 1. UPDATE MSFRAGGER VARIABLE MODIFICATIONS
            # This finds lines like "msfragger.table.var-mods=" and replaces the first unused slot
            # Pattern matches: 0.0,site_X,false,1 and replaces with our modification
            if not mod_updated and "msfragger.table.var-mods=" in line:
                new_line = re.sub(r"\b0\.0,site_\d+,false,1\b", msfragger_mod, line, count=1)
                if new_line != line:  # Check if a replacement was made
                    mod_updated = True
                    print(f"✓ Updated MSFragger modification: {msfragger_mod}")
                line = new_line
            
            # 2. UPDATE PTMPROPHET COMMAND LINE
            # This completely replaces the PTM section in ptmprophet.cmdline
            # Format: KEEPOLD STATIC EM\=1 NIONS\=b {ptm_entries} MINPROB\=0.5
            elif not ptm_updated and "ptmprophet.cmdline=" in line:
                print(f"Original ptmprophet line: {line.strip()}")
                
                # Fixed pattern: Only match within the same line, don't cross line boundaries
                # Look for content between NIONS\=b and MINPROB, but only on the current line
                pattern = r"(ptmprophet\.cmdline=.*NIONS\\=b\s+)(.*?)(\s+MINPROB.*?)$"
                
                match = re.search(pattern, line)
                if match:
                    # Construct the new line with our PTM entries
                    if ptmprophet_entries:
                        new_line = f"{match.group(1)}{ptmprophet_entries}{match.group(3)}\n"
                    else:
                        # For "Unmod" case, just connect the parts without PTM entries
                        new_line = f"{match.group(1).rstrip()}{match.group(3)}\n"
                    
                    line = new_line
                    ptm_updated = True
                    print(f"✓ Updated ptmprophet line: {line.strip()}")
                else:
                    print("⚠ Warning: Could not parse ptmprophet.cmdline format")
                    print(f"Line content: {line.strip()}")
            
            # 3. UPDATE DATABASE PATH
            # This finds the database.db-path line and replaces the path
            elif not db_updated and "database.db-path" in line:
                print(f"Original database line: {line.strip()}")
                # Replace everything after the = sign with our database path
                line = re.sub(r"(database\.db-path\s*=\s*).*", rf"\1{db_path}", line)
                db_updated = True
                print(f"✓ Updated database line: {line.strip()}")
                        
            updated_lines.append(line)
                
    # Write back only if modifications were made
    if mod_updated or ptm_updated or db_updated:
        with open(workflow_file, "w") as f:
            f.writelines(updated_lines)
        print("\n🎉 Workflow update completed successfully!")
        print(f"Modifications updated: MSFragger={mod_updated}, PTMProphet={ptm_updated}, Database={db_updated}")
    else:
        print("ℹ No changes were necessary in the workflow file.")

def main():
    if len(sys.argv) < 3:
        print("Usage: python3 filter_by_PTM.py <workflow_file> <filename> [search_type] [database_path]")
        sys.exit(1)
    
    workflow_file = sys.argv[1]
    filename = sys.argv[2]
    search_type = sys.argv[3] if len(sys.argv) > 3 else None
    database_path = sys.argv[4] if len(sys.argv) > 4 else None
    
    print(f"Arguments received:")
    print(f"  Workflow file: {workflow_file}")
    print(f"  Filename: {filename}")
    print(f"  Search type: {search_type}")
    print(f"  Database path: {database_path}")
    print("-" * 50)
    
    update_workflow(workflow_file, filename, search_type, database_path)

if __name__ == "__main__":
    main()