#!/usr/bin/env python3

def generate_ion_dictionary():
    """
    Generate a chemically realistic ion dictionary for b1-b40 and y1-y40 ions
    with charge states 1-4 and chemically valid neutral losses,
    plus immonium ions with experimentally observed losses and gains
    """
    
    # Define loss combinations for b/y ions
    basic_losses = ["", "-CO", "-NH3", "-H2O"]
    single_phosphate = ["-HPO3", "-H3PO4", "-H5PO5", "-H7PO6"]
    multiple_phosphate = ["-2HPO3", "-2H3PO4", "-2H5PO5", "-3H3PO4"]
    #combined_basic = ["-H2O-NH3", "-H2O-CO", "-NH3-CO"]
    #combined_phosphate = ["-H2O-HPO3", "-NH3-H3PO4", "-H2O-H3PO4", "-NH3-HPO3"]
    
    # All losses for b/y ions (can contain multiple amino acids)
    all_by_losses = basic_losses + single_phosphate + multiple_phosphate #+ combined_basic + combined_phosphate
    
    # Ion types
    ion_types = ['b', 'y']
    
    # Experimentally observed immonium ion neutral losses and gains
    IMMONIUM_NLs = {
        'IA' : [([], ["CO"])],
        'IC' : [([], ["CO"]),
               (["H2O"], ["CO"])],
        'IC(Carbamidomethyl)' : [(["H2O"], []),
                              (["NH3"], [])],
        'ID' : [(["H2O"], []),
               ([], ["CO"]),
               (["H2O"], ["CO"])],
        'IE' : [(["H2O"], []),
               ([], ["CO"]),
               (["H2O"], ["CO"])],
        'IF' : [(["CH3N"], []),
                (["NH3"], []),
                (["C2H5N"], []),
                (["C2H3N"], ["O"]),
                (["C2H5"], ["N"]),
                ([], ["CO"]),
                (["H2O"], ["CO"])],
        'IG' : [],
        'IH' : [(["CH2N"], []),
                (["NH3"], ["CO"]),
                (["NH"], ["CO"]),
                ([], ["CO"]),
                ([], ["H2O", "CO"]),
                (["NH3"], []),
                (["H2O"], ["CO"]),
                (["CH3N"], []),
                (["CHN"], []),
                (["HN"], []),
                ([], ["2CO"])],
        'II' : [(["C3H6"], []),
                (["CH2"], []),
                ([], ["CO"]),
                (["H2O"], ["CO"])],
        'IK' : [(["NH3"], ["CO"]),
                (["NH3"], []),
                ([], ["CO"]),
                (["C2H7N"], []),
                ([], ["CO2", "H2N2"]),
                (["H2O"], ["CO"]),
                (["CH5N"], []),
                (["H5N"], [])],
        'IL' : [(["C3H6"], []),
                (["CH2"], []),
                (["H2O"], ["CO"]),
                ([], ["CO"])],
        'IM' : [(["C2H5N"], []),
                ([], ["CO"])],
        'IM(Oxidation)' : [],
        'IN' : [(["NH3"], []),
                ([], ["CO"]),
                (["H2O"], ["CO"]),
                (["NH3"], ["CO"])],
        'IP' : [([], ["CO"]),
                (["H2O"], ["CO"])],
        'IQ' : [(["CH3NO"], []),
                (["NH3"], []),
                ([], ["CO"]),
                (["H2O"], ["CO"]),
                (["NH3"], ["CO"])],
        'IR' : [(["C3H6N2"], []),
                (["CH5N3"], []),
                (["C2H4N2"], []),
                (["CH2N2"], []),
                (["CH3N"], []),
                (["NH3"], []),
                (["C4H7N"], []),
                (["N3H3"], ["O2"]),
                ([], ["H2O", "CO"]),
                (["CH4N2"], []),
                (["2NH2"], ["O"]),
                (["H2N2"], ["O"]),
                ([], ["CO"]),
                (["H2O"], ["CO"]),
                (["NH3"], ["CO"])],
        'IS' : [([], ["CO"]),
                (["H2O"], ["CO"])],
        'IT' : [([], ["CO", "NH3"]),
                (["H2O"], ["CO"]),
                ([], ["CO"])],
        'IV' : [(["CH5N"], []),
                (["NH3"], []),
                (["CH5N"], ["CO"])],
        'IW' : [(["C4H6N2"], []),
                (["C2H4N"], []),
                (["CH3N"], []),
                (["CHN"], []),
                (["NH3"], ["CO"]),
                (["C3H6N2"], []),
                (["NH3"], []),
                (["C4H6"], []),
                (["CH4N2"], []),
                (["HN"], []),
                (["C2H3N"], ["CO"]),
                ([], ["CO"]),
                (["H2O"], ["CO"]),
                (["NH"], ["CO2"])],
        'IY' : [(["CH3NO"], []),
                (["CH3N"], []),
                (["C2H5NO"], []),
                (["C2H3N"], []),
                (["C2H5O"], ["N"]),
                (["NH3"], []),
                ([], ["CO"]),
                (["H2O"], ["CO"])]
    }
    
    def format_losses_gains(losses, gains):
        """Convert loss/gain lists to string format"""
        result = ""
        
        # Add losses (with minus sign)
        for loss in losses:
            result += f"-{loss}"
        
        # Add gains (with plus sign)
        for gain in gains:
            result += f"+{gain}"
        
        return result
    
    # Generate dictionary entries
    ion_entries = []
    
    # Add b and y ions with all chemically valid losses
    for ion_type in ion_types:
        for position in range(1, 41):  # 1 to 40
            for charge in range(1, 5):  # charge states 1 to 4
                for loss in all_by_losses:
                    # Format: ion_type + position + loss + charge notation
                    if charge == 1:
                        ion_name = f"{ion_type}{position}{loss}"
                    else:
                        ion_name = f"{ion_type}{position}{loss}^{charge}"
                    
                    ion_entries.append(ion_name)
    
    # Add immonium ions with experimentally observed losses and gains
    for immonium_ion, modifications in IMMONIUM_NLs.items():
        # Add the base immonium ion (no modifications)
        ion_entries.append(immonium_ion)
        
        # Add charge states 2-3 for base ion
        for charge in range(2, 4):
            ion_entries.append(f"{immonium_ion}^{charge}")
        
        # Add all experimentally observed loss/gain combinations
        for losses, gains in modifications:
            if losses or gains:  # Skip empty modifications (already added base ion)
                modification = format_losses_gains(losses, gains)
                ion_entries.append(f"{immonium_ion}{modification}")
                
                # Add charge states 2-3 for modified ions
                for charge in range(2, 4):
                    ion_entries.append(f"{immonium_ion}{modification}^{charge}")
    
    # Add phosphate losses for phosphorylatable immonium ions (S, T, Y)
    phosphorylatable_immonium = ['IS', 'IT', 'IY']
    phosphate_losses_simple = ["-HPO3", "-H3PO4", "-H5PO5", "-H7PO6"]
    
    for immonium in phosphorylatable_immonium:
        for phos_loss in phosphate_losses_simple:
            ion_entries.append(f"{immonium}{phos_loss}")
            
            # Add charge states for phosphate losses
            for charge in range(2, 4):
                ion_entries.append(f"{immonium}{phos_loss}^{charge}")
    
    return ion_entries

def write_ion_dictionary(filename="ion_dictionary.txt"):
    """Write the ion dictionary to a tab-separated file"""
    
    entries = generate_ion_dictionary()
    
    with open(filename, 'w') as f:
        # Write entries (NO HEADER COMMENTS to avoid parsing issues)
        for entry in entries:
            f.write(entry + "\n")
    
    print(f"Ion dictionary written to {filename}")
    print(f"Total entries: {len(entries)}")
    
    # Show examples and analysis
    print("\nExample entries:")
    print("B ions:", [e for e in entries if e.startswith('b')][:5])
    print("Y ions:", [e for e in entries if e.startswith('y')][:5])
    print("IA variants:", [e for e in entries if e.startswith('IA')][:5])
    print("IY variants:", [e for e in entries if e.startswith('IY')][:8])
    print("IC(Carbamidomethyl):", [e for e in entries if 'Carbamidomethyl' in e][:5])
    print("IW variants:", [e for e in entries if e.startswith('IW')][:8])
    
    # Show comprehensive coverage
    print(f"\nIon type coverage:")
    b_ions = len([e for e in entries if e.startswith('b')])
    y_ions = len([e for e in entries if e.startswith('y')])
    
    # Count immonium variants
    total_immonium = len([e for e in entries if e.startswith('I')])
    base_immonium = len([e for e in entries if e.startswith('I') and '-' not in e and '+' not in e and '^' not in e])
    modified_immonium = len([e for e in entries if e.startswith('I') and ('-' in e or '+' in e) and '^' not in e])
    charged_immonium = len([e for e in entries if e.startswith('I') and '^' in e])
    
    print(f"  B ions: {b_ions}")
    print(f"  Y ions: {y_ions}")
    print(f"  Base immonium ions: {base_immonium}")
    print(f"  Modified immonium ions: {modified_immonium}")
    print(f"  Charged immonium ions: {charged_immonium}")
    print(f"  Total immonium ions: {total_immonium}")
    print(f"  TOTAL IONS: {len(entries)}")
    
    # Check for specific ions that were causing issues
    problem_ions = ['IY', 'IW']
    for ion in problem_ions:
        if ion in entries:
            print(f"✓ {ion} found at index {entries.index(ion)}")
        else:
            print(f"✗ {ion} NOT found")
    
    # Show loss/gain type analysis
    print(f"\nLoss/gain type analysis:")
    gains_only = len([e for e in entries if '+' in e and '-' not in e])
    losses_only = len([e for e in entries if '-' in e and '+' not in e])
    both_losses_gains = len([e for e in entries if '+' in e and '-' in e])
    phosphate_containing = len([e for e in entries if 'HPO' in e])
    
    print(f"  Entries with gains only: {gains_only}")
    print(f"  Entries with losses only: {losses_only}")
    print(f"  Entries with both losses and gains: {both_losses_gains}")
    print(f"  Entries with phosphate modifications: {phosphate_containing}")
    
    # Show some specific examples of complex modifications
    print(f"\nComplex modification examples:")
    complex_mods = [e for e in entries if ('+' in e or e.count('-') > 1) and e.startswith('I')][:10]
    for mod in complex_mods:
        print(f"  {mod}")

if __name__ == "__main__":
    write_ion_dictionary()