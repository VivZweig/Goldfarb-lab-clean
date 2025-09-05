#!/usr/bin/env python3

def generate_ion_dictionary():
    """
    Generate a chemically realistic ion dictionary for b1-b40 and y1-y40 ions
    with charge states 1-4 and chemically valid neutral losses,
    plus immonium ions with experimentally observed losses and gains
    """
    
    # Define loss combinations for b/y ions
    basic_losses = ["", "-CO", "-NH3", "-H2O"]
    
    # Enhanced phosphate losses - single losses
    single_phosphate = ["-HPO3", "-H3PO4", "-H5PO5", "-H7PO6"]
    
    # Multiple phosphate losses (up to 5 phosphorylation sites)
    multiple_phosphate = [
    # 2x losses
    "-H2P2O6",   # 2 × HPO3 (metaphosphoric acid)
    "-H6P2O8",   # 2 × H3PO4 (phosphoric acid)
    
    # 3x losses  
    "-H3P3O9",   # 3 × HPO3
    "-H9P3O12",  # 3 × H3PO4
    ]   
    
    # Mixed phosphate losses (different types in same fragment)
    mixed_phosphate = [
        "-HPO3-H3PO4", "-HPO3-H5PO5", "-HPO3-H7PO6",
        "-H3PO4-H5PO5", "-H3PO4-H7PO6", "-H5PO5-H7PO6",
        "-HPO3-H3PO4-H5PO5", "-HPO3-H3PO4-H7PO6"
    ]
    
    # Combined losses (phosphate + standard losses)
    combined_phosphate_basic = [
        "-H2O-HPO3", "-NH3-HPO3", "-CO-HPO3",
        "-H2O-H3PO4", "-NH3-H3PO4", "-CO-H3PO4",
        "-H2O-H5PO5", "-NH3-H5PO5",
        "-H2O-2HPO3", "-NH3-2HPO3", "-CO-2HPO3",
        "-H2O-2H3PO4", "-NH3-2H3PO4"
    ]
    
    # Standard combined losses (non-phosphate)
    combined_basic = ["-H2O-NH3", "-H2O-CO", "-NH3-CO"]
    
    # All losses for b/y ions
    all_by_losses = (basic_losses + single_phosphate + multiple_phosphate + 
                     mixed_phosphate + combined_phosphate_basic + combined_basic)
    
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
            result += "-{}".format(loss)
        
        # Add gains (with plus sign)
        for gain in gains:
            result += "+{}".format(gain)
        
        return result
    
    # Generate dictionary entries
    ion_entries = []
    
    # Add b and y ions with all chemically valid losses
    for ion_type in ion_types:
        for position in range(1, 41):  # 1 to 40
            for charge in range(1, 4):  # charge states 1 to 3 (removed charge 4)
                for loss in all_by_losses:
                    # Format: ion_type + position + loss + charge notation
                    if charge == 1:
                        ion_name = "{}{}{}".format(ion_type, position, loss)
                    else:
                        ion_name = "{}{}{}^{}".format(ion_type, position, loss, charge)
                    
                    ion_entries.append(ion_name)
    
    # Add precursor ions with phosphate losses
    precursor_losses = basic_losses + single_phosphate + multiple_phosphate + combined_phosphate_basic + combined_basic
    for loss in precursor_losses:
        for charge in range(1, 4):  # charge states 1 to 3 (removed charge 4)
            if charge == 1:
                ion_name = "p{}".format(loss)
            else:
                ion_name = "p{}^{}".format(loss, charge)
            ion_entries.append(ion_name)
    
    # Add internal fragments with basic losses (conservative approach)
    internal_losses = basic_losses + ["-HPO3", "-H3PO4"]  # Only single phosphate losses for internal
    for start in range(1, 11):  # m1:2 to m10:20 (sample range)
        for end in range(start + 1, min(start + 11, 21)):
            for charge in range(1, 3):  # Only charges 1-2 for internal
                for loss in internal_losses:
                    if charge == 1:
                        ion_name = "m{}:{}{}".format(start, end, loss)
                    else:
                        ion_name = "m{}:{}{}^{}".format(start, end, loss, charge)
                    ion_entries.append(ion_name)
    
    # Add immonium ions with experimentally observed losses and gains
    for immonium_ion, modifications in IMMONIUM_NLs.items():
        # Add the base immonium ion (no modifications)
        ion_entries.append(immonium_ion)
        
        # Add charge states 2-3 for base ion (removed charge 4)
        for charge in range(2, 4):
            ion_entries.append("{}^{}".format(immonium_ion, charge))
        
        # Add all experimentally observed loss/gain combinations
        for losses, gains in modifications:
            if losses or gains:  # Skip empty modifications (already added base ion)
                modification = format_losses_gains(losses, gains)
                ion_entries.append("{}{}".format(immonium_ion, modification))
                
                # Add charge states 2-3 for modified ions (removed charge 4)
                for charge in range(2, 4):
                    ion_entries.append("{}{}^{}".format(immonium_ion, modification, charge))
    
    # Add phosphate losses for phosphorylatable immonium ions (S, T, Y)
    phosphorylatable_immonium = ['IS', 'IT', 'IY']
    phosphate_losses_simple = ["-HPO3", "-H3PO4", "-H5PO5", "-H7PO6"]
    
    for immonium in phosphorylatable_immonium:
        for phos_loss in phosphate_losses_simple:
            ion_entries.append("{}{}".format(immonium, phos_loss))
            
            # Add charge states for phosphate losses (removed charge 4)
            for charge in range(2, 4):
                ion_entries.append("{}{}^{}".format(immonium, phos_loss, charge))
            
            # Add combinations with standard losses
            for basic_loss in ["-H2O", "-NH3", "-CO"]:
                combined_loss = "{}{}".format(phos_loss, basic_loss)
                ion_entries.append("{}{}".format(immonium, combined_loss))
                
                # Add charge states for combined losses (removed charge 4)
                for charge in range(2, 4):
                    ion_entries.append("{}{}^{}".format(immonium, combined_loss, charge))
    
    return ion_entries

def write_ion_dictionary(filename="ion_dictionary.txt"):
    """Write the ion dictionary to a tab-separated file"""
    
    entries = generate_ion_dictionary()
    
    with open(filename, 'w') as f:
        # Write entries (NO HEADER COMMENTS to avoid parsing issues)
        for entry in entries:
            f.write(entry + "\n")
    
    print("Ion dictionary written to {}".format(filename))
    print("Total entries: {}".format(len(entries)))
    
    # Show examples and analysis
    print("\nExample entries:")
    print("B ions:", [e for e in entries if e.startswith('b')][:5])
    print("Y ions:", [e for e in entries if e.startswith('y')][:5])
    print("Precursor ions:", [e for e in entries if e.startswith('p')][:8])
    print("Internal ions:", [e for e in entries if e.startswith('m')][:5])
    print("IA variants:", [e for e in entries if e.startswith('IA')][:5])
    print("IY variants:", [e for e in entries if e.startswith('IY')][:8])
    print("Phosphate losses:", [e for e in entries if 'HPO' in e][:10])
    
    # Show comprehensive coverage
    print("\nIon type coverage:")
    b_ions = len([e for e in entries if e.startswith('b')])
    y_ions = len([e for e in entries if e.startswith('y')])
    p_ions = len([e for e in entries if e.startswith('p')])
    m_ions = len([e for e in entries if e.startswith('m')])
    
    # Count immonium variants
    total_immonium = len([e for e in entries if e.startswith('I')])
    base_immonium = len([e for e in entries if e.startswith('I') and '-' not in e and '+' not in e and '^' not in e])
    modified_immonium = len([e for e in entries if e.startswith('I') and ('-' in e or '+' in e) and '^' not in e])
    charged_immonium = len([e for e in entries if e.startswith('I') and '^' in e])
    
    print("  B ions: {}".format(b_ions))
    print("  Y ions: {}".format(y_ions))
    print("  Precursor ions: {}".format(p_ions))
    print("  Internal ions: {}".format(m_ions))
    print("  Base immonium ions: {}".format(base_immonium))
    print("  Modified immonium ions: {}".format(modified_immonium))
    print("  Charged immonium ions: {}".format(charged_immonium))
    print("  Total immonium ions: {}".format(total_immonium))
    print("  TOTAL IONS: {}".format(len(entries)))
    
    # Show phosphate-specific analysis
    print("\nPhosphate loss analysis:")
    single_phos = len([e for e in entries if any(loss in e for loss in ['-HPO3', '-H3PO4', '-H5PO5', '-H7PO6']) and not any(mult in e for mult in ['2HPO', '3HPO', '4HPO', '5HPO'])])
    multiple_phos = len([e for e in entries if any(mult in e for mult in ['2HPO', '3HPO', '4HPO', '5HPO'])])
    mixed_phos = len([e for e in entries if e.count('HPO') > 1 and not any(mult in e for mult in ['2HPO', '3HPO', '4HPO', '5HPO'])])
    combined_phos_basic = len([e for e in entries if 'HPO' in e and any(basic in e for basic in ['-H2O', '-NH3', '-CO'])])
    
    print("  Single phosphate losses: {}".format(single_phos))
    print("  Multiple phosphate losses: {}".format(multiple_phos))
    print("  Mixed phosphate losses: {}".format(mixed_phos))
    print("  Combined phosphate + basic losses: {}".format(combined_phos_basic))
    
    # Show some specific examples of complex modifications
    print("\nComplex phosphate modification examples:")
    complex_phos = [e for e in entries if 'HPO' in e and (e.count('-') > 1 or e.count('HPO') > 1)][:15]
    for mod in complex_phos:
        print("  {}".format(mod))
    
    # Validation checks
    print("\nValidation checks:")
    # Check for specific ions that were causing issues
    problem_ions = ['IY', 'IW', 'b1-HPO3', 'y1-2HPO3^2', 'p-H3PO4']
    for ion in problem_ions:
        if ion in entries:
            print("✓ {} found".format(ion))
        else:
            print("✗ {} NOT found".format(ion))

if __name__ == "__main__":
    write_ion_dictionary()