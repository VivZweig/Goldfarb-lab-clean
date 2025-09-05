import os
import sys
import msp
import yaml
import utils_unispec
import numpy as np


job_ID = int(sys.argv[1])
#################################################################################
with open(os.path.join(os.path.dirname(__file__), "config/mods.yaml"), 'r') as stream:
    mod_config = yaml.safe_load(stream)
with open(os.path.join(os.path.dirname(__file__), "config/data.yaml"), 'r') as stream:
    config = yaml.safe_load(stream)
D = utils_unispec.DicObj(config['ion_dictionary_path'], mod_config, config['seq_len'], config['chlim'])
#################################################################################

def rename_mods(pep, mod_string):
    """
    Convert modification strings from mass-based to name-based notation.
    """
    # Replace mass values with modification names
    for mass in mod_config["mods2"]:
        # Handle both "+mass" and "mass" formats
        mod_string = mod_string.replace("+" + mass, mod_config["mods2"][mass])
        mod_string = mod_string.replace(mass, mod_config["mods2"][mass])
    
    return mod_string

def processFile(files, dataset, mask_ppm_tol=50):
    
    # Create dataset outfile
    dataset_path = os.path.join(config['base_path'], config['dataset_path'])
    if not os.path.exists(dataset_path): os.makedirs(dataset_path)
    dataset_outfile = open(os.path.join(dataset_path, dataset + ".txt"), 'w')
    # Create position index outfile
    position_path = os.path.join(config['base_path'], config['position_path'])
    if not os.path.exists(position_path): os.makedirs(position_path)
    position_outfile = open(os.path.join(position_path, "fpos" + dataset + ".txt"), 'w')
    # Create label outfile
    label_path = os.path.join(config['base_path'], config['label_path'])
    if not os.path.exists(label_path): os.makedirs(label_path)
    label_outfile = open(os.path.join(label_path, dataset + "_labels.txt"), 'w')
    
    # Debug counters
    total_scans = 0
    filtered_empty_spectrum = 0
    filtered_zero_basepeak = 0
    filtered_max_length = 0
    filtered_min_length = 0
    filtered_max_charge = 0
    filtered_min_charge = 0
    filtered_modifications = 0
    filtered_insufficient_valid_peaks = 0
    scans_written = 0
    
    print(f"Processing {dataset} dataset...")
    print(f"Files to process: {files}")
    
    for file in files:
        print(f"Processing file: {file}")
        if not os.path.exists(file):
            print(f"ERROR: File does not exist: {file}")
            continue
            
        try:
            for scan_i, scan in enumerate(msp.read_msp_file(file)):
                total_scans += 1
                
                # Debug first few scans in detail
                if total_scans <= 5:
                    print(f"\nScan {total_scans} details:")
                    print(f"  Name: {scan.name}")
                    print(f"  Spectrum size: {scan.spectrum.size()}")
                    print(f"  Base peak intensity: {scan.getBasePeakIntensity()}")
                    print(f"  Peptide size: {scan.peptide.size()}")
                    print(f"  Charge: {scan.metaData.z}")
                    print(f"  Peptide: {scan.peptide.toUnmodifiedString()}")
                    print(f"  Mod string: {scan.getModString()}")
                
                # Check each filtering criterion
                if scan.spectrum.size() == 0:
                    filtered_empty_spectrum += 1
                    if total_scans <= 5: print("  FILTERED: Empty spectrum")
                    continue
                    
                if scan.getBasePeakIntensity() == 0:
                    filtered_zero_basepeak += 1
                    if total_scans <= 5: print("  FILTERED: Zero base peak intensity")
                    continue
                
                if scan.peptide.size() > config['peptide_criteria']['max_length']:
                    filtered_max_length += 1
                    if total_scans <= 5: print(f"  FILTERED: Peptide too long ({scan.peptide.size()} > {config['peptide_criteria']['max_length']})")
                    continue
                    
                if scan.peptide.size() < config['peptide_criteria']['min_length']:
                    filtered_min_length += 1
                    if total_scans <= 5: print(f"  FILTERED: Peptide too short ({scan.peptide.size()} < {config['peptide_criteria']['min_length']})")
                    continue
                    
                if scan.metaData.z > config['peptide_criteria']['max_charge']:
                    filtered_max_charge += 1
                    if total_scans <= 5: print(f"  FILTERED: Charge too high ({scan.metaData.z} > {config['peptide_criteria']['max_charge']})")
                    continue
                    
                if scan.metaData.z < config['peptide_criteria']['min_charge']:
                    filtered_min_charge += 1
                    if total_scans <= 5: print(f"  FILTERED: Charge too low ({scan.metaData.z} < {config['peptide_criteria']['min_charge']})")
                    continue
                
                pep = scan.peptide.toUnmodifiedString()
                mod_string = rename_mods(pep, scan.getModString())
                
                # Check modification exclusions
                excluded_mods = [mod for mod in config['peptide_criteria']['modifications_exclude'] if mod in mod_string]
                if excluded_mods:
                    filtered_modifications += 1
                    if total_scans <= 5: print(f"  FILTERED: Contains excluded modification(s): {excluded_mods}")
                    continue

                if total_scans <= 5: print("  PASSED: Initial filtering")

                # Continue with peak counting and processing...
                num_peaks = 0
                for i, [annot_list, peak] in enumerate(zip(scan.annotations, scan.spectrum)):
                    if len(annot_list.entries) == 1:
                        annot = annot_list.entries[0]
                        annot_name = annot.getName()
                        if annot_name in D.ion2index:
                            num_peaks += 1
                    elif len(annot_list.entries) > 1:
                        for annot in annot_list.entries:
                            annot_name = annot.getName()
                            if annot_name in D.ion2index:
                                num_peaks += 1
                    else:
                        num_peaks += 1
                
                # Write the scan name and observed peaks
                lines = []
                num_valid = 0
                
                lines.append("NAME: %s|%s|%d|%.2f|%.1f|%.1f|%.7f|%d\n"%(pep, mod_string, scan.metaData.z, float(scan.metaData.key2val["NCE_aligned"]), scan.metaData.lowMz, scan.metaData.highMz, scan.metaData.LOD, num_peaks))
                
                for i, [annot_list, peak] in enumerate(zip(scan.annotations, scan.spectrum)):
                    norm_int = peak.getIntensity()
                    if len(annot_list.entries) == 1:
                        annot = annot_list.entries[0]
                        annot_name = annot.getName()
                        if annot_name not in D.ion2index:
                            continue
                            
                        if norm_int == 0 and scan.mask[i] == "1":
                            lines.append('%s %d %.4f %.5f %s\n'%(annot.getIsoName(), D.ion2index[annot_name], annot.getMZ(scan.peptide), norm_int, scan.mask[i]))
                        elif abs(annot.error) <= mask_ppm_tol :
                            lines.append('%s %d %.4f %.5f %s\n'%(annot.getIsoName(), D.ion2index[annot_name], annot.getMZ(scan.peptide), norm_int, scan.mask[i]))
                            num_valid += 1
                        else:
                            lines.append('%s %d %.4f %.5f %s\n'%(annot.getIsoName(), D.ion2index[annot_name], annot.getMZ(scan.peptide), norm_int, "4"))
                    elif len(annot_list.entries) > 1:
                        for annot in annot_list.entries:
                            annot_name = annot.getName()
                            if annot_name not in D.ion2index:
                                continue
                            lines.append('%s %s %.4f %.5f %s\n'%(annot.getIsoName(), str(D.ion2index[annot_name]), peak.getMZ(), norm_int, "5"))
                    else:
                        lines.append('%s %d %.4f %.5f %s\n'%("?", -1, peak.getMZ(), peak.getIntensity(), "0"))
                
                if total_scans <= 5: print(f"  Valid peaks found: {num_valid}")
                        
                if num_valid >= 2:
                    # write label
                    '''
                    if hasattr(scan.metaData, 'rawOvFtT'):
                        weight = np.sqrt(scan.metaData.purity * scan.metaData.rawOvFtT)
                    else:
                        weight = np.sqrt(scan.metaData.purity)

                    '''
                    # label_outfile.write(rename_mods(pep, scan.name) + "_%.2f"%(weight) + "\n")
                    label_outfile.write(rename_mods(pep, scan.name) + "\n")

                    
                    position_outfile.write("%d "%dataset_outfile.tell())
                    for line in lines:
                        dataset_outfile.write(line)
                    scans_written += 1
                    
                    if total_scans <= 5: print("  WRITTEN: Scan written to output")
                else:
                    filtered_insufficient_valid_peaks += 1
                    if total_scans <= 5: print(f"  FILTERED: Insufficient valid peaks ({num_valid} < 2)")
                
                # Show progress for larger datasets
                if total_scans % 1000 == 0:
                    print(f"  Processed {total_scans} scans, written {scans_written}...")
                    
        except Exception as e:
            print(f"ERROR processing file {file}: {e}")
            import traceback
            traceback.print_exc()
    
    # Print final summary
    print(f"\n{dataset.upper()} DATASET SUMMARY:")
    print(f"Total scans processed: {total_scans}")
    print(f"Scans written: {scans_written}")
    print(f"\nFiltering breakdown:")
    print(f"  Empty spectrum: {filtered_empty_spectrum}")
    print(f"  Zero base peak: {filtered_zero_basepeak}")
    print(f"  Peptide too long: {filtered_max_length}")
    print(f"  Peptide too short: {filtered_min_length}")
    print(f"  Charge too high: {filtered_max_charge}")
    print(f"  Charge too low: {filtered_min_charge}")
    print(f"  Excluded modifications: {filtered_modifications}")
    print(f"  Insufficient valid peaks (<2): {filtered_insufficient_valid_peaks}")
    print(f"  Success rate: {scans_written/total_scans*100:.1f}%" if total_scans > 0 else "No scans processed")
    
    # Close files
    dataset_outfile.close()
    position_outfile.close()
    label_outfile.close()

                
###############################################################################
############################# Main part of script #############################
###############################################################################


# Process datasets
if job_ID == 1:
    processFile([config['test_files']], 'test', 15)
elif job_ID == 2:
    processFile([config['val_files']], 'val', 15)
elif job_ID == 3:
    processFile([config['train_files']], 'train', 15)
    #processFile([config['interp_files'], config['train_files']], 'train', 15)