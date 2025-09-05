import pyopenms as oms
import pyopenms.Constants
import msp
import annotation
import utils
import math
import sys
import numpy as np
import random
import statistics
from copy import deepcopy
from collections import defaultdict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import PolynomialFeatures
from sklearn.linear_model import RANSACRegressor
from itertools import combinations_with_replacement

AAs = "ACDEFGHIKLMNPQRSTVWY"
TERMINAL_FRAG_TYPES = "aby"

IMMONIUM_ION_FORMULA = {
    'IA' : "C2H5N",
    'IC' : "C2H5NS",
    'IC(Carbamidomethyl)' : "C4H8N2OS",
    'ID' : "C3H5NO2",
    'IE' : "C4H7NO2",
    'IF' : "C8H9N",
    'IG' : "CH3N",
    'IH' : "C5H7N3",
    'II' : "C5H11N",
    'IK' : "C5H12N2",
    'IL' : "C5H11N",
    'IM' : "C4H9NS",
    'IM(Oxidation)' : "C4NOSH9",
    'IN' : "C3H6N2O",
    'IP' : "C4H7N",
    'IQ' : "C4H8N2O",
    'IR' : "C5H12N4",
    'IS' : "C2H5NO",
    'IT' : "C3H7NO",
    'IV' : "C4H9N",
    'IW' : "C10H10N2",
    'IY' : "C8H9NO"
}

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

# Enhanced phosphate loss definitions
PHOSPHATE_LOSSES = {
    'HPO3': 'HPO3',        # 79.9663 Da - Most common
    'H3PO4': 'H3PO4',      # 97.9769 Da - Phosphoric acid
    'H5PO5': 'H5PO5',      # 115.9875 Da - Hydrated phosphoric acid
    'H7PO6': 'H7PO6',      # 133.9981 Da - Dihydrated phosphoric acid
}

class annotator:
    def __init__(self):
        self.match2stats = defaultdict(list)
        for imm in IMMONIUM_ION_FORMULA:
            self.match2stats[imm] = [0, 0]
    
    def scanForIsotopes(self, scan, base_annot, error_tol, count_matches):
        # Make sure there aren't any negative elemental compositions
        if not base_annot.isValidAnnot(scan.peptide): return False
        annot_name = base_annot.getName()
        if annot_name not in self.match2stats:
            self.match2stats[annot_name] = [0, 0]
        
        main_isos = base_annot.getMostAbundantIsotopes(scan.peptide, scan.metaData.iso2eff, threshold=0.50)
        mono_mass = base_annot.getMonoMass(scan.peptide)
        # check if most abundant iso is present
        for iso in main_isos:
            mz = self.getMZ(mono_mass, base_annot.z, iso)
            isFound = self.annotatePeak(scan, base_annot, mz, iso, error_tol)
            if isFound:
                main_iso = iso
                break
        if isFound:
            # check smaller isotopes
            for iso in range(main_iso-1, -1, -1):
                mz = self.getMZ(mono_mass, base_annot.z, iso)
                if not self.annotatePeak(scan, base_annot, mz, iso, error_tol): break
            # check larger isotopes
            for iso in range(main_iso+1, scan.getMaxIsotope()+1):
                mz = self.getMZ(mono_mass, base_annot.z, iso)
                if not self.annotatePeak(scan, base_annot, mz, iso, error_tol): break
            
            if count_matches:
                self.match2stats[annot_name][0] += 1
        if count_matches:
            self.match2stats[annot_name][1] += 1
        
        return isFound
            
    def getModCount(self, peptide, mod, mod_aa):
        mod_count = 0
        for aa in peptide:
            if aa.getOneLetterCode() in mod_aa and aa.isModified() and aa.getModificationName() == mod:
                #print(aa.getModificationName()) # get rid of this later (just want to see what the mods look like)
                mod_count += 1
        return mod_count

    def getPhosphateCount(self, peptide_sequence):
        """Count phosphate modifications in the peptide sequence"""
        phosphate_count = 0
        for aa in peptide_sequence:
            if aa.isModified():
                try:
                    # Try to get modification mass
                    mod_mass = aa.getModification().getDiffMonoMass()
                    # Check if mass matches phosphorylation (79.9663 ± 0.01 Da)
                    if abs(mod_mass - 79.9663) < 0.01:
                        phosphate_count += 1
                        #print("DEBUG: Found phospho modification on {} mass: {}".format(aa.getOneLetterCode(), mod_mass))
                except:
                    # Fallback to name-based detection
                    mod_name = aa.getModificationName()
                    #print("DEBUG: Checking mod name: {}".format(mod_name))
                    if any(term in mod_name.lower() for term in ["phospho", "79.966"]):
                        phosphate_count += 1
        return phosphate_count

    def debugPhosphorylationSites(self, peptide):
        """Debug function to print detailed phosphorylation information"""
        #print("DEBUG: Full peptide sequence: {}".format(peptide.toString()))
        total_phospho = 0
        for i, aa in enumerate(peptide):
            if aa.isModified():
                mod_name = aa.getModificationName()
                try:
                    mod_mass = aa.getModification().getDiffMonoMass()
                    #print("DEBUG: Position {}: {} modified with {} (mass: {:.4f})".format(
                    #    i+1, aa.getOneLetterCode(), mod_name, mod_mass))
                    if abs(mod_mass - 79.9663) < 0.01:
                        total_phospho += 1
                except:
                    #print("DEBUG: Position {}: {} modified with {} (mass unknown)".format(
                    #    i+1, aa.getOneLetterCode(), mod_name))
                    if any(term in mod_name.lower() for term in ["phospho", "79.966"]):
                        total_phospho += 1
        
        #print("DEBUG: Total phosphorylation sites detected: {}".format(total_phospho))
        return total_phospho

    def generatePhosphateLossCombinations(self, max_phospho_sites, max_losses_per_site=2):
        """
        Generate all valid combinations of phosphate losses.
        
        Args:
            max_phospho_sites: Maximum number of phosphorylation sites in fragment
            max_losses_per_site: Maximum number of losses to try per phospho site
        
        Returns:
            List of neutral loss combinations to try
        """
        if max_phospho_sites == 0:
            return []
        
        loss_combinations = []
        base_losses = list(PHOSPHATE_LOSSES.keys())
        
        # FIXED: Generate combinations for each possible number of losses (1 to max_phospho_sites)
        # Allow up to max_phospho_sites losses (not limited by max_losses_per_site)
        for num_losses in range(1, max_phospho_sites + 1):
            # Generate all combinations with replacement
            for combo in combinations_with_replacement(base_losses, num_losses):
                # Count each loss type
                loss_counts = {}
                for loss in combo:
                    loss_counts[loss] = loss_counts.get(loss, 0) + 1
                
                # FIXED: Allow multiple losses up to the number of phospho sites
                total_losses = sum(loss_counts.values())
                if total_losses <= max_phospho_sites:
                    # Convert to list format expected by annotation system
                    nl_list = []
                    for loss_type, count in loss_counts.items():
                        if count == 1:
                            nl_list.append(loss_type)
                        else:
                            nl_list.append("{}{}".format(count, loss_type))
                    
                    loss_combinations.append(nl_list)
                    
                    # DEBUG: Print generated combinations
                    #print("DEBUG: Generated phosphate loss combination: {}".format(nl_list))
        
        #print("DEBUG: Total phosphate combinations generated: {}".format(len(loss_combinations)))
        return loss_combinations
    
    def generateBYFragments(self, peptide):
        terminal_fragments = []
        for frag_length in range(1, peptide.size()):
            anno = annotation.annotation("y"+str(frag_length), [], [], 0, 0, None)
            terminal_fragments.append([anno.getName(), anno])
            anno = annotation.annotation("b"+str(frag_length), [], [], 0, 0, None)
            terminal_fragments.append([anno.getName(), anno])
        
        # for potential phosphate modifications? (could be on the N and C terms)
        if peptide.hasNTerminalModification():
            anno = annotation.annotation("y"+str(peptide.size()), [], [], 0, 0, None)
            terminal_fragments.append([anno.getName(), anno])
        if peptide.hasCTerminalModification():
            anno = annotation.annotation("b"+str(peptide.size()), [], [], 0, 0, None)
            terminal_fragments.append([anno.getName(), anno])
            
        return terminal_fragments
    
    def generateIntFragments(self, peptide):
            terminal_fragments = []
            for frag_start in range(1, peptide.size()-1):
                for frag_end in range(frag_start+1, peptide.size()-1):
                    anno = annotation.annotation("m"+str(frag_start)+":"+str(frag_end), [], [], 0, 0, None)
                    terminal_fragments.append([anno.getName(), anno])
            return terminal_fragments
                

    def generateImmoniumFragments(self, peptide):
        immonium_fragments = set()
        for aa in peptide:
            if aa.isModified():
                if aa.getModificationName() == "Carbamidomethyl":
                    immonium_fragments.add('IC(Carbamidomethyl)')
                elif aa.getModificationName() == "Oxidation" and aa.getOneLetterCode() == "M":
                    immonium_fragments.add('IM(Oxidation)')
            immonium_fragments.add("I"+aa.getOneLetterCode())

        out_fragments = []
        for frag_name in immonium_fragments:
            annot = annotation.annotation(frag_name, [], [], 1, 0, None)
            out_fragments.append([frag_name, annot])
            for neutral_pairs in IMMONIUM_NLs[frag_name]:
                (NL, NG) = neutral_pairs
                annot = annotation.annotation(frag_name, NL, NG, 1, 0, None)
                out_fragments.append([frag_name, annot])
        
        return out_fragments
    
    def getMZ(self, mono_mass, z, iso):
        return (mono_mass + (pyopenms.Constants.C13C12_MASSDIFF_U * iso)) / z
    
    def annotatePeak(self, scan, base_annot, mz, iso, error_tol):
        if scan.metaData.lowMz <= mz and scan.metaData.highMz >= mz:
            index = scan.spectrum.findNearest(mz, utils.ppmToMass(error_tol, mz))

            if index > -1:
                obs_mz = scan.spectrum[index].getMZ()
                error_ppm = utils.getPPM(obs_mz, mz)
                
                annot_iso = deepcopy(base_annot)
                annot_iso.isotope = iso
                annot_iso.error = error_ppm
                
                '''
                # Enhanced logging for phosphate losses
                if annot_iso.NL and any(loss in str(annot_iso.NL) for loss in PHOSPHATE_LOSSES.keys()):
                    print("Found Phosphate NL: {} - {} (z={}, iso={}, error={:.2f}ppm)".format(
                        base_annot.getName(), annot_iso.NL, annot_iso.z, iso, error_ppm))
                elif annot_iso.NL:  # Other neutral losses
                    print("Found NL: {} - {} (z={}, iso={}, error={:.2f}ppm)".format(
                        base_annot.getName(), annot_iso.NL, annot_iso.z, iso, error_ppm))
                '''
                
                scan.annotations[index].entries.append(annot_iso)
                scan.mask[index] = 0
                return True
        elif iso == 0:
            scan.tmp_mask.append([mz, deepcopy(base_annot), 1])
        return False
    
    
    def annotateScan(self, scan, config, error_tol=30, count_matches=True):
        # DEBUG: Print peptide info
        #print("DEBUG: Processing peptide: {}".format(scan.peptide.toString()))
        total_phospho = self.debugPhosphorylationSites(scan.peptide)
        
        if config['immonium_ions']: 
            imm_fragments = self.generateImmoniumFragments(scan.peptide)
            for frag_name, annot in imm_fragments:
                isFound = self.scanForIsotopes(scan, annot, error_tol, count_matches)
            
        by_fragments = self.generateBYFragments(scan.peptide)
        for frag_name, annot in by_fragments:
            for z in range(1, 1+min(annot.length, scan.metaData.z)):
                # Create a fresh copy for each charge state
                base_annot = deepcopy(annot)
                base_annot.z = z
                base_annot.NL = []
                
                # Try base fragment first (no neutral losses)
                isFound = self.scanForIsotopes(scan, base_annot, error_tol, count_matches)
                
                # Only proceed with neutral losses if base fragment was found AND NLs are enabled
                if isFound and config['NLs']:
                    
                    # Try standard neutral losses (H2O, NH3, CO for b-ions)
                    h2o_annot = deepcopy(base_annot)
                    h2o_annot.NL = ["H2O"]
                    self.scanForIsotopes(scan, h2o_annot, error_tol, count_matches)
                    
                    nh3_annot = deepcopy(base_annot)
                    nh3_annot.NL = ["NH3"]
                    self.scanForIsotopes(scan, nh3_annot, error_tol, count_matches)
                    
                    # Try CO loss for b-ions
                    if frag_name[0] == "b":
                        co_annot = deepcopy(base_annot)
                        co_annot.NL = ["CO"]
                        self.scanForIsotopes(scan, co_annot, error_tol, count_matches)
                    
                    # ENHANCED PHOSPHATE LOSS HANDLING - ONLY IF BASE FRAGMENT FOUND
                    if frag_name[0] in "by":
                        # Get phosphorylation count for this specific fragment
                        if frag_name[0] == "b":
                            frag_phospho_count = self.getPhosphateCount(scan.peptide.getPrefix(base_annot.length))
                        elif frag_name[0] == "y":
                            frag_phospho_count = self.getPhosphateCount(scan.peptide.getSuffix(base_annot.length))
                        
                        # ONLY try phosphate losses if base fragment was found AND phospho sites exist
                        if frag_phospho_count > 0:
                            #print("DEBUG: Found {} phospho sites in {} fragment".format(frag_phospho_count, frag_name))
                            
                            # Generate all valid phosphate loss combinations
                            phosphate_combinations = self.generatePhosphateLossCombinations(frag_phospho_count)
                            
                            #print("DEBUG: Trying {} phosphate loss combinations for {}".format(
                            #    len(phosphate_combinations), frag_name))
                            
                            for loss_combo in phosphate_combinations:
                                phosphate_annot = deepcopy(base_annot)
                                phosphate_annot.NL = loss_combo
                                isPhosphateFound = self.scanForIsotopes(scan, phosphate_annot, error_tol, count_matches)
                                if isPhosphateFound:
                                    print("Successfully found phosphate loss {} for {}".format(
                                        loss_combo, frag_name))
                                
                                # Try combinations with standard losses only if phosphate loss was found
                                if isPhosphateFound:
                                    # Phosphate + H2O loss
                                    combo_annot = deepcopy(base_annot)
                                    combo_annot.NL = loss_combo + ["H2O"]
                                    isComboFound = self.scanForIsotopes(scan, combo_annot, error_tol, count_matches)
                                    if isComboFound:
                                        print("Found phosphate+H2O loss {} for {}".format(
                                            combo_annot.NL, frag_name))
                                    
                                    # Phosphate + NH3 loss
                                    combo_annot = deepcopy(base_annot)
                                    combo_annot.NL = loss_combo + ["NH3"]
                                    isComboFound = self.scanForIsotopes(scan, combo_annot, error_tol, count_matches)
                                    if isComboFound:
                                        print("Found phosphate+NH3 loss {} for {}".format(
                                            combo_annot.NL, frag_name))

        if config['precursor_ions']:   
            annot = annotation.annotation("p", [], [], 0, 0, None)
            for z in range(1, 1+scan.metaData.z):
                # Create a fresh copy for each charge state
                base_annot = deepcopy(annot)
                base_annot.z = z
                base_annot.NL = []
                
                # Try base precursor
                isFound = self.scanForIsotopes(scan, base_annot, error_tol, count_matches)
                
                # Only try precursor losses if base precursor was found
                if isFound and config['NLs']:  
                    # Standard losses for precursors
                    h2o_annot = deepcopy(base_annot)
                    h2o_annot.NL = ["H2O"]
                    self.scanForIsotopes(scan, h2o_annot, error_tol, count_matches)
                    
                    nh3_annot = deepcopy(base_annot)
                    nh3_annot.NL = ["NH3"]
                    self.scanForIsotopes(scan, nh3_annot, error_tol, count_matches)
                    
                    # Enhanced phosphate losses for precursors
                    if total_phospho > 0:
                        #print("DEBUG: Found {} phospho sites in precursor".format(total_phospho))
                        
                        # Generate all valid phosphate loss combinations for precursor
                        precursor_phosphate_combinations = self.generatePhosphateLossCombinations(total_phospho)
                        
                        #print("DEBUG: Trying {} phosphate loss combinations for precursor".format(
                        #    len(precursor_phosphate_combinations)))
                        
                        for loss_combo in precursor_phosphate_combinations:
                            phosphate_annot = deepcopy(base_annot)
                            phosphate_annot.NL = loss_combo
                            isPhosphateFound = self.scanForIsotopes(scan, phosphate_annot, error_tol, count_matches)
                            if isPhosphateFound:
                                #print("DEBUG: Successfully found phosphate loss {} for precursor".format(loss_combo))
                                
                                # Try combinations with standard losses
                                combo_annot = deepcopy(base_annot)
                                combo_annot.NL = loss_combo + ["H2O"]
                                self.scanForIsotopes(scan, combo_annot, error_tol, count_matches)
                                
                                combo_annot = deepcopy(base_annot)
                                combo_annot.NL = loss_combo + ["NH3"]
                                self.scanForIsotopes(scan, combo_annot, error_tol, count_matches)

        if config['internal_ions']:
            internal_fragments = self.generateIntFragments(scan.peptide)
            for frag_name, annot in internal_fragments:
                for z in range(1, 1+min(annot.length, scan.metaData.z)):
                    # Create a fresh copy for each charge state
                    base_annot = deepcopy(annot)
                    base_annot.z = z
                    base_annot.NL = []
                    
                    # Try base internal fragment
                    isFound = self.scanForIsotopes(scan, base_annot, error_tol, count_matches)
                    
                    # Only try single losses if base internal fragment was found
                    if isFound and config['NLs']:
                        h2o_annot = deepcopy(base_annot)
                        h2o_annot.NL = ["H2O"]
                        self.scanForIsotopes(scan, h2o_annot, error_tol, count_matches)
                        
                        co_annot = deepcopy(base_annot)
                        co_annot.NL = ["CO"]
                        self.scanForIsotopes(scan, co_annot, error_tol, count_matches)
                        
                        # Enhanced phosphate losses for internal fragments
                        # Note: For internal fragments, we need to determine phospho count differently
                        # This is more complex and depends on the specific internal fragment
                        # For now, we'll use a conservative approach
                        if total_phospho > 0:
                            # Try single phosphate losses only for internal fragments
                            for loss_type in PHOSPHATE_LOSSES.keys():
                                phosphate_annot = deepcopy(base_annot)
                                phosphate_annot.NL = [loss_type]
                                self.scanForIsotopes(scan, phosphate_annot, error_tol, count_matches)
        
        return scan

    def calibrateSpectrumOLS(self, scan, eps):
        # get median error
        ppms = []
        for i, annot_list in enumerate(scan.annotations):
            mz = scan.spectrum[i].getMZ()
            int = scan.spectrum[i].getIntensity()
            if (int <= 0): continue # skip masked ions
            for annot in annot_list.entries:
                mz_theo = annot.getMZ(scan.peptide)
                ppm = utils.getPPM(mz, mz_theo)
                ppms.append(ppm)
        
        if len(ppms) < 3: 
            return self.calibrateSpectrumMedian(scan, eps)
        
        eps_offset = statistics.median(ppms)
        
        # make all pairs within eps
        x = []
        y = []
        ppms = []
        for i, annot_list in enumerate(scan.annotations):
            mz = scan.spectrum[i].getMZ()
            int = scan.spectrum[i].getIntensity()
            if (int <= 0): continue # skip masked ions
            
            for annot in annot_list.entries:
                mz_theo = annot.getMZ(scan.peptide)
                ppm = utils.getPPM(mz, mz_theo)
                ppms.append(ppm)
                
                if abs(ppm - eps_offset) <= eps:
                    x.append(mz)
                    y.append(mz_theo)
                    
        # Need at least 6 points for 2nd degree polynomial with RANSAC
        if len(x) < 6:
            print("WARNING: Not enough points for OLS calibration: {} points, falling back to median".format(len(x)))
            return self.calibrateSpectrumMedian(scan, eps)

        # Convert to numpy arrays
        x = np.array(x).reshape(-1, 1)
        y = np.array(y)
        
        try:
            # Try RANSAC with more lenient parameters
            model = make_pipeline(
                PolynomialFeatures(2), 
                RANSACRegressor(
                    random_state=42,
                    #max_trials=1000,           # Increase max trials
                    #min_samples=0.5,           # Use 50% of data for fitting
                    #residual_threshold=None,   # Auto-determine threshold
                    #stop_probability=0.95      # Lower stop probability
                )
            )
            model.fit(x, y)
            
            # Apply calibration
            mzs, intensities = scan.spectrum.get_peaks()
            mzs = model.predict(np.array(mzs).reshape(-1, 1)).tolist()
            scan.spectrum.set_peaks([mzs, intensities])
            
            return scan
            
        except (ValueError, np.linalg.LinAlgError) as e:
            print("WARNING: RANSAC failed: {}, falling back to median calibration".format(e))
            return self.calibrateSpectrumMedian(scan, eps)
        
        except Exception as e:
            print("WARNING: Unexpected error in OLS calibration: {}, falling back to median".format(e))
            return self.calibrateSpectrumMedian(scan, eps)

    def calibrateSpectrumMedian(self, scan, eps):
        # get median error
        ppms = []
        #abs_diffs = []
        for i, annot_list in enumerate(scan.annotations):
            mz = scan.spectrum[i].getMZ()
            int = scan.spectrum[i].getIntensity()
            if (int <= 0): continue # skip masked ions
            for annot in annot_list.entries:
                mz_theo = annot.getMZ(scan.peptide)
                #abs_diff = mz - mz_theo
                ppm = utils.getPPM(mz, mz_theo)
                ppms.append(ppm)
                #abs_diffs.append(abs_diff)
                
        if len(ppms) == 0: return scan
        eps_offset = statistics.median(ppms)
        #abs_offset = statistics.median(abs_diffs)
        
        mzs, intensities = scan.spectrum.get_peaks()
        for i, annot_list in enumerate(scan.annotations):
            abs_offset = utils.ppmToMass(eps_offset, scan.spectrum[i].getMZ())
            mz = scan.spectrum[i].getMZ() - abs_offset
            if (intensities[i] <= 0): continue # skip masked ions
            mzs[i] = mz
        
        scan.spectrum.set_peaks([mzs, intensities])
        return scan