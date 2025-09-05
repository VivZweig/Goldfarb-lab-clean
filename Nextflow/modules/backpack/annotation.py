import pyopenms as oms
import annotator
import numpy as np
import utils
from math import isnan
import re as re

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

# Enhanced phosphate formula dictionary to handle multiple losses
PHOSPHATE_FORMULAS = {
    'HPO3': 'HPO3',
    'H3PO4': 'H3PO4', 
    'H2P2O6': 'H2P2O6',        # 2 * HPO3
    'H6P2O8': 'H6P2O8',        # 2 * H3PO4
    'H3P3O9': 'H3P3O9',        # 3 * HPO3
    'H9P3O12': 'H9P3O12',      # 3 * H3PO4
    'H4P4O12': 'H4P4O12',      # 4 * HPO3
    'H12P4O16': 'H12P4O16',    # 4 * H3PO4
    'H5P5O15': 'H5P5O15',      # 5 * HPO3
    'H15P5O20': 'H15P5O20',    # 5 * H3PO4
}
class annotation:
    
    def __init__(self, name, NL, NG, frag_z, frag_iso, error):
        self.name = name
        self.NL = NL
        self.NG = NG
        self.z = frag_z
        self.isotope = frag_iso
        self.error = error
        self._cached_mass = None
        self.length = None
        if self.name[0] in "abcxyz":
            self.length = int(self.name[1:])
        elif self.name[0] == "m":
            [start, end] = self.name[1:].split(":")
            self.length = 1 + int(end) - int(start)
        else:
            self.length = 1

    @classmethod  
    def from_entry(cls, entry, prec_z):
        if entry == "?": 
            return cls("?", None, None, None, None, None)
        
        if "/" in entry:
            error = float(entry.split("/")[-1][:-3])
            entry = entry.split("/")[0]
        else:
            error = 0.0
        
        # get fragment isotope
        isotope = entry.split("+")[-1]
        if isotope[-1] == "i":
            if isotope[:-1] == "":
                isotope = 1
            else:
                isotope = int(isotope[:-1])
            entry = "+".join(entry.split("+")[0:-1])
        else:
            isotope = 0
    
        # get fragment charge
        if "^" not in entry:
            z = 1
        else:
            z = int(entry.split("^")[1][0])
        entry = entry.split("^")[0]
        
        # get neutral gain
        if "+" in entry and not "-" in entry.split("+")[-1]:
            NG = entry.split("+")[1:]
            entry = entry.split("+")[0]
        else:
            NG = None
        
        # get neutral loss
        if "-" in entry:
            NL = entry.split("-")[1:]
            entry = entry.split("-")[0]
        else:
            NL = None
        
        # check if neutral gain was out of order
        if "+" in entry:
            NG = entry.split("+")[1:]
            entry = entry.split("+")[0]

        # get remaining name
        name = entry
        return annotation(name, NL, NG, z, isotope, error)
        
    def toString(self):
        if self.name == "?": return "?"
        out = self.getName()
        if self.isotope > 0:
            out += "+" 
            if self.isotope > 1:
                out += str(self.isotope)
            out += "i"
        if self.error is not None:
            out += "/" + "{:.1f}".format(self.error) + "ppm"
        return out
    
    def getName(self):
        if self.name == "?": return "?"
        out = self.name
        out += self.getNLString()
        if self.z > 1:
            out += "^"+str(self.z)
        return out
    
    def getIsoName(self):
        if self.name == "?": return "?"
        out = self.getName()
        if self.isotope > 0:
            out += "+" 
            if self.isotope > 1:
                out += str(self.isotope)
            out += "i"
        return out
    
    def getMonoMass(self, pep):
        frag_formula = self.getEmpiricalFormula(pep)
        
        # Use cached modified mass if available, otherwise use formula mass
        if self._cached_mass is not None:
            return self._cached_mass
        else:
            return frag_formula.getMonoWeight()
    
    def getMZ(self, pep):
        frag_formula = self.getEmpiricalFormula(pep)
        
        # Use cached modified mass if available, otherwise use formula mass
        if self._cached_mass is not None:
            mass_to_use = self._cached_mass
        else:
            mass_to_use = frag_formula.getMonoWeight()
        
        # Calculate m/z
        mz = (mass_to_use / self.z) + ((self.isotope * oms.Constants.C13C12_MASSDIFF_U) / self.z)
        
        return mz
    
    def isValidAnnot(self, pep):
        return "-" not in self.getEmpiricalFormula(pep).toString()
        
    def hasNL(self):
        return (self.NL and len(self.NL) > 0) or (self.NG and len(self.NG) > 0)
    
    def getType(self):
        if self.name[0] == "p": return "p"
        if self.name[0] == "b": return "b"
        if self.name[0] == "y": return "y"
        if self.name[0] == "m": return "m"
        if self.name[0] == "I": return "Imm"
        
    def getNLString(self):
        out = ""
        if self.NL:
            out += "-" + "-".join(self.NL)
        if self.NG:
            out += "+" + "+".join(self.NG)
        return out
    
    def _parse_phosphate_formula(self, phosphate_loss):
        """
        Parse phosphate loss strings to get the correct chemical formula.
        Handles formats like 'HPO3', '2HPO3', 'H3PO4', '2H3PO4', etc.
        """
        # Check if it's a predefined phosphate formula
        if phosphate_loss in PHOSPHATE_FORMULAS:
            return PHOSPHATE_FORMULAS[phosphate_loss]
        
        # Handle numbered phosphate losses (e.g., "2HPO3", "3H3PO4")
        match = re.match(r'^(\d+)(.+)$', phosphate_loss)
        if match:
            count = int(match.group(1))
            base_formula = match.group(2)
            
            if base_formula in PHOSPHATE_FORMULAS:
                # Calculate the multiplied formula
                base_emp_formula = oms.EmpiricalFormula(PHOSPHATE_FORMULAS[base_formula])
                result_formula = oms.EmpiricalFormula()
                
                # Multiply each element by the count
                for element, count_elem in base_emp_formula.getElementalComposition().items():
                    result_formula.setElementalComposition({element: count_elem * count})
                
                return result_formula.toString()
        
        # If not a recognized phosphate loss, return as-is for standard processing
        return phosphate_loss
    
    def getEmpiricalFormula(self, pep):
        # get elemental composition
        if self.name[0] == "p":
            frag_formula = pep.getFormula(oms.Residue.ResidueType.Full, self.z)
        elif self.name[0] in "abcxyz":
            length = int(self.name[1:])
            if self.name[0] == "a":
                frag_formula = pep.getPrefix(length).getFormula(oms.Residue.ResidueType.AIon, self.z)
            elif self.name[0] == "b":
                frag_formula = pep.getPrefix(length).getFormula(oms.Residue.ResidueType.BIon, self.z)
            elif self.name[0] == "c":
                frag_formula = pep.getPrefix(length).getFormula(oms.Residue.ResidueType.CIon, self.z)
            elif self.name[0] == "x":
                frag_formula = pep.getSuffix(length).getFormula(oms.Residue.ResidueType.XIon, self.z)
            elif self.name[0] == "y":
                frag_formula = pep.getSuffix(length).getFormula(oms.Residue.ResidueType.YIon, self.z)
            elif self.name[0] == "z":
                frag_formula = pep.getSuffix(length).getFormula(oms.Residue.ResidueType.ZIon, self.z)
        elif self.name[0] == "m":
            frag_start = int(self.name[1:].split(":")[0])
            frag_formula = pep.getSubsequence(frag_start, self.length).getFormula(oms.Residue.ResidueType.Internal, self.z)
        # deal with immonium
        else:
            frag_formula = oms.EmpiricalFormula(IMMONIUM_ION_FORMULA[self.name])
            frag_formula.setCharge(self.z)
        
        # Enhanced neutral loss/gain handling with better phosphate support
        if self.NL or self.NG:
            try:
                base_mass = frag_formula.getMonoWeight()
                
                # Subtract neutral losses
                if self.NL:
                    for nl in self.NL:
                        # Check if it's a phosphate loss first
                        if any(phos in nl for phos in ['HPO', 'H3PO4', 'H5PO5', 'H7PO6']):
                            formula_string = self._parse_phosphate_formula(nl)
                            nl_formula = oms.EmpiricalFormula(formula_string)
                            base_mass -= nl_formula.getMonoWeight()
                            #print("DEBUG: Applied phosphate loss {} -> {}, mass loss: {:.4f}".format(nl, formula_string, nl_formula.getMonoWeight()))
                        elif nl[0].isdigit():
                            # Handle numbered losses (e.g., "2H2O", "3NH3")
                            nl_count = int(re.search("^\d*", nl).group(0))
                            nl_base = nl[len(str(nl_count)):]
                            nl_formula = oms.EmpiricalFormula(nl_base)
                            base_mass -= nl_count * nl_formula.getMonoWeight()
                            #print("DEBUG: Applied {}x {} loss, total mass loss: {:.4f}".format(nl_count, nl_base, nl_count * nl_formula.getMonoWeight()))
                        else:
                            # Standard single losses (H2O, NH3, CO, etc.)
                            nl_formula = oms.EmpiricalFormula(nl)
                            base_mass -= nl_formula.getMonoWeight()
                
                # Add neutral gains
                if self.NG:
                    for ng in self.NG:
                        if ng[0].isdigit():
                            ng_count = int(re.search("^\d*", ng).group(0))
                            ng_base = ng[len(str(ng_count)):]
                            ng_formula = oms.EmpiricalFormula(ng_base)
                            base_mass += ng_count * ng_formula.getMonoWeight()
                        else:
                            ng_formula = oms.EmpiricalFormula(ng)
                            base_mass += ng_formula.getMonoWeight()
                
                # Store the modified mass
                self._cached_mass = base_mass
                
            except Exception as e:
                #print("Warning: Could not apply neutral losses/gains for {}: {}".format(self.getNLString(), e))
                self._cached_mass = None
        else:
            self._cached_mass = None
        
        return frag_formula

    def getTheoreticalIsotopeDistribution(self, pep, iso2efficiency):
        
        pep_formula = pep.getFormula()
        frag_formula = self.getEmpiricalFormula(pep)
        
        pep_iso_gen = oms.CoarseIsotopePatternGenerator(1+max(iso2efficiency.keys()))
        pep_iso_dist = pep_formula.getIsotopeDistribution(pep_iso_gen)
        
        weighted_frag_dist = np.zeros(1+max(iso2efficiency.keys()))
        
        if pep_formula.toString() == frag_formula.toString():
            for iso_index in range(len(pep_iso_dist.getContainer())):
                if iso_index in iso2efficiency:
                    weighted_frag_dist[iso_index] += pep_iso_dist.getContainer()[iso_index].getIntensity() * iso2efficiency[iso_index]
        
        else:
            for iso in iso2efficiency:
                igen = oms.CoarseIsotopePatternGenerator(1+iso)
                frag_iso_dist = frag_formula.getConditionalFragmentIsotopeDist(pep_formula, {iso}, igen)
                
                for iso_index in range(len(frag_iso_dist.getContainer())):
                    weighted_frag_dist[iso_index] += pep_iso_dist.getContainer()[iso].getIntensity() * iso2efficiency[iso] * frag_iso_dist.getContainer()[iso_index].getIntensity()
                    if isnan(weighted_frag_dist[iso_index]):
                        print(pep_formula.toString(), frag_formula.toString(), self.getIsoName(), pep.toString(), self.length)

        return weighted_frag_dist
    
    def getMostAbundantIsotope(self, pep, iso2efficiency):
        return utils.argmax(self.getTheoreticalIsotopeDistribution(pep, iso2efficiency))
    
    def getMostAbundantIsotopes(self, pep, iso2efficiency, threshold=0.8):
        isotope_dist = self.getTheoreticalIsotopeDistribution(pep, iso2efficiency)
        return [i for i, prob in enumerate(isotope_dist) if prob/max(isotope_dist) >= threshold]

class annotation_list:
    def __init__(self, annotations):
        self.entries = annotations
        
    def annotationString(self):
        if len(self.entries) == 0:
            return "?"
        elif len(self.entries) == 1 and self.entries[0].toString() == "?":
            return "?"
        return ",".join([annot.toString() for annot in self.entries])
    
    def annotationName(self):
        if len(self.entries) == 0:
            return "?"
        elif len(self.entries) == 1 and self.entries[0].toString() == "?":
            return "?"
        return ",".join([annot.getName() for annot in self.entries])
    
    def getBestEntry(self):
        if len(self.entries) == 0:
            return None
        sorted_entries = sorted(self.entries, key=lambda x: abs(x.error))
        current_best_error = sorted_entries[0].error
        current_best = sorted_entries[0]
        for i in range(1, len(sorted_entries)):
            if sorted_entries[i].error == current_best_error:
                if sorted_entries[i].name == "y1":
                    current_best = sorted_entries[i]
        return current_best