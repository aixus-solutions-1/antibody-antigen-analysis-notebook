"""
Antibody-Antigen Structural Analysis Module
Ported from the Jupyter notebook for web API use
"""

import warnings
warnings.filterwarnings('ignore')

from Bio.PDB import PDBParser, PDBIO, Select, Superimposer, MMCIFParser
from Bio.PDB.NeighborSearch import NeighborSearch
from Bio.Align import PairwiseAligner
import freesasa
import pandas as pd
import numpy as np
from pathlib import Path
from collections import defaultdict
import tempfile
import os
from typing import Dict, List, Tuple, Optional, Any

# Constants
HYDROPHOBIC_RESIDUES = {'ALA', 'VAL', 'ILE', 'LEU', 'MET', 'PHE', 'TRP', 'PRO', 'TYR'}
AROMATIC_RESIDUES = {'PHE', 'TRP', 'TYR', 'HIS'}

H_BOND_DONORS = {
    'ALL': {'N'},
    'ARG': {'NE', 'NH1', 'NH2', 'NE1', 'NE2'},
    'ASN': {'ND2', 'ND1'}, 'CYS': {'SG'}, 'GLN': {'NE2', 'NE1'},
    'HIS': {'ND1', 'NE2'}, 'LYS': {'NZ'}, 'SER': {'OG'},
    'THR': {'OG1'}, 'TRP': {'NE1'}, 'TYR': {'OH'},
    'HOH': {'O'}, 'WAT': {'O'}
}

H_BOND_ACCEPTORS = {
    'ALL': {'O', 'OXT'},
    'ASN': {'OD1', 'OD2'}, 'ASP': {'OD1', 'OD2'}, 'CYS': {'SG'},
    'GLN': {'OE1', 'OE2'}, 'GLU': {'OE1', 'OE2'}, 'HIS': {'ND1', 'NE2'},
    'MET': {'SD'}, 'SER': {'OG'}, 'THR': {'OG1'}, 'TYR': {'OH'},
    'HOH': {'O'}, 'WAT': {'O'}
}

KABAT_CDR_RANGES = {
    'Heavy': {'CDR1': (31, 35), 'CDR2': (50, 65), 'CDR3': (95, 102)},
    'Light': {'CDR1': (24, 34), 'CDR2': (50, 56), 'CDR3': (89, 97)}
}

INTERACTION_COLORS = {
    'Strong H-bond': '#FF0000',
    'H-bond': '#FF6666',
    'Weak H-bond': '#FFB3B3',
    'Salt bridge': '#0000FF',
    'Pi-Pi interaction': '#800080',
    'Hydrophobic': '#90EE90',
    'Van der Waals': '#808080',
    'Close contact': '#C0C0C0',
    'Distant contact': '#E0E0E0',
    'No interaction': '#F5F5F5'
}

INTERACTION_VALUES = {
    'Strong H-bond': 4.0,
    'H-bond': 3.0,
    'Weak H-bond': 2.5,
    'Salt bridge': 2.0,
    'Pi-Pi interaction': 1.5,
    'Hydrophobic': 1.0,
    'Van der Waals': 0.5,
    'Close contact': 0.3,
    'Distant contact': 0.1
}

INTERACTION_PRIORITY = [
    'Strong H-bond', 'H-bond', 'Weak H-bond', 'Salt bridge',
    'Pi-Pi interaction', 'Hydrophobic', 'Van der Waals',
    'Close contact', 'Distant contact'
]


def canonical_category(interaction_type: str) -> str:
    """Normalize interaction type string to canonical category for color/strength mapping"""
    if not interaction_type:
        return 'No interaction'
    
    itype = interaction_type.lower()
    
    if 'strong' in itype and 'h-bond' in itype:
        return 'Strong H-bond'
    elif 'weak' in itype and 'h-bond' in itype:
        return 'Weak H-bond'
    elif 'h-bond' in itype or 'hydrogen' in itype:
        return 'H-bond'
    elif 'salt' in itype or 'ionic' in itype:
        return 'Salt bridge'
    elif 'pi-pi' in itype or 'π-π' in itype or 'aromatic' in itype:
        return 'Pi-Pi interaction'
    elif 'hydrophobic' in itype:
        return 'Hydrophobic'
    elif 'van der waals' in itype or 'vdw' in itype:
        return 'Van der Waals'
    elif 'close' in itype:
        return 'Close contact'
    elif 'distant' in itype:
        return 'Distant contact'
    
    return 'Distant contact'


def get_interaction_color(interaction_type: str) -> str:
    """Get color for an interaction type"""
    category = canonical_category(interaction_type)
    return INTERACTION_COLORS.get(category, INTERACTION_COLORS['No interaction'])


def get_interaction_strength(interaction_type: str) -> float:
    """Get strength value for an interaction type"""
    category = canonical_category(interaction_type)
    return INTERACTION_VALUES.get(category, 0.0)


def get_primary_interaction_type(interaction_types: List[str]) -> str:
    """Get the primary (highest priority) interaction type from a list"""
    if not interaction_types:
        return 'No interaction'
    
    for priority_type in INTERACTION_PRIORITY:
        for itype in interaction_types:
            if canonical_category(itype) == priority_type:
                return priority_type
    
    return canonical_category(interaction_types[0]) if interaction_types else 'No interaction'


def get_interaction_breakdown(interaction_types: List[str]) -> Dict[str, Any]:
    """Get a breakdown of interaction types with colors and strengths"""
    if not interaction_types:
        return {
            'primary_type': 'No interaction',
            'primary_color': INTERACTION_COLORS['No interaction'],
            'max_strength': 0.0,
            'categories': {},
            'colors': []
        }
    
    category_counts = defaultdict(int)
    for itype in interaction_types:
        category = canonical_category(itype)
        category_counts[category] += 1
    
    primary_type = get_primary_interaction_type(interaction_types)
    max_strength = max(get_interaction_strength(itype) for itype in interaction_types)
    
    sorted_categories = sorted(
        category_counts.items(),
        key=lambda x: (INTERACTION_VALUES.get(x[0], 0), x[1]),
        reverse=True
    )
    
    colors = []
    for category, count in sorted_categories:
        colors.append({
            'category': category,
            'color': INTERACTION_COLORS.get(category, '#E0E0E0'),
            'count': count,
            'strength': INTERACTION_VALUES.get(category, 0.0)
        })
    
    return {
        'primary_type': primary_type,
        'primary_color': INTERACTION_COLORS.get(primary_type, '#E0E0E0'),
        'max_strength': max_strength,
        'categories': dict(category_counts),
        'colors': colors
    }

AA_3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}

# Kyte-Doolittle hydrophobicity scale
HYDROPHOBICITY_SCALE = {
    'ILE': 4.5, 'VAL': 4.2, 'LEU': 3.8, 'PHE': 2.8, 'CYS': 2.5,
    'MET': 1.9, 'ALA': 1.8, 'GLY': -0.4, 'THR': -0.7, 'SER': -0.8,
    'TRP': -0.9, 'TYR': -1.3, 'PRO': -1.6, 'HIS': -3.2, 'GLU': -3.5,
    'GLN': -3.5, 'ASP': -3.5, 'ASN': -3.5, 'LYS': -3.9, 'ARG': -4.5
}


class ChainSelect(Select):
    def __init__(self, chain_list):
        self.chain_list = chain_list
    def accept_chain(self, chain):
        return chain.id in self.chain_list


def is_water_or_solvent(residue_name: str) -> bool:
    water_names = {'HOH', 'WAT', 'H2O', 'DOD', 'SOL', 'TIP', 'TIP3', 'TIP4'}
    return residue_name.strip().upper() in water_names


def get_atoms_by_chains(structure, chain_ids: List[str], exclude_water: bool = True) -> List:
    atoms = []
    for atom in structure.get_atoms():
        try:
            chain_id = atom.parent.parent.id
            res_name = atom.parent.resname
            if chain_id in chain_ids:
                if exclude_water and is_water_or_solvent(res_name):
                    continue
                atoms.append(atom)
        except (AttributeError, KeyError):
            continue
    return atoms


def save_chains(structure, chains: List[str], output_path: str):
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(output_path), ChainSelect(chains))


def is_h_bond_donor(atom) -> bool:
    res_name = atom.parent.resname.strip()
    atom_name = atom.name.strip()
    if atom_name in H_BOND_DONORS.get('ALL', set()):
        return True
    if res_name in H_BOND_DONORS and atom_name in H_BOND_DONORS[res_name]:
        return True
    return False


def is_h_bond_acceptor(atom) -> bool:
    res_name = atom.parent.resname.strip()
    atom_name = atom.name.strip()
    if atom_name in H_BOND_ACCEPTORS.get('ALL', set()):
        return True
    if res_name in H_BOND_ACCEPTORS and atom_name in H_BOND_ACCEPTORS[res_name]:
        return True
    return False


def parse_structure(file_path: str, structure_id: str = "structure"):
    """Parse PDB or mmCIF file"""
    file_path = str(file_path)
    if file_path.endswith('.cif'):
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)
    return parser.get_structure(structure_id, file_path)


def get_chain_info(structure) -> List[Dict]:
    """Get information about all chains in the structure"""
    chains = []
    for model in structure:
        for chain in model:
            residue_count = sum(1 for r in chain if r.id[0] == ' ')
            atom_count = sum(1 for _ in chain.get_atoms())
            chains.append({
                'chain_id': chain.id,
                'residue_count': residue_count,
                'atom_count': atom_count
            })
        break  # Only first model
    return chains


def extract_chain_sequence(structure, chain_id: str) -> Dict[int, Tuple[str, str]]:
    """Extract sequence from a chain"""
    sequence_dict = {}
    try:
        for model in structure:
            if chain_id in [c.id for c in model]:
                chain = model[chain_id]
                for residue in chain:
                    if residue.id[0] == ' ':
                        res_num = residue.id[1]
                        res_name_3 = residue.resname.strip()
                        res_name_1 = AA_3TO1.get(res_name_3, 'X')
                        sequence_dict[res_num] = (res_name_3, res_name_1)
                break
    except Exception as e:
        print(f"Warning: Error extracting sequence for chain {chain_id}: {e}")
    return sequence_dict


def get_interactions_enhanced(structure, antibody_chains: List[str], 
                              antigen_chains: List[str], cutoff: float = 5.0) -> pd.DataFrame:
    """Get all atomic interactions between antibody and antigen"""
    ab_atoms = get_atoms_by_chains(structure, antibody_chains, exclude_water=True)
    ag_atoms = get_atoms_by_chains(structure, antigen_chains, exclude_water=True)
    
    if not ab_atoms or not ag_atoms:
        return pd.DataFrame()
    
    ns = NeighborSearch(ag_atoms)
    interactions = []
    
    for ab_atom in ab_atoms:
        nearby = ns.search(ab_atom.coord, cutoff, level='A')
        for ag_atom in nearby:
            distance = ab_atom - ag_atom
            ab_res = ab_atom.parent
            ag_res = ag_atom.parent
            
            interactions.append({
                'ab_chain': ab_res.parent.id,
                'ab_residue': ab_res.resname,
                'ab_position': ab_res.id[1],
                'ab_atom': ab_atom.name,
                'ab_element': ab_atom.element,
                'ab_is_donor': is_h_bond_donor(ab_atom),
                'ab_is_acceptor': is_h_bond_acceptor(ab_atom),
                'ag_chain': ag_res.parent.id,
                'ag_residue': ag_res.resname,
                'ag_position': ag_res.id[1],
                'ag_atom': ag_atom.name,
                'ag_element': ag_atom.element,
                'ag_is_donor': is_h_bond_donor(ag_atom),
                'ag_is_acceptor': is_h_bond_acceptor(ag_atom),
                'distance': round(distance, 2)
            })
    
    return pd.DataFrame(interactions)


def classify_interaction_type(row: pd.Series) -> str:
    """Classify the type of interaction based on atoms and distance"""
    distance = row['distance']
    
    if distance <= 3.5:
        is_hb_ab_to_ag = row['ab_is_donor'] and row['ag_is_acceptor']
        is_hb_ag_to_ab = row['ag_is_donor'] and row['ab_is_acceptor']
        if is_hb_ab_to_ag or is_hb_ag_to_ab:
            strength = "Strong " if distance <= 3.0 else ""
            if is_hb_ab_to_ag and is_hb_ag_to_ab:
                return f'{strength}H-bond (Bidirectional)'
            elif is_hb_ab_to_ag:
                return f'{strength}H-bond (Ab->Ag)'
            else:
                return f'{strength}H-bond (Ag->Ab)'
    
    elif distance <= 4.0:
        is_hb_ab_to_ag = row['ab_is_donor'] and row['ag_is_acceptor']
        is_hb_ag_to_ab = row['ag_is_donor'] and row['ab_is_acceptor']
        if is_hb_ab_to_ag or is_hb_ag_to_ab:
            if is_hb_ab_to_ag and is_hb_ag_to_ab:
                return 'Weak H-bond (Bidirectional)'
            elif is_hb_ab_to_ag:
                return 'Weak H-bond (Ab->Ag)'
            else:
                return 'Weak H-bond (Ag->Ab)'
    
    if distance <= 4.0:
        charged_res = {'ARG', 'LYS', 'ASP', 'GLU', 'HIS'}
        if row['ab_residue'] in charged_res and row['ag_residue'] in charged_res:
            positive = {'ARG', 'LYS', 'HIS'}
            ab_charge = row['ab_residue'] in positive
            ag_charge = row['ag_residue'] in positive
            if ab_charge != ag_charge:
                return 'Salt bridge'
    
    if 3.5 <= distance <= 6.0:
        if row['ab_residue'] in AROMATIC_RESIDUES and row['ag_residue'] in AROMATIC_RESIDUES:
            aromatic_atoms = {'CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ', 'CE3', 'CZ2', 'CZ3', 'CH2'}
            if row['ab_atom'] in aromatic_atoms and row['ag_atom'] in aromatic_atoms:
                return 'Pi-Pi interaction'
    
    if 3.5 <= distance <= 5.0:
        if row['ab_residue'] in HYDROPHOBIC_RESIDUES and row['ag_residue'] in HYDROPHOBIC_RESIDUES:
            if row['ab_element'] == 'C' and row['ag_element'] == 'C':
                return 'Hydrophobic'
    
    if 3.0 <= distance <= 4.0:
        return 'Van der Waals'
    if distance < 3.0:
        return 'Close contact'
    return 'Distant contact'


def get_interaction_summary(interactions_df: pd.DataFrame) -> pd.DataFrame:
    """Summarize interactions at the residue pair level"""
    if interactions_df.empty:
        return pd.DataFrame()
    
    interactions_df = interactions_df.copy()
    interactions_df['interaction_type'] = interactions_df.apply(classify_interaction_type, axis=1)
    
    residue_keys = ['ab_chain', 'ab_residue', 'ab_position', 'ag_chain', 'ag_residue', 'ag_position']
    grouped = interactions_df.groupby(residue_keys)
    
    summary_agg = grouped.agg(
        min_distance=('distance', 'min'),
        num_atomic_contacts=('ab_atom', 'count'),
        interaction_types=('interaction_type', lambda x: list(x.value_counts().index))
    ).reset_index()
    
    def get_primary_interaction(types):
        priority = ['Strong H-bond', 'H-bond', 'Weak H-bond', 'Salt bridge',
                   'Pi-Pi interaction', 'Hydrophobic', 'Van der Waals', 
                   'Close contact', 'Distant contact']
        for p in priority:
            for t in types:
                if p in t:
                    return t
        return types[0] if types else 'Unknown'
    
    summary_agg['primary_interaction'] = summary_agg['interaction_types'].apply(get_primary_interaction)
    
    return summary_agg.sort_values('min_distance')


def calculate_sasa(pdb_path: str) -> float:
    """Calculate SASA using FreeSASA"""
    structure = freesasa.Structure(str(pdb_path))
    result = freesasa.calc(structure)
    return result.totalArea()


def calculate_bsa(structure, antibody_chains: List[str], antigen_chains: List[str]) -> Dict[str, float]:
    """Calculate buried surface area between antibody and antigen"""
    with tempfile.NamedTemporaryFile(mode='w', suffix='.pdb', delete=False) as tmp:
        complex_file = tmp.name
        save_chains(structure, antibody_chains + antigen_chains, complex_file)
    
    with tempfile.NamedTemporaryFile(mode='w', suffix='.pdb', delete=False) as tmp:
        ab_file = tmp.name
        save_chains(structure, antibody_chains, ab_file)
    
    with tempfile.NamedTemporaryFile(mode='w', suffix='.pdb', delete=False) as tmp:
        ag_file = tmp.name
        save_chains(structure, antigen_chains, ag_file)
    
    try:
        sasa_complex = calculate_sasa(complex_file)
        sasa_antibody = calculate_sasa(ab_file)
        sasa_antigen = calculate_sasa(ag_file)
        
        bsa = (sasa_antibody + sasa_antigen - sasa_complex) / 2.0
        
        return {
            'BSA': round(bsa, 2),
            'SASA_complex': round(sasa_complex, 2),
            'SASA_antibody': round(sasa_antibody, 2),
            'SASA_antigen': round(sasa_antigen, 2)
        }
    finally:
        for f in [complex_file, ab_file, ag_file]:
            try:
                os.unlink(f)
            except:
                pass


def calculate_nonpolar_contacts(interactions_df: pd.DataFrame) -> Dict[Tuple[str, int], int]:
    """Calculate nonpolar contacts using vectorized operations"""
    if interactions_df.empty:
        return {}
    
    mask = (
        interactions_df['ab_residue'].isin(HYDROPHOBIC_RESIDUES) &
        interactions_df['ag_residue'].isin(HYDROPHOBIC_RESIDUES) &
        (interactions_df['ab_element'] == 'C') &
        (interactions_df['ag_element'] == 'C') &
        (interactions_df['distance'] <= 5.0)
    )
    
    hydrophobic_contacts = interactions_df[mask]
    
    if hydrophobic_contacts.empty:
        return {}
    
    ab_counts = hydrophobic_contacts.groupby(['ab_chain', 'ab_position']).size()
    ag_counts = hydrophobic_contacts.groupby(['ag_chain', 'ag_position']).size()
    
    nonpolar_contacts = {}
    
    for (chain, pos), count in ab_counts.items():
        nonpolar_contacts[(chain, pos)] = count
    
    for (chain, pos), count in ag_counts.items():
        key = (chain, pos)
        if key in nonpolar_contacts:
            nonpolar_contacts[key] += count
        else:
            nonpolar_contacts[key] = count
    
    return nonpolar_contacts


def calculate_rmsd(structure1, structure2, chain_ids: List[str]) -> Optional[float]:
    """Calculate RMSD between two structures for specified chains"""
    try:
        atoms1 = []
        atoms2 = []
        
        for model in structure1:
            for chain_id in chain_ids:
                if chain_id in [c.id for c in model]:
                    chain = model[chain_id]
                    for residue in chain:
                        if residue.id[0] == ' ':
                            for atom in residue:
                                if atom.name == 'CA':
                                    atoms1.append(atom)
            break
        
        for model in structure2:
            for chain_id in chain_ids:
                if chain_id in [c.id for c in model]:
                    chain = model[chain_id]
                    for residue in chain:
                        if residue.id[0] == ' ':
                            for atom in residue:
                                if atom.name == 'CA':
                                    atoms2.append(atom)
            break
        
        if len(atoms1) != len(atoms2) or len(atoms1) == 0:
            return None
        
        super_imposer = Superimposer()
        super_imposer.set_atoms(atoms1, atoms2)
        
        return round(super_imposer.rms, 3)
    except Exception as e:
        print(f"RMSD calculation error: {e}")
        return None


def get_b_factors(structure, chain_ids: List[str]) -> Dict[str, Any]:
    """Get B-factor statistics for specified chains"""
    b_factors = []
    residue_b_factors = {}
    
    for model in structure:
        for chain_id in chain_ids:
            if chain_id in [c.id for c in model]:
                chain = model[chain_id]
                for residue in chain:
                    if residue.id[0] == ' ':
                        res_b_factors = [atom.bfactor for atom in residue]
                        if res_b_factors:
                            avg_b = np.mean(res_b_factors)
                            residue_b_factors[f"{chain_id}:{residue.id[1]}"] = round(avg_b, 2)
                            b_factors.extend(res_b_factors)
        break
    
    if not b_factors:
        return {'mean': 0, 'std': 0, 'min': 0, 'max': 0, 'residue_b_factors': {}}
    
    return {
        'mean': round(np.mean(b_factors), 2),
        'std': round(np.std(b_factors), 2),
        'min': round(np.min(b_factors), 2),
        'max': round(np.max(b_factors), 2),
        'residue_b_factors': residue_b_factors
    }


def identify_cdr_regions(sequence_dict: Dict[int, Tuple[str, str]], 
                         chain_type: str = 'Heavy') -> Dict[int, str]:
    """Identify CDR regions based on Kabat numbering"""
    cdr_ranges = KABAT_CDR_RANGES
    if chain_type not in cdr_ranges:
        chain_type = 'Heavy'
    
    cdr_map = {}
    for pos in sequence_dict.keys():
        region = 'Framework'
        for cdr_name, (start, end) in cdr_ranges[chain_type].items():
            if start <= pos <= end:
                region = cdr_name
                break
        cdr_map[pos] = region
    return cdr_map


def get_cdr_sequences(structure, chain_id: str, chain_type: str = 'Heavy') -> Dict[str, str]:
    """Extract CDR sequences from an antibody chain"""
    sequence_dict = extract_chain_sequence(structure, chain_id)
    cdr_map = identify_cdr_regions(sequence_dict, chain_type)
    
    cdr_sequences = {'CDR1': '', 'CDR2': '', 'CDR3': ''}
    
    for pos in sorted(sequence_dict.keys()):
        region = cdr_map.get(pos, 'Framework')
        if region in cdr_sequences:
            _, aa1 = sequence_dict[pos]
            cdr_sequences[region] += aa1
    
    return cdr_sequences


def calculate_interface_hydrophobicity(structure, antibody_chains: List[str], 
                                       antigen_chains: List[str],
                                       interaction_summary: pd.DataFrame) -> Dict[str, float]:
    """Calculate hydrophobicity of the interface"""
    if interaction_summary.empty:
        return {'antibody_interface': 0, 'antigen_interface': 0, 'combined': 0}
    
    ab_residues = interaction_summary[['ab_chain', 'ab_residue', 'ab_position']].drop_duplicates()
    ag_residues = interaction_summary[['ag_chain', 'ag_residue', 'ag_position']].drop_duplicates()
    
    ab_hydrophobicity = []
    for _, row in ab_residues.iterrows():
        h = HYDROPHOBICITY_SCALE.get(row['ab_residue'], 0)
        ab_hydrophobicity.append(h)
    
    ag_hydrophobicity = []
    for _, row in ag_residues.iterrows():
        h = HYDROPHOBICITY_SCALE.get(row['ag_residue'], 0)
        ag_hydrophobicity.append(h)
    
    ab_avg = np.mean(ab_hydrophobicity) if ab_hydrophobicity else 0
    ag_avg = np.mean(ag_hydrophobicity) if ag_hydrophobicity else 0
    combined = np.mean(ab_hydrophobicity + ag_hydrophobicity) if (ab_hydrophobicity or ag_hydrophobicity) else 0
    
    return {
        'antibody_interface': round(ab_avg, 3),
        'antigen_interface': round(ag_avg, 3),
        'combined': round(combined, 3)
    }


def count_interface_waters(structure, antibody_chains: List[str], 
                          antigen_chains: List[str], 
                          distance_cutoff: float = 4.0) -> Dict[str, Any]:
    """Count water molecules at the interface"""
    ab_atoms = get_atoms_by_chains(structure, antibody_chains, exclude_water=True)
    ag_atoms = get_atoms_by_chains(structure, antigen_chains, exclude_water=True)
    
    if not ab_atoms or not ag_atoms:
        return {'count': 0, 'positions': []}
    
    ab_ns = NeighborSearch(ab_atoms)
    ag_ns = NeighborSearch(ag_atoms)
    
    interface_waters = []
    
    for model in structure:
        for chain in model:
            for residue in chain:
                if is_water_or_solvent(residue.resname):
                    water_oxygen = None
                    for atom in residue:
                        if atom.element in ('O', 'OW'):
                            water_oxygen = atom
                            break
                    
                    if water_oxygen is None:
                        continue
                    
                    near_ab = len(ab_ns.search(water_oxygen.coord, distance_cutoff, level='A')) > 0
                    near_ag = len(ag_ns.search(water_oxygen.coord, distance_cutoff, level='A')) > 0
                    
                    if near_ab and near_ag:
                        interface_waters.append({
                            'chain': chain.id,
                            'position': residue.id[1],
                            'coord': water_oxygen.coord.tolist()
                        })
        break
    
    return {
        'count': len(interface_waters),
        'positions': interface_waters
    }


def get_interaction_counts(interaction_summary: pd.DataFrame) -> Dict[str, int]:
    """Count different types of interactions"""
    if interaction_summary.empty:
        return {}
    
    counts = {}
    for _, row in interaction_summary.iterrows():
        itype = row['primary_interaction']
        # Simplify the interaction type
        if 'H-bond' in itype:
            if 'Strong' in itype:
                key = 'Strong H-bond'
            elif 'Weak' in itype:
                key = 'Weak H-bond'
            else:
                key = 'H-bond'
        else:
            key = itype
        counts[key] = counts.get(key, 0) + 1
    
    return counts


def get_interface_residues(interaction_summary: pd.DataFrame) -> Dict[str, List[Dict]]:
    """Get lists of interface residues for antibody and antigen"""
    if interaction_summary.empty:
        return {'antibody': [], 'antigen': []}
    
    ab_residues = interaction_summary[['ab_chain', 'ab_residue', 'ab_position']].drop_duplicates()
    ag_residues = interaction_summary[['ag_chain', 'ag_residue', 'ag_position']].drop_duplicates()
    
    return {
        'antibody': [
            {'chain': row['ab_chain'], 'residue': row['ab_residue'], 'position': int(row['ab_position'])}
            for _, row in ab_residues.iterrows()
        ],
        'antigen': [
            {'chain': row['ag_chain'], 'residue': row['ag_residue'], 'position': int(row['ag_position'])}
            for _, row in ag_residues.iterrows()
        ]
    }


def analyze_structure(file_path: str, antibody_chains: List[str], 
                     antigen_chains: List[str], 
                     chain_types: Dict[str, str] = None) -> Dict[str, Any]:
    """Comprehensive structure analysis"""
    structure = parse_structure(file_path)
    
    if chain_types is None:
        chain_types = {}
    
    # Get interactions
    interactions = get_interactions_enhanced(structure, antibody_chains, antigen_chains, cutoff=5.0)
    interaction_summary = get_interaction_summary(interactions)
    
    # Calculate BSA
    bsa_results = calculate_bsa(structure, antibody_chains, antigen_chains)
    
    # Calculate nonpolar contacts
    nonpolar_contacts = calculate_nonpolar_contacts(interactions)
    
    # Get B-factors
    ab_b_factors = get_b_factors(structure, antibody_chains)
    ag_b_factors = get_b_factors(structure, antigen_chains)
    
    # Get CDR sequences
    cdr_data = {}
    for chain_id in antibody_chains:
        chain_type = chain_types.get(chain_id, 'Heavy')
        cdr_data[chain_id] = get_cdr_sequences(structure, chain_id, chain_type)
    
    # Calculate interface hydrophobicity
    hydrophobicity = calculate_interface_hydrophobicity(
        structure, antibody_chains, antigen_chains, interaction_summary
    )
    
    # Count interface waters
    water_data = count_interface_waters(structure, antibody_chains, antigen_chains)
    
    # Get interaction counts
    interaction_counts = get_interaction_counts(interaction_summary)
    
    # Get interface residues
    interface_residues = get_interface_residues(interaction_summary)
    
    # Get chain info
    chain_info = get_chain_info(structure)
    
    return {
        'chain_info': chain_info,
        'bsa': bsa_results,
        'interaction_counts': interaction_counts,
        'total_interactions': len(interaction_summary),
        'interface_residues': interface_residues,
        'b_factors': {
            'antibody': ab_b_factors,
            'antigen': ag_b_factors
        },
        'cdr_sequences': cdr_data,
        'hydrophobicity': hydrophobicity,
        'water_count': water_data['count'],
        'nonpolar_contact_count': len(nonpolar_contacts),
        'interactions_detail': interaction_summary.to_dict('records') if not interaction_summary.empty else []
    }


def get_residue_properties(structure, chain_ids: List[str], 
                          interaction_summary: pd.DataFrame = None) -> List[Dict]:
    """Get properties for each residue for visualization"""
    residues = []
    
    # Get interaction data
    interaction_map = {}
    if interaction_summary is not None and not interaction_summary.empty:
        for _, row in interaction_summary.iterrows():
            ab_key = (row['ab_chain'], row['ab_position'])
            ag_key = (row['ag_chain'], row['ag_position'])
            
            if ab_key not in interaction_map:
                interaction_map[ab_key] = {'types': [], 'contacts': 0}
            interaction_map[ab_key]['types'].append(row['primary_interaction'])
            interaction_map[ab_key]['contacts'] += row['num_atomic_contacts']
            
            if ag_key not in interaction_map:
                interaction_map[ag_key] = {'types': [], 'contacts': 0}
            interaction_map[ag_key]['types'].append(row['primary_interaction'])
            interaction_map[ag_key]['contacts'] += row['num_atomic_contacts']
    
    for model in structure:
        for chain_id in chain_ids:
            if chain_id in [c.id for c in model]:
                chain = model[chain_id]
                for residue in chain:
                    if residue.id[0] == ' ':
                        pos = residue.id[1]
                        res_name = residue.resname.strip()
                        
                        # Calculate average B-factor
                        b_factors = [atom.bfactor for atom in residue]
                        avg_b = np.mean(b_factors) if b_factors else 0
                        
                        # Get hydrophobicity
                        hydrophobicity = HYDROPHOBICITY_SCALE.get(res_name, 0)
                        
                        # Get interaction info
                        key = (chain_id, pos)
                        interaction_info = interaction_map.get(key, {'types': [], 'contacts': 0})
                        
                        residues.append({
                            'chain': chain_id,
                            'position': pos,
                            'residue': res_name,
                            'residue_1letter': AA_3TO1.get(res_name, 'X'),
                            'b_factor': round(avg_b, 2),
                            'hydrophobicity': hydrophobicity,
                            'is_interface': len(interaction_info['types']) > 0,
                            'interaction_types': list(set(interaction_info['types'])),
                            'contact_count': interaction_info['contacts']
                        })
        break
    
    return residues


def align_sequences(seq1: str, seq2: str) -> Dict[str, Any]:
    """Perform pairwise sequence alignment between two sequences"""
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    
    alignments = aligner.align(seq1, seq2)
    
    if len(alignments) == 0:
        return {
            'aligned_seq1': seq1,
            'aligned_seq2': seq2,
            'score': 0,
            'identity': 0,
            'alignment_map': []
        }
    
    best_alignment = alignments[0]
    aligned_seq1 = str(best_alignment).split('\n')[0]
    aligned_seq2 = str(best_alignment).split('\n')[2] if len(str(best_alignment).split('\n')) > 2 else seq2
    
    identity = sum(1 for a, b in zip(aligned_seq1, aligned_seq2) if a == b and a != '-') / max(len(seq1), len(seq2))
    
    alignment_map = []
    pos1, pos2 = 0, 0
    for i, (a, b) in enumerate(zip(aligned_seq1, aligned_seq2)):
        entry = {
            'alignment_pos': i,
            'seq1_pos': pos1 if a != '-' else None,
            'seq2_pos': pos2 if b != '-' else None,
            'seq1_res': a,
            'seq2_res': b,
            'match': a == b and a != '-'
        }
        alignment_map.append(entry)
        if a != '-':
            pos1 += 1
        if b != '-':
            pos2 += 1
    
    return {
        'aligned_seq1': aligned_seq1,
        'aligned_seq2': aligned_seq2,
        'score': best_alignment.score,
        'identity': round(identity * 100, 1),
        'alignment_map': alignment_map
    }


def get_paratope_cdr_mapping(structure, antibody_chains: List[str], 
                              antigen_chains: List[str],
                              chain_types: Dict[str, str] = None) -> Dict[str, Any]:
    """Get paratope residues with CDR region mapping based on Kabat numbering"""
    interactions = get_interactions_enhanced(structure, antibody_chains, antigen_chains, cutoff=5.0)
    interaction_summary = get_interaction_summary(interactions)
    
    paratope_data = {}
    
    for chain_id in antibody_chains:
        chain_type = chain_types.get(chain_id, 'Heavy') if chain_types else 'Heavy'
        sequence_dict = extract_chain_sequence(structure, chain_id)
        cdr_map = identify_cdr_regions(sequence_dict, chain_type)
        
        residue_interactions = defaultdict(list)
        residue_info = {}
        
        if not interaction_summary.empty:
            ab_residues = interaction_summary[interaction_summary['ab_chain'] == chain_id]
            for _, row in ab_residues.iterrows():
                pos = int(row['ab_position'])
                residue_interactions[pos].append(row['primary_interaction'])
                
                if pos not in residue_info:
                    residue_info[pos] = {
                        'residue': row['ab_residue'],
                        'residue_1letter': AA_3TO1.get(row['ab_residue'], 'X'),
                        'region': cdr_map.get(pos, 'Framework'),
                        'min_distance': float(row['min_distance']),
                        'contact_count': int(row['num_atomic_contacts'])
                    }
                else:
                    residue_info[pos]['min_distance'] = min(
                        residue_info[pos]['min_distance'], 
                        float(row['min_distance'])
                    )
                    residue_info[pos]['contact_count'] += int(row['num_atomic_contacts'])
        
        paratope_residues = []
        for pos in sorted(residue_info.keys()):
            info = residue_info[pos]
            interaction_types = residue_interactions[pos]
            interaction_breakdown = get_interaction_breakdown(interaction_types)
            
            paratope_residues.append({
                'position': pos,
                'residue': info['residue'],
                'residue_1letter': info['residue_1letter'],
                'region': info['region'],
                'interaction_types': interaction_types,
                'interaction_breakdown': interaction_breakdown,
                'contact_count': info['contact_count'],
                'min_distance': info['min_distance']
            })
        
        cdr_contact_summary = {'CDR1': 0, 'CDR2': 0, 'CDR3': 0, 'Framework': 0}
        for res in paratope_residues:
            cdr_contact_summary[res['region']] += 1
        
        paratope_data[chain_id] = {
            'chain_type': chain_type,
            'paratope_residues': paratope_residues,
            'cdr_contact_summary': cdr_contact_summary,
            'total_paratope_residues': len(paratope_residues),
            'interaction_colors': INTERACTION_COLORS,
            'interaction_values': INTERACTION_VALUES
        }
    
    return paratope_data


def create_epitope_heatmap_data(epitope_data_list: List[Dict], 
                                 antigen_sequence: str,
                                 antigen_positions: List[int]) -> Dict[str, Any]:
    """Create heatmap data for epitope visualization across multiple antibodies"""
    heatmap_data = []
    
    for pos_idx, pos in enumerate(antigen_positions):
        row = {
            'position': pos,
            'residue': antigen_sequence[pos_idx] if pos_idx < len(antigen_sequence) else 'X',
            'antibodies': {}
        }
        
        all_interactions_for_position = []
        
        for data in epitope_data_list:
            structure_id = data['structure_id']
            epitope_positions = {r['position'] for r in data.get('epitope_residues', [])}
            
            is_epitope = pos in epitope_positions
            interaction_types = []
            if is_epitope:
                for r in data.get('epitope_residues', []):
                    if r['position'] == pos:
                        interaction_types = r.get('interactions', [])
                        all_interactions_for_position.extend(interaction_types)
                        break
            
            interaction_breakdown = get_interaction_breakdown(interaction_types)
            
            row['antibodies'][structure_id] = {
                'is_epitope': is_epitope,
                'interaction_types': interaction_types,
                'interaction_breakdown': interaction_breakdown
            }
        
        combined_breakdown = get_interaction_breakdown(all_interactions_for_position)
        row['combined_breakdown'] = combined_breakdown
        
        heatmap_data.append(row)
    
    shared_epitope_positions = []
    for row in heatmap_data:
        if all(ab_data['is_epitope'] for ab_data in row['antibodies'].values()):
            shared_epitope_positions.append(row['position'])
    
    return {
        'heatmap': heatmap_data,
        'shared_positions': shared_epitope_positions,
        'total_positions': len(antigen_positions),
        'interaction_colors': INTERACTION_COLORS,
        'interaction_values': INTERACTION_VALUES
    }
