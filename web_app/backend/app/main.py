from fastapi import FastAPI, UploadFile, File, HTTPException, Form
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from pydantic import BaseModel
from typing import List, Dict, Optional, Any
import tempfile
import os
from pathlib import Path

from .analysis import (
    parse_structure, get_chain_info, analyze_structure,
    get_residue_properties, get_interactions_enhanced,
    get_interaction_summary, calculate_rmsd, extract_chain_sequence,
    identify_cdr_regions, get_cdr_sequences
)

app = FastAPI(title="Antibody-Antigen Analysis API")

# Disable CORS. Do not remove this for full-stack development.
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],  # Allows all origins
    allow_credentials=True,
    allow_methods=["*"],  # Allows all methods
    allow_headers=["*"],  # Allows all headers
)

# In-memory storage for uploaded structures
structures_store: Dict[str, Dict[str, Any]] = {}


class ChainConfig(BaseModel):
    antibody_chains: List[str]
    antigen_chains: List[str]
    chain_types: Optional[Dict[str, str]] = None


class AnalysisRequest(BaseModel):
    structure_id: str
    antibody_chains: List[str]
    antigen_chains: List[str]
    chain_types: Optional[Dict[str, str]] = None


class CompareRequest(BaseModel):
    structure_ids: List[str]
    antibody_chains: List[str]
    antigen_chains: List[str]
    chain_types: Optional[Dict[str, str]] = None


@app.get("/healthz")
async def healthz():
    return {"status": "ok"}


@app.post("/upload")
async def upload_structure(file: UploadFile = File(...)):
    """Upload a PDB or mmCIF structure file"""
    if not file.filename:
        raise HTTPException(status_code=400, detail="No file provided")
    
    ext = Path(file.filename).suffix.lower()
    if ext not in ['.pdb', '.cif', '.ent']:
        raise HTTPException(status_code=400, detail="File must be .pdb, .cif, or .ent format")
    
    with tempfile.NamedTemporaryFile(mode='wb', suffix=ext, delete=False) as tmp:
        content = await file.read()
        tmp.write(content)
        tmp_path = tmp.name
    
    try:
        structure = parse_structure(tmp_path, file.filename)
        chain_info = get_chain_info(structure)
        structure_id = f"{Path(file.filename).stem}_{len(structures_store)}"
        
        structures_store[structure_id] = {
            'filename': file.filename,
            'path': tmp_path,
            'chain_info': chain_info
        }
        
        return {
            'structure_id': structure_id,
            'filename': file.filename,
            'chains': chain_info
        }
    except Exception as e:
        os.unlink(tmp_path)
        raise HTTPException(status_code=400, detail=f"Failed to parse structure: {str(e)}")


@app.get("/structures")
async def list_structures():
    """List all uploaded structures"""
    return {
        'structures': [
            {
                'structure_id': sid,
                'filename': info['filename'],
                'chains': info['chain_info']
            }
            for sid, info in structures_store.items()
        ]
    }


@app.get("/structures/{structure_id}")
async def get_structure(structure_id: str):
    """Get info about a specific structure"""
    if structure_id not in structures_store:
        raise HTTPException(status_code=404, detail="Structure not found")
    
    info = structures_store[structure_id]
    return {
        'structure_id': structure_id,
        'filename': info['filename'],
        'chains': info['chain_info']
    }


@app.delete("/structures/{structure_id}")
async def delete_structure(structure_id: str):
    """Delete an uploaded structure"""
    if structure_id not in structures_store:
        raise HTTPException(status_code=404, detail="Structure not found")
    
    info = structures_store.pop(structure_id)
    try:
        os.unlink(info['path'])
    except:
        pass
    
    return {"status": "deleted", "structure_id": structure_id}


@app.post("/analyze")
async def analyze(request: AnalysisRequest):
    """Analyze a single structure"""
    if request.structure_id not in structures_store:
        raise HTTPException(status_code=404, detail="Structure not found")
    
    info = structures_store[request.structure_id]
    
    try:
        results = analyze_structure(
            info['path'],
            request.antibody_chains,
            request.antigen_chains,
            request.chain_types
        )
        results['structure_id'] = request.structure_id
        results['filename'] = info['filename']
        return results
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Analysis failed: {str(e)}")


@app.post("/compare")
async def compare_structures(request: CompareRequest):
    """Compare multiple structures"""
    if len(request.structure_ids) < 2:
        raise HTTPException(status_code=400, detail="Need at least 2 structures to compare")
    
    for sid in request.structure_ids:
        if sid not in structures_store:
            raise HTTPException(status_code=404, detail=f"Structure {sid} not found")
    
    results = []
    structures = []
    
    for sid in request.structure_ids:
        info = structures_store[sid]
        try:
            analysis = analyze_structure(
                info['path'],
                request.antibody_chains,
                request.antigen_chains,
                request.chain_types
            )
            analysis['structure_id'] = sid
            analysis['filename'] = info['filename']
            results.append(analysis)
            
            structure = parse_structure(info['path'], sid)
            structures.append((sid, structure))
        except Exception as e:
            raise HTTPException(status_code=500, detail=f"Analysis of {sid} failed: {str(e)}")
    
    rmsd_matrix = {}
    for i, (sid1, struct1) in enumerate(structures):
        for j, (sid2, struct2) in enumerate(structures):
            if i < j:
                ag_rmsd = calculate_rmsd(struct1, struct2, request.antigen_chains)
                ab_rmsd = calculate_rmsd(struct1, struct2, request.antibody_chains)
                
                rmsd_matrix[f"{sid1}_vs_{sid2}"] = {
                    'antigen_rmsd': ag_rmsd,
                    'antibody_rmsd': ab_rmsd
                }
    
    comparison = {
        'structures': results,
        'rmsd_matrix': rmsd_matrix,
        'summary': {
            'bsa_range': {
                'min': min(r['bsa']['BSA'] for r in results),
                'max': max(r['bsa']['BSA'] for r in results),
                'mean': sum(r['bsa']['BSA'] for r in results) / len(results)
            },
            'interaction_count_range': {
                'min': min(r['total_interactions'] for r in results),
                'max': max(r['total_interactions'] for r in results),
                'mean': sum(r['total_interactions'] for r in results) / len(results)
            },
            'water_count_range': {
                'min': min(r['water_count'] for r in results),
                'max': max(r['water_count'] for r in results),
                'mean': sum(r['water_count'] for r in results) / len(results)
            },
            'hydrophobicity_range': {
                'min': min(r['hydrophobicity']['combined'] for r in results),
                'max': max(r['hydrophobicity']['combined'] for r in results),
                'mean': sum(r['hydrophobicity']['combined'] for r in results) / len(results)
            }
        }
    }
    
    return comparison


@app.post("/residue-properties/{structure_id}")
async def get_residue_props(structure_id: str, config: ChainConfig):
    """Get residue-level properties for visualization"""
    if structure_id not in structures_store:
        raise HTTPException(status_code=404, detail="Structure not found")
    
    info = structures_store[structure_id]
    
    try:
        structure = parse_structure(info['path'], structure_id)
        
        interactions = get_interactions_enhanced(
            structure, config.antibody_chains, config.antigen_chains, cutoff=5.0
        )
        interaction_summary = get_interaction_summary(interactions)
        
        all_chains = config.antibody_chains + config.antigen_chains
        
        residue_props = get_residue_properties(structure, all_chains, interaction_summary)
        
        return {
            'structure_id': structure_id,
            'residues': residue_props
        }
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Failed to get residue properties: {str(e)}")


@app.get("/pdb-content/{structure_id}")
async def get_pdb_content(structure_id: str):
    """Get the raw PDB content for 3D visualization"""
    if structure_id not in structures_store:
        raise HTTPException(status_code=404, detail="Structure not found")
    
    info = structures_store[structure_id]
    
    try:
        with open(info['path'], 'r') as f:
            content = f.read()
        return {"pdb_content": content}
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Failed to read PDB: {str(e)}")


@app.post("/cdr-analysis/{structure_id}")
async def get_cdr_analysis(structure_id: str, config: ChainConfig):
    """Get CDR analysis for antibody chains"""
    if structure_id not in structures_store:
        raise HTTPException(status_code=404, detail="Structure not found")
    
    info = structures_store[structure_id]
    
    try:
        structure = parse_structure(info['path'], structure_id)
        
        cdr_data = {}
        for chain_id in config.antibody_chains:
            chain_type = config.chain_types.get(chain_id, 'Heavy') if config.chain_types else 'Heavy'
            
            sequence_dict = extract_chain_sequence(structure, chain_id)
            cdr_map = identify_cdr_regions(sequence_dict, chain_type)
            cdr_sequences = get_cdr_sequences(structure, chain_id, chain_type)
            
            residues = []
            for pos in sorted(sequence_dict.keys()):
                res_3, res_1 = sequence_dict[pos]
                residues.append({
                    'position': pos,
                    'residue': res_3,
                    'residue_1letter': res_1,
                    'region': cdr_map.get(pos, 'Framework')
                })
            
            cdr_data[chain_id] = {
                'chain_type': chain_type,
                'cdr_sequences': cdr_sequences,
                'residues': residues
            }
        
        return {
            'structure_id': structure_id,
            'cdr_analysis': cdr_data
        }
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"CDR analysis failed: {str(e)}")


@app.post("/epitope-mapping")
async def get_epitope_mapping(request: CompareRequest):
    """Get epitope mapping for multiple structures"""
    if len(request.structure_ids) < 1:
        raise HTTPException(status_code=400, detail="Need at least 1 structure")
    
    epitope_data = []
    
    for sid in request.structure_ids:
        if sid not in structures_store:
            raise HTTPException(status_code=404, detail=f"Structure {sid} not found")
        
        info = structures_store[sid]
        
        try:
            structure = parse_structure(info['path'], sid)
            
            interactions = get_interactions_enhanced(
                structure, request.antibody_chains, request.antigen_chains, cutoff=5.0
            )
            interaction_summary = get_interaction_summary(interactions)
            
            epitope_residues = {}
            if not interaction_summary.empty:
                for _, row in interaction_summary.iterrows():
                    key = f"{row['ag_chain']}:{row['ag_position']}"
                    if key not in epitope_residues:
                        epitope_residues[key] = {
                            'chain': row['ag_chain'],
                            'position': int(row['ag_position']),
                            'residue': row['ag_residue'],
                            'interactions': []
                        }
                    epitope_residues[key]['interactions'].append(row['primary_interaction'])
            
            paratope_residues = {}
            if not interaction_summary.empty:
                for _, row in interaction_summary.iterrows():
                    key = f"{row['ab_chain']}:{row['ab_position']}"
                    if key not in paratope_residues:
                        paratope_residues[key] = {
                            'chain': row['ab_chain'],
                            'position': int(row['ab_position']),
                            'residue': row['ab_residue'],
                            'interactions': []
                        }
                    paratope_residues[key]['interactions'].append(row['primary_interaction'])
            
            antigen_sequences = {}
            for chain_id in request.antigen_chains:
                seq_dict = extract_chain_sequence(structure, chain_id)
                sequence = ''.join([seq_dict[pos][1] for pos in sorted(seq_dict.keys())])
                antigen_sequences[chain_id] = {
                    'sequence': sequence,
                    'positions': sorted(seq_dict.keys())
                }
            
            epitope_data.append({
                'structure_id': sid,
                'filename': info['filename'],
                'epitope_residues': list(epitope_residues.values()),
                'paratope_residues': list(paratope_residues.values()),
                'antigen_sequences': antigen_sequences
            })
            
        except Exception as e:
            raise HTTPException(status_code=500, detail=f"Epitope mapping for {sid} failed: {str(e)}")
    
    all_epitope_positions = set()
    for data in epitope_data:
        for res in data['epitope_residues']:
            all_epitope_positions.add(f"{res['chain']}:{res['position']}")
    
    epitope_matrix = {}
    for pos in all_epitope_positions:
        epitope_matrix[pos] = {}
        for data in epitope_data:
            epitope_positions = {f"{r['chain']}:{r['position']}" for r in data['epitope_residues']}
            epitope_matrix[pos][data['structure_id']] = pos in epitope_positions
    
    return {
        'structures': epitope_data,
        'epitope_overlap': epitope_matrix,
        'common_epitope_count': sum(
            1 for pos, structs in epitope_matrix.items() 
            if all(structs.values())
        ),
        'total_epitope_positions': len(all_epitope_positions)
    }
