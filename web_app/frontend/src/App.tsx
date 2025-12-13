import { useState, useEffect, useRef, useCallback } from 'react';
import axios from 'axios';
import './App.css';
import { Button } from '@/components/ui/button';
import { Card, CardContent, CardDescription, CardHeader, CardTitle } from '@/components/ui/card';
import { Tabs, TabsContent, TabsList, TabsTrigger } from '@/components/ui/tabs';
import { Select, SelectContent, SelectItem, SelectTrigger, SelectValue } from '@/components/ui/select';
import { Checkbox } from '@/components/ui/checkbox';
import { Label } from '@/components/ui/label';
import { Input } from '@/components/ui/input';
import { Upload, Trash2, Eye, BarChart3, Layers, FlaskConical, X } from 'lucide-react';

const API_URL = import.meta.env.VITE_API_URL || 'http://localhost:8000';

interface ChainInfo {
  chain_id: string;
  residue_count: number;
  atom_count: number;
}

interface Structure {
  structure_id: string;
  filename: string;
  chains: ChainInfo[];
}

interface AnalysisResult {
  structure_id: string;
  filename: string;
  bsa: { BSA: number; SASA_complex: number; SASA_antibody: number; SASA_antigen: number };
  interaction_counts: Record<string, number>;
  total_interactions: number;
  b_factors: {
    antibody: { mean: number; std: number; min: number; max: number };
    antigen: { mean: number; std: number; min: number; max: number };
  };
  cdr_sequences: Record<string, { CDR1: string; CDR2: string; CDR3: string }>;
  hydrophobicity: { antibody_interface: number; antigen_interface: number; combined: number };
  water_count: number;
  nonpolar_contact_count: number;
}

interface ResidueProperty {
  chain: string;
  position: number;
  residue: string;
  residue_1letter: string;
  b_factor: number;
  hydrophobicity: number;
  is_interface: boolean;
  interaction_types: string[];
  contact_count: number;
}

type ColorMode = 'chain' | 'bfactor' | 'hydrophobicity' | 'interface' | 'contacts' | 'cdr';

interface CDRResidue {
  position: number;
  residue: string;
  residue_1letter: string;
  region: string;
}

interface CDRData {
  chain_type: string;
  cdr_sequences: { CDR1: string; CDR2: string; CDR3: string };
  residues: CDRResidue[];
}

type DisplayStyle = 'cartoon' | 'stick' | 'sphere' | 'line' | 'surface' | 'cartoon+stick';

interface SelectedResidue {
  chain: string;
  resi: number;
  resn: string;
  atom: string;
}

interface ContextMenuState {
  visible: boolean;
  x: number;
  y: number;
  chain?: string;
  resi?: number;
  resn?: string;
}

interface InteractionBreakdown {
  primary_type: string;
  primary_color: string;
  max_strength: number;
  categories: Record<string, number>;
  colors: string[];
}

interface EpitopeHeatmapRow {
  position: number;
  residue: string;
  antibodies: Record<string, { 
    is_epitope: boolean; 
    interaction_types: string[]; 
    interaction_breakdown?: InteractionBreakdown;
  }>;
  combined_breakdown?: InteractionBreakdown;
}

type EpitopeColorMode = 'shared' | 'interaction' | 'strength';

interface ParatopeResidue {
  position: number;
  residue: string;
  residue_1letter: string;
  region: string;
  interaction_types: string[];
  interaction_breakdown?: InteractionBreakdown;
  contact_count: number;
  min_distance: number;
}

interface ParatopeChainData {
  chain_type: string;
  paratope_residues: ParatopeResidue[];
  cdr_contact_summary: Record<string, number>;
  total_paratope_residues: number;
}

interface AlignmentStructureResult {
  structure_id: string;
  filename: string;
  epitope_residues: { chain: string; position: number; residue: string; interactions: string[] }[];
  paratope_data: Record<string, ParatopeChainData>;
  antigen_sequences: Record<string, { sequence: string; positions: number[] }>;
  sequence_alignments: Record<string, { aligned_seq1: string; aligned_seq2: string; score: number; identity: number }>;
  is_reference: boolean;
}

interface AlignmentResults {
  reference_structure_id: string;
  structures: AlignmentStructureResult[];
  epitope_heatmaps: Record<string, { heatmap: EpitopeHeatmapRow[]; shared_positions: number[]; total_positions: number }>;
  paratope_summary: Record<string, { structures: Record<string, any>; cdr_usage: Record<string, number> }>;
  summary: { total_structures: number; shared_epitope_positions: Record<string, number> };
}

function App() {
  const [structures, setStructures] = useState<Structure[]>([]);
  const [selectedStructure, setSelectedStructure] = useState<string | null>(null);
  const [antibodyChains, setAntibodyChains] = useState<string[]>([]);
  const [antigenChains, setAntigenChains] = useState<string[]>([]);
  const [chainTypes, setChainTypes] = useState<Record<string, string>>({});
  const [analysisResults, setAnalysisResults] = useState<AnalysisResult[]>([]);
  const [comparisonResults, setComparisonResults] = useState<any>(null);
  const [residueProperties, setResidueProperties] = useState<ResidueProperty[]>([]);
  const [cdrData, setCdrData] = useState<Record<string, CDRData>>({});
  const [pdbContent, setPdbContent] = useState<string>('');
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [colorMode, setColorMode] = useState<ColorMode>('chain');
  const [visibleChains, setVisibleChains] = useState<Set<string>>(new Set());
  const [chainDisplayStyles, setChainDisplayStyles] = useState<Record<string, DisplayStyle>>({});
  const [selectedResidue, setSelectedResidue] = useState<SelectedResidue | null>(null);
  const [contextMenu, setContextMenu] = useState<ContextMenuState>({ visible: false, x: 0, y: 0 });
        const [showSurface, setShowSurface] = useState<Set<string>>(new Set());
        const [alignmentResults, setAlignmentResults] = useState<AlignmentResults | null>(null);
        const [epitopeColorMode, setEpitopeColorMode] = useState<EpitopeColorMode>('shared');
    const viewerRef = useRef<HTMLDivElement>(null);
  const viewerInstanceRef = useRef<any>(null);
  const surfaceIdsRef = useRef<Record<string, number>>({});

  const fetchStructures = useCallback(async () => {
    try {
      const response = await axios.get(`${API_URL}/structures`);
      setStructures(response.data.structures);
    } catch (err) {
      console.error('Failed to fetch structures:', err);
    }
  }, []);

  useEffect(() => {
    fetchStructures();
  }, [fetchStructures]);

  const handleFileUpload = async (event: React.ChangeEvent<HTMLInputElement>) => {
    const files = event.target.files;
    if (!files) return;

    setLoading(true);
    setError(null);

    for (const file of Array.from(files)) {
      const formData = new FormData();
      formData.append('file', file);

      try {
        await axios.post(`${API_URL}/upload`, formData, {
          headers: { 'Content-Type': 'multipart/form-data' },
        });
      } catch (err: any) {
        setError(`Failed to upload ${file.name}: ${err.response?.data?.detail || err.message}`);
      }
    }

    await fetchStructures();
    setLoading(false);
  };

  const handleDeleteStructure = async (structureId: string) => {
    try {
      await axios.delete(`${API_URL}/structures/${structureId}`);
      await fetchStructures();
      if (selectedStructure === structureId) {
        setSelectedStructure(null);
        setPdbContent('');
      }
    } catch (err: any) {
      setError(`Failed to delete: ${err.response?.data?.detail || err.message}`);
    }
  };

  const handleSelectStructure = async (structureId: string) => {
    setSelectedStructure(structureId);
    const structure = structures.find(s => s.structure_id === structureId);
    if (structure) {
      const chainIds = structure.chains.map(c => c.chain_id);
      setVisibleChains(new Set(chainIds));
    }

    try {
      const response = await axios.get(`${API_URL}/pdb-content/${structureId}`);
      setPdbContent(response.data.pdb_content);
    } catch (err: any) {
      setError(`Failed to load PDB: ${err.response?.data?.detail || err.message}`);
    }
  };

    const handleAnalyze = async () => {
      if (!selectedStructure || antibodyChains.length === 0 || antigenChains.length === 0) {
        setError('Please select a structure and specify antibody and antigen chains');
        return;
      }

      setLoading(true);
      setError(null);

      try {
        const response = await axios.post(`${API_URL}/analyze`, {
          structure_id: selectedStructure,
          antibody_chains: antibodyChains,
          antigen_chains: antigenChains,
          chain_types: chainTypes,
        });

        setAnalysisResults([response.data]);

        const propsResponse = await axios.post(`${API_URL}/residue-properties/${selectedStructure}`, {
          antibody_chains: antibodyChains,
          antigen_chains: antigenChains,
          chain_types: chainTypes,
        });
        setResidueProperties(propsResponse.data.residues);

        const cdrResponse = await axios.post(`${API_URL}/cdr-analysis/${selectedStructure}`, {
          antibody_chains: antibodyChains,
          antigen_chains: antigenChains,
          chain_types: chainTypes,
        });
        setCdrData(cdrResponse.data.cdr_analysis);
      } catch (err: any) {
        setError(`Analysis failed: ${err.response?.data?.detail || err.message}`);
      }

      setLoading(false);
    };

  const handleCompare = async () => {
    const selectedIds = structures.filter(s => 
      document.querySelector<HTMLInputElement>(`#compare-${s.structure_id}`)?.checked
    ).map(s => s.structure_id);

    if (selectedIds.length < 2) {
      setError('Please select at least 2 structures to compare');
      return;
    }

    if (antibodyChains.length === 0 || antigenChains.length === 0) {
      setError('Please specify antibody and antigen chains');
      return;
    }

    setLoading(true);
    setError(null);

    try {
      const response = await axios.post(`${API_URL}/compare`, {
        structure_ids: selectedIds,
        antibody_chains: antibodyChains,
        antigen_chains: antigenChains,
        chain_types: chainTypes,
      });

      setComparisonResults(response.data);
      setAnalysisResults(response.data.structures);
    } catch (err: any) {
      setError(`Comparison failed: ${err.response?.data?.detail || err.message}`);
    }

      setLoading(false);
    };

        const handleEpitopeAlignment = async () => {
          const selectedIds = structures.filter(s => {
            const checkbox = document.querySelector(`#compare-${s.structure_id}`);
            return checkbox?.getAttribute('data-state') === 'checked';
          }).map(s => s.structure_id);

      if (selectedIds.length < 1) {
        setError('Please select at least 1 structure for epitope/paratope alignment');
        return;
      }

      if (antibodyChains.length === 0 || antigenChains.length === 0) {
        setError('Please specify antibody and antigen chains');
        return;
      }

      setLoading(true);
      setError(null);

      try {
        const response = await axios.post(`${API_URL}/epitope-paratope-alignment`, {
          structure_ids: selectedIds,
          antibody_chains: antibodyChains,
          antigen_chains: antigenChains,
          chain_types: chainTypes,
        });

        setAlignmentResults(response.data);
      } catch (err: any) {
        setError(`Epitope/Paratope alignment failed: ${err.response?.data?.detail || err.message}`);
      }

      setLoading(false);
    };

    useEffect(() => {
      if (!viewerRef.current || !pdbContent) return;

      const init3Dmol = async () => {
      const $3Dmol = (window as any).$3Dmol;
      if (!$3Dmol) {
        const script = document.createElement('script');
        script.src = 'https://3dmol.org/build/3Dmol-min.js';
        script.onload = () => initViewer();
        document.head.appendChild(script);
      } else {
        initViewer();
      }
    };

    const initViewer = () => {
      const $3Dmol = (window as any).$3Dmol;
      if (!$3Dmol || !viewerRef.current) return;

      if (viewerInstanceRef.current) {
        viewerInstanceRef.current.clear();
        viewerInstanceRef.current.removeAllSurfaces();
        surfaceIdsRef.current = {};
      } else {
        viewerInstanceRef.current = $3Dmol.createViewer(viewerRef.current, {
          backgroundColor: 'white',
        });
      }

      const viewer = viewerInstanceRef.current;
      viewer.addModel(pdbContent, 'pdb');
      
      viewer.setClickable({}, true, (atom: any) => {
        if (atom) {
          setSelectedResidue({
            chain: atom.chain,
            resi: atom.resi,
            resn: atom.resn,
            atom: atom.atom
          });
          viewer.center({ chain: atom.chain, resi: atom.resi }, 500);
        }
      });
      
      applyVisualization(viewer);
      viewer.zoomTo();
      viewer.render();
    };

    init3Dmol();
  }, [pdbContent]);

    useEffect(() => {
      if (!viewerInstanceRef.current || !pdbContent) return;
      applyVisualization(viewerInstanceRef.current);
      viewerInstanceRef.current.render();
    }, [colorMode, visibleChains, residueProperties, antibodyChains, antigenChains, cdrData, chainDisplayStyles, selectedResidue, showSurface]);

    const getStyleForDisplayMode = (displayStyle: DisplayStyle, colorProps: any) => {
      switch (displayStyle) {
        case 'cartoon':
          return { cartoon: colorProps };
        case 'stick':
          return { stick: { ...colorProps, radius: 0.2 } };
        case 'sphere':
          return { sphere: { ...colorProps, scale: 0.3 } };
        case 'line':
          return { line: colorProps };
        case 'cartoon+stick':
          return { cartoon: colorProps, stick: { ...colorProps, radius: 0.15 } };
        case 'surface':
          return { cartoon: colorProps };
        default:
          return { cartoon: colorProps };
      }
    };

    const applyVisualization = (viewer: any) => {
      viewer.setStyle({}, { cartoon: { hidden: true } });

      const structure = structures.find(s => s.structure_id === selectedStructure);
      if (!structure) return;

      const CDR_COLORS: Record<string, string> = {
        'CDR1': '#FF6B6B',
        'CDR2': '#4ECDC4',
        'CDR3': '#FFE66D',
        'Framework': '#CCCCCC'
      };

      viewer.removeAllSurfaces();
      surfaceIdsRef.current = {};

      structure.chains.forEach(chain => {
        if (!visibleChains.has(chain.chain_id)) return;

        const isAntibody = antibodyChains.includes(chain.chain_id);
        const isAntigen = antigenChains.includes(chain.chain_id);
        const displayStyle = chainDisplayStyles[chain.chain_id] || 'cartoon';

        let colorProps: any = {};

        switch (colorMode) {
          case 'chain':
            if (isAntibody) {
              colorProps.color = 'blue';
            } else if (isAntigen) {
              colorProps.color = 'green';
            } else {
              colorProps.color = 'gray';
            }
            break;
          case 'bfactor':
            colorProps.colorscheme = { prop: 'b', gradient: 'roygb', min: 0, max: 100 };
            break;
          case 'hydrophobicity':
            colorProps.colorscheme = 'hydrophobicity';
            break;
          case 'interface':
            colorProps.color = 'lightgray';
            break;
          case 'contacts':
            colorProps.color = 'lightgray';
            break;
          case 'cdr':
            if (isAntibody) {
              colorProps.color = CDR_COLORS['Framework'];
            } else if (isAntigen) {
              colorProps.color = 'green';
            } else {
              colorProps.color = 'gray';
            }
            break;
        }

        const style = getStyleForDisplayMode(displayStyle, colorProps);
        viewer.setStyle({ chain: chain.chain_id }, style);

        if (showSurface.has(chain.chain_id)) {
          const surfaceColor = colorProps.color || 'white';
          viewer.addSurface(
            (window as any).$3Dmol.SurfaceType.VDW,
            { opacity: 0.7, color: surfaceColor },
            { chain: chain.chain_id }
          );
        }
      });

      if (colorMode === 'cdr' && Object.keys(cdrData).length > 0) {
        Object.entries(cdrData).forEach(([chainId, chainCdrData]) => {
          if (!visibleChains.has(chainId)) return;
          const displayStyle = chainDisplayStyles[chainId] || 'cartoon';
        
          chainCdrData.residues.forEach(res => {
            if (res.region !== 'Framework') {
              const color = CDR_COLORS[res.region] || CDR_COLORS['Framework'];
              const style = getStyleForDisplayMode(displayStyle, { color });
              viewer.setStyle(
                { chain: chainId, resi: res.position },
                style
              );
            }
          });
        });
      }

      if ((colorMode === 'interface' || colorMode === 'contacts') && residueProperties.length > 0) {
        residueProperties.forEach(res => {
          if (!visibleChains.has(res.chain)) return;
          const resDisplayStyle = chainDisplayStyles[res.chain] || 'cartoon';

          if (colorMode === 'interface' && res.is_interface) {
            let color = 'yellow';
            if (res.interaction_types.some(t => t.includes('H-bond'))) {
              color = 'red';
            } else if (res.interaction_types.some(t => t.includes('Salt'))) {
              color = 'blue';
            } else if (res.interaction_types.some(t => t.includes('Hydrophobic'))) {
              color = 'orange';
            }
            const style = getStyleForDisplayMode(resDisplayStyle, { color });
            if (resDisplayStyle === 'cartoon' || resDisplayStyle === 'cartoon+stick') {
              viewer.setStyle(
                { chain: res.chain, resi: res.position },
                { ...style, stick: { color } }
              );
            } else {
              viewer.setStyle(
                { chain: res.chain, resi: res.position },
                style
              );
            }
          }

          if (colorMode === 'contacts' && res.contact_count > 0) {
            const intensity = Math.min(res.contact_count / 20, 1);
            const r = Math.round(255 * intensity);
            const color = `rgb(${r}, ${255 - r}, 0)`;
            const style = getStyleForDisplayMode(resDisplayStyle, { color });
            if (resDisplayStyle === 'cartoon' || resDisplayStyle === 'cartoon+stick') {
              viewer.setStyle(
                { chain: res.chain, resi: res.position },
                { ...style, stick: { color } }
              );
            } else {
              viewer.setStyle(
                { chain: res.chain, resi: res.position },
                style
              );
            }
          }
        });
      }

      if (selectedResidue) {
        viewer.setStyle(
          { chain: selectedResidue.chain, resi: selectedResidue.resi },
          { stick: { color: 'magenta', radius: 0.3 }, sphere: { color: 'magenta', scale: 0.25 } }
        );
      }
    };

  const toggleChainVisibility = (chainId: string) => {
    setVisibleChains(prev => {
      const next = new Set(prev);
      if (next.has(chainId)) {
        next.delete(chainId);
      } else {
        next.add(chainId);
      }
      return next;
    });
  };

  const toggleChainAssignment = (chainId: string, type: 'antibody' | 'antigen') => {
    if (type === 'antibody') {
      setAntibodyChains(prev => 
        prev.includes(chainId) ? prev.filter(c => c !== chainId) : [...prev, chainId]
      );
      setAntigenChains(prev => prev.filter(c => c !== chainId));
    } else {
      setAntigenChains(prev => 
        prev.includes(chainId) ? prev.filter(c => c !== chainId) : [...prev, chainId]
      );
      setAntibodyChains(prev => prev.filter(c => c !== chainId));
    }
  };

  const setChainDisplayStyle = (chainId: string, style: DisplayStyle) => {
    setChainDisplayStyles(prev => ({ ...prev, [chainId]: style }));
  };

  const toggleChainSurface = (chainId: string) => {
    setShowSurface(prev => {
      const next = new Set(prev);
      if (next.has(chainId)) {
        next.delete(chainId);
      } else {
        next.add(chainId);
      }
      return next;
    });
  };

  const handleContextMenu = (e: React.MouseEvent) => {
    e.preventDefault();
    if (!viewerInstanceRef.current) return;
    
    const atom = viewerInstanceRef.current.selectedAtoms({ clickable: true })[0];
    if (atom) {
      setContextMenu({
        visible: true,
        x: e.clientX,
        y: e.clientY,
        chain: atom.chain,
        resi: atom.resi,
        resn: atom.resn
      });
    }
  };

  const closeContextMenu = () => {
    setContextMenu({ visible: false, x: 0, y: 0 });
  };

  const handleCenterOnResidue = () => {
    if (contextMenu.chain && contextMenu.resi && viewerInstanceRef.current) {
      viewerInstanceRef.current.center({ chain: contextMenu.chain, resi: contextMenu.resi }, 500);
      setSelectedResidue({
        chain: contextMenu.chain,
        resi: contextMenu.resi,
        resn: contextMenu.resn || '',
        atom: ''
      });
      viewerInstanceRef.current.render();
    }
    closeContextMenu();
  };

  const handleShowAsSticks = () => {
    if (contextMenu.chain && contextMenu.resi && viewerInstanceRef.current) {
      viewerInstanceRef.current.setStyle(
        { chain: contextMenu.chain, resi: contextMenu.resi },
        { stick: { color: 'magenta', radius: 0.3 } }
      );
      viewerInstanceRef.current.render();
    }
    closeContextMenu();
  };

  const handleShowAsSpheres = () => {
    if (contextMenu.chain && contextMenu.resi && viewerInstanceRef.current) {
      viewerInstanceRef.current.setStyle(
        { chain: contextMenu.chain, resi: contextMenu.resi },
        { sphere: { color: 'magenta', scale: 0.4 } }
      );
      viewerInstanceRef.current.render();
    }
    closeContextMenu();
  };

  const clearSelection = () => {
    setSelectedResidue(null);
    if (viewerInstanceRef.current) {
      applyVisualization(viewerInstanceRef.current);
      viewerInstanceRef.current.render();
    }
  };

  return (
    <div className="min-h-screen bg-gray-50">
      <header className="bg-white shadow-sm border-b">
        <div className="max-w-7xl mx-auto px-4 py-4">
          <h1 className="text-2xl font-bold text-gray-900 flex items-center gap-2">
            <FlaskConical className="h-6 w-6 text-blue-600" />
            Antibody-Antigen Structure Analysis
          </h1>
          <p className="text-gray-600 text-sm mt-1">
            Upload PDB structures, analyze interactions, and compare properties
          </p>
        </div>
      </header>

      <main className="max-w-7xl mx-auto px-4 py-6">
        {error && (
          <div className="mb-4 p-4 bg-red-50 border border-red-200 rounded-lg text-red-700">
            {error}
            <button onClick={() => setError(null)} className="ml-2 text-red-500 hover:text-red-700">
              Dismiss
            </button>
          </div>
        )}

        <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
          <div className="lg:col-span-1 space-y-4">
            <Card>
              <CardHeader>
                <CardTitle className="flex items-center gap-2">
                  <Upload className="h-5 w-5" />
                  Upload Structures
                </CardTitle>
                <CardDescription>Upload PDB or mmCIF files</CardDescription>
              </CardHeader>
              <CardContent>
                <Input
                  type="file"
                  accept=".pdb,.cif,.ent"
                  multiple
                  onChange={handleFileUpload}
                  disabled={loading}
                  className="cursor-pointer"
                />
              </CardContent>
            </Card>

            <Card>
              <CardHeader>
                <CardTitle className="flex items-center gap-2">
                  <Layers className="h-5 w-5" />
                  Structures ({structures.length})
                </CardTitle>
              </CardHeader>
              <CardContent className="space-y-2 max-h-64 overflow-y-auto">
                {structures.map(structure => (
                  <div
                    key={structure.structure_id}
                    className={`p-3 rounded-lg border cursor-pointer transition-colors ${
                      selectedStructure === structure.structure_id
                        ? 'bg-blue-50 border-blue-300'
                        : 'bg-white hover:bg-gray-50'
                    }`}
                  >
                    <div className="flex items-center justify-between">
                      <div onClick={() => handleSelectStructure(structure.structure_id)} className="flex-1">
                        <p className="font-medium text-sm">{structure.filename}</p>
                        <p className="text-xs text-gray-500">
                          Chains: {structure.chains.map(c => c.chain_id).join(', ')}
                        </p>
                      </div>
                      <div className="flex items-center gap-2">
                        <Checkbox
                          id={`compare-${structure.structure_id}`}
                          className="h-4 w-4"
                        />
                        <Button
                          variant="ghost"
                          size="sm"
                          onClick={() => handleDeleteStructure(structure.structure_id)}
                        >
                          <Trash2 className="h-4 w-4 text-red-500" />
                        </Button>
                      </div>
                    </div>
                  </div>
                ))}
                {structures.length === 0 && (
                  <p className="text-gray-500 text-sm text-center py-4">
                    No structures uploaded yet
                  </p>
                )}
              </CardContent>
            </Card>

            {selectedStructure && (
              <Card>
                <CardHeader>
                  <CardTitle>Chain Configuration</CardTitle>
                  <CardDescription>Assign chains to antibody or antigen</CardDescription>
                </CardHeader>
                <CardContent className="space-y-3">
                  {structures
                    .find(s => s.structure_id === selectedStructure)
                    ?.chains.map(chain => (
                      <div key={chain.chain_id} className="p-2 bg-gray-50 rounded space-y-2">
                        <div className="flex items-center justify-between">
                          <div className="flex items-center gap-2">
                            <Checkbox
                              checked={visibleChains.has(chain.chain_id)}
                              onCheckedChange={() => toggleChainVisibility(chain.chain_id)}
                            />
                            <span className="font-mono font-bold">{chain.chain_id}</span>
                            <span className="text-xs text-gray-500">({chain.residue_count} res)</span>
                          </div>
                          <div className="flex gap-1">
                            <Button
                              size="sm"
                              variant={antibodyChains.includes(chain.chain_id) ? 'default' : 'outline'}
                              onClick={() => toggleChainAssignment(chain.chain_id, 'antibody')}
                              className="text-xs h-7"
                            >
                              Ab
                            </Button>
                            <Button
                              size="sm"
                              variant={antigenChains.includes(chain.chain_id) ? 'default' : 'outline'}
                              onClick={() => toggleChainAssignment(chain.chain_id, 'antigen')}
                              className="text-xs h-7"
                            >
                              Ag
                            </Button>
                            {antibodyChains.includes(chain.chain_id) && (
                              <Select
                                value={chainTypes[chain.chain_id] || 'Heavy'}
                                onValueChange={(v) => setChainTypes(prev => ({ ...prev, [chain.chain_id]: v }))}
                              >
                                <SelectTrigger className="w-16 h-7 text-xs">
                                  <SelectValue />
                                </SelectTrigger>
                                <SelectContent>
                                  <SelectItem value="Heavy">H</SelectItem>
                                  <SelectItem value="Light">L</SelectItem>
                                </SelectContent>
                              </Select>
                            )}
                          </div>
                        </div>
                        <div className="flex items-center gap-2 pl-6">
                          <Label className="text-xs text-gray-600">Display:</Label>
                          <Select
                            value={chainDisplayStyles[chain.chain_id] || 'cartoon'}
                            onValueChange={(v) => setChainDisplayStyle(chain.chain_id, v as DisplayStyle)}
                          >
                            <SelectTrigger className="w-28 h-6 text-xs">
                              <SelectValue />
                            </SelectTrigger>
                            <SelectContent>
                              <SelectItem value="cartoon">Cartoon</SelectItem>
                              <SelectItem value="stick">Stick</SelectItem>
                              <SelectItem value="sphere">Sphere</SelectItem>
                              <SelectItem value="line">Line</SelectItem>
                              <SelectItem value="cartoon+stick">Cartoon+Stick</SelectItem>
                            </SelectContent>
                          </Select>
                          <div className="flex items-center gap-1">
                            <Checkbox
                              id={`surface-${chain.chain_id}`}
                              checked={showSurface.has(chain.chain_id)}
                              onCheckedChange={() => toggleChainSurface(chain.chain_id)}
                            />
                            <Label htmlFor={`surface-${chain.chain_id}`} className="text-xs text-gray-600">Surface</Label>
                          </div>
                        </div>
                      </div>
                    ))}
                                    <div className="flex gap-2 mt-4">
                                      <Button onClick={handleAnalyze} disabled={loading} className="flex-1">
                                        <Eye className="h-4 w-4 mr-2" />
                                        Analyze
                                      </Button>
                                      <Button onClick={handleCompare} disabled={loading} variant="outline" className="flex-1">
                                        <BarChart3 className="h-4 w-4 mr-2" />
                                        Compare
                                      </Button>
                                    </div>
                                    <Button onClick={handleEpitopeAlignment} disabled={loading} variant="outline" className="w-full mt-2">
                                      <Layers className="h-4 w-4 mr-2" />
                                      Epitope/Paratope Alignment
                                    </Button>
                </CardContent>
              </Card>
            )}
          </div>

          <div className="lg:col-span-2 space-y-4">
            <Card>
              <CardHeader>
                <CardTitle>3D Structure Viewer</CardTitle>
                <CardDescription>
                  <div className="flex items-center gap-4 mt-2">
                    <Label>Color by:</Label>
                    <Select value={colorMode} onValueChange={(v) => setColorMode(v as ColorMode)}>
                      <SelectTrigger className="w-40">
                        <SelectValue />
                      </SelectTrigger>
                                            <SelectContent>
                                              <SelectItem value="chain">Chain (Ab/Ag)</SelectItem>
                                              <SelectItem value="cdr">CDR Regions</SelectItem>
                                              <SelectItem value="bfactor">B-factor</SelectItem>
                                              <SelectItem value="hydrophobicity">Hydrophobicity</SelectItem>
                                              <SelectItem value="interface">Interface</SelectItem>
                                              <SelectItem value="contacts">Contact Count</SelectItem>
                                            </SelectContent>
                    </Select>
                  </div>
                </CardDescription>
              </CardHeader>
              <CardContent>
                <div className="relative">
                  <div
                    ref={viewerRef}
                    className="w-full h-96 border rounded-lg bg-white"
                    style={{ position: 'relative' }}
                    onContextMenu={handleContextMenu}
                    onClick={() => closeContextMenu()}
                  />
                  {!pdbContent && (
                    <div className="absolute inset-0 flex items-center justify-center text-gray-400 pointer-events-none">
                      Select a structure to view
                    </div>
                  )}
                  {selectedResidue && (
                    <div className="absolute top-2 left-2 bg-white/90 backdrop-blur-sm border rounded-lg p-2 shadow-sm">
                      <div className="flex items-center gap-2">
                        <span className="text-sm font-medium">
                          {selectedResidue.resn} {selectedResidue.resi} (Chain {selectedResidue.chain})
                        </span>
                        <Button variant="ghost" size="sm" onClick={clearSelection} className="h-6 w-6 p-0">
                          <X className="h-4 w-4" />
                        </Button>
                      </div>
                    </div>
                  )}
                </div>
                <p className="text-xs text-gray-500 mt-2">Click to center on residue. Right-click for more options.</p>
              </CardContent>
            </Card>

                        {(analysisResults.length > 0 || alignmentResults) && (
                          <Tabs defaultValue="summary" className="w-full">
                            <TabsList className="grid w-full grid-cols-5">
                              <TabsTrigger value="summary">Summary</TabsTrigger>
                              <TabsTrigger value="interactions">Interactions</TabsTrigger>
                              <TabsTrigger value="cdr">CDR Sequences</TabsTrigger>
                              <TabsTrigger value="comparison">Comparison</TabsTrigger>
                              <TabsTrigger value="epitope">Epitope/Paratope</TabsTrigger>
                            </TabsList>

                <TabsContent value="summary">
                  <Card>
                    <CardContent className="pt-6">
                      <div className="grid grid-cols-2 md:grid-cols-4 gap-4">
                        {analysisResults.map(result => (
                          <div key={result.structure_id} className="space-y-4">
                            <h3 className="font-semibold text-sm border-b pb-2">{result.filename}</h3>
                            <div className="space-y-2 text-sm">
                              <div className="flex justify-between">
                                <span className="text-gray-600">BSA:</span>
                                <span className="font-mono">{result.bsa.BSA.toFixed(1)} A^2</span>
                              </div>
                              <div className="flex justify-between">
                                <span className="text-gray-600">Interactions:</span>
                                <span className="font-mono">{result.total_interactions}</span>
                              </div>
                              <div className="flex justify-between">
                                <span className="text-gray-600">Water count:</span>
                                <span className="font-mono">{result.water_count}</span>
                              </div>
                              <div className="flex justify-between">
                                <span className="text-gray-600">Hydrophobicity:</span>
                                <span className="font-mono">{result.hydrophobicity.combined.toFixed(2)}</span>
                              </div>
                              <div className="flex justify-between">
                                <span className="text-gray-600">Ab B-factor:</span>
                                <span className="font-mono">{result.b_factors.antibody.mean.toFixed(1)}</span>
                              </div>
                              <div className="flex justify-between">
                                <span className="text-gray-600">Ag B-factor:</span>
                                <span className="font-mono">{result.b_factors.antigen.mean.toFixed(1)}</span>
                              </div>
                            </div>
                          </div>
                        ))}
                      </div>
                    </CardContent>
                  </Card>
                </TabsContent>

                <TabsContent value="interactions">
                  <Card>
                    <CardContent className="pt-6">
                      {analysisResults.map(result => (
                        <div key={result.structure_id} className="mb-6">
                          <h3 className="font-semibold mb-3">{result.filename}</h3>
                          <div className="grid grid-cols-2 md:grid-cols-4 gap-2">
                            {Object.entries(result.interaction_counts).map(([type, count]) => (
                              <div key={type} className="p-2 bg-gray-50 rounded text-sm">
                                <span className="text-gray-600">{type}:</span>
                                <span className="font-mono ml-2">{count}</span>
                              </div>
                            ))}
                          </div>
                        </div>
                      ))}
                    </CardContent>
                  </Card>
                </TabsContent>

                <TabsContent value="cdr">
                  <Card>
                    <CardContent className="pt-6">
                      {analysisResults.map(result => (
                        <div key={result.structure_id} className="mb-6">
                          <h3 className="font-semibold mb-3">{result.filename}</h3>
                          {Object.entries(result.cdr_sequences).map(([chain, cdrs]) => (
                            <div key={chain} className="mb-4">
                              <h4 className="text-sm font-medium text-gray-700 mb-2">Chain {chain}</h4>
                              <div className="space-y-1 font-mono text-sm">
                                <div><span className="text-gray-500">CDR1:</span> {cdrs.CDR1 || '-'}</div>
                                <div><span className="text-gray-500">CDR2:</span> {cdrs.CDR2 || '-'}</div>
                                <div><span className="text-gray-500">CDR3:</span> {cdrs.CDR3 || '-'}</div>
                              </div>
                            </div>
                          ))}
                        </div>
                      ))}
                    </CardContent>
                  </Card>
                </TabsContent>

                <TabsContent value="comparison">
                  <Card>
                    <CardContent className="pt-6">
                      {comparisonResults ? (
                        <div className="space-y-6">
                          <div>
                            <h3 className="font-semibold mb-3">Summary Statistics</h3>
                            <div className="grid grid-cols-2 md:grid-cols-4 gap-4 text-sm">
                              <div className="p-3 bg-blue-50 rounded">
                                <div className="text-gray-600">BSA Range</div>
                                <div className="font-mono">
                                  {comparisonResults.summary.bsa_range.min.toFixed(0)} - {comparisonResults.summary.bsa_range.max.toFixed(0)} A^2
                                </div>
                              </div>
                              <div className="p-3 bg-green-50 rounded">
                                <div className="text-gray-600">Interactions</div>
                                <div className="font-mono">
                                  {comparisonResults.summary.interaction_count_range.min} - {comparisonResults.summary.interaction_count_range.max}
                                </div>
                              </div>
                              <div className="p-3 bg-yellow-50 rounded">
                                <div className="text-gray-600">Water Count</div>
                                <div className="font-mono">
                                  {comparisonResults.summary.water_count_range.min} - {comparisonResults.summary.water_count_range.max}
                                </div>
                              </div>
                              <div className="p-3 bg-purple-50 rounded">
                                <div className="text-gray-600">Hydrophobicity</div>
                                <div className="font-mono">
                                  {comparisonResults.summary.hydrophobicity_range.min.toFixed(2)} - {comparisonResults.summary.hydrophobicity_range.max.toFixed(2)}
                                </div>
                              </div>
                            </div>
                          </div>

                          {Object.keys(comparisonResults.rmsd_matrix).length > 0 && (
                            <div>
                              <h3 className="font-semibold mb-3">RMSD Matrix</h3>
                              <div className="overflow-x-auto">
                                <table className="min-w-full text-sm">
                                  <thead>
                                    <tr className="bg-gray-50">
                                      <th className="px-4 py-2 text-left">Comparison</th>
                                      <th className="px-4 py-2 text-right">Antigen RMSD</th>
                                      <th className="px-4 py-2 text-right">Antibody RMSD</th>
                                    </tr>
                                  </thead>
                                  <tbody>
                                    {Object.entries(comparisonResults.rmsd_matrix).map(([key, value]: [string, any]) => (
                                      <tr key={key} className="border-t">
                                        <td className="px-4 py-2">{key.replace('_vs_', ' vs ')}</td>
                                        <td className="px-4 py-2 text-right font-mono">
                                          {value.antigen_rmsd?.toFixed(3) || 'N/A'} A
                                        </td>
                                        <td className="px-4 py-2 text-right font-mono">
                                          {value.antibody_rmsd?.toFixed(3) || 'N/A'} A
                                        </td>
                                      </tr>
                                    ))}
                                  </tbody>
                                </table>
                              </div>
                            </div>
                          )}
                        </div>
                                  ) : (
                                    <p className="text-gray-500 text-center py-8">
                                      Select multiple structures and click Compare to see comparison results
                                    </p>
                                  )}
                                </CardContent>
                              </Card>
                            </TabsContent>

                            <TabsContent value="epitope">
                              <Card>
                                <CardContent className="pt-6">
                                  {alignmentResults ? (
                                    <div className="space-y-6">
                                      <div>
                                        <h3 className="font-semibold mb-3">Alignment Summary</h3>
                                        <div className="grid grid-cols-2 md:grid-cols-4 gap-4 text-sm">
                                          <div className="p-3 bg-blue-50 rounded">
                                            <div className="text-gray-600">Structures Analyzed</div>
                                            <div className="font-mono text-lg">{alignmentResults.summary.total_structures}</div>
                                          </div>
                                          {Object.entries(alignmentResults.summary.shared_epitope_positions).map(([chain, count]) => (
                                            <div key={chain} className="p-3 bg-green-50 rounded">
                                              <div className="text-gray-600">Shared Epitope (Chain {chain})</div>
                                              <div className="font-mono text-lg">{count} residues</div>
                                            </div>
                                          ))}
                                        </div>
                                      </div>

                                      <div>
                                        <div className="flex items-center justify-between mb-3">
                                          <h3 className="font-semibold">Epitope Heatmap</h3>
                                          <div className="flex items-center gap-2">
                                            <label className="text-sm text-gray-600">Color by:</label>
                                            <select
                                              value={epitopeColorMode}
                                              onChange={(e) => setEpitopeColorMode(e.target.value as EpitopeColorMode)}
                                              className="text-sm border rounded px-2 py-1"
                                            >
                                              <option value="shared">Shared Epitope</option>
                                              <option value="interaction">Interaction Type</option>
                                              <option value="strength">Contact Strength</option>
                                            </select>
                                          </div>
                                        </div>
                                        {Object.entries(alignmentResults.epitope_heatmaps).map(([chainId, heatmapData]) => (
                                          <div key={chainId} className="mb-6">
                                            <h4 className="text-sm font-medium text-gray-700 mb-2">Antigen Chain {chainId}</h4>
                                            <div className="overflow-x-auto">
                                              <div className="flex flex-wrap gap-1">
                                                {heatmapData.heatmap.map((row) => {
                                                  const isShared = heatmapData.shared_positions.includes(row.position);
                                                  const epitopeCount = Object.values(row.antibodies).filter(ab => ab.is_epitope).length;
                                                  const totalStructures = alignmentResults.summary.total_structures;
                                                  const breakdown = row.combined_breakdown;
                                      
                                                  let style: React.CSSProperties = {};
                                                  let className = 'w-6 h-6 flex items-center justify-center text-xs font-mono rounded';
                                                  let tooltipText = `${row.residue}${row.position}`;
                                      
                                                  if (epitopeColorMode === 'shared') {
                                                    if (epitopeCount > 0) {
                                                      if (isShared) {
                                                        className += ' bg-red-500 text-white';
                                                      } else if (epitopeCount === totalStructures - 1) {
                                                        className += ' bg-orange-400 text-white';
                                                      } else if (epitopeCount >= totalStructures / 2) {
                                                        className += ' bg-yellow-400';
                                                      } else {
                                                        className += ' bg-yellow-200';
                                                      }
                                                    } else {
                                                      className += ' bg-gray-100';
                                                    }
                                                    tooltipText += `: ${epitopeCount}/${totalStructures} structures`;
                                                  } else if (epitopeColorMode === 'interaction' && breakdown) {
                                                    if (epitopeCount > 0 && breakdown.colors && breakdown.colors.length > 0) {
                                                      if (breakdown.colors.length === 1) {
                                                        style.backgroundColor = breakdown.colors[0];
                                                      } else {
                                                        const segments = breakdown.colors.map((color, i) => {
                                                          const start = (i / breakdown.colors.length) * 100;
                                                          const end = ((i + 1) / breakdown.colors.length) * 100;
                                                          return `${color} ${start}%, ${color} ${end}%`;
                                                        }).join(', ');
                                                        style.background = `linear-gradient(to right, ${segments})`;
                                                      }
                                                      const needsWhiteText = breakdown.primary_color && 
                                                        ['#FF0000', '#FF6666', '#0000FF', '#800080'].includes(breakdown.primary_color);
                                                      if (needsWhiteText) className += ' text-white';
                                                    } else {
                                                      className += ' bg-gray-100';
                                                    }
                                                    tooltipText += breakdown?.primary_type ? `: ${breakdown.primary_type}` : '';
                                                  } else if (epitopeColorMode === 'strength' && breakdown) {
                                                    if (epitopeCount > 0) {
                                                      const strength = breakdown.max_strength || 0;
                                                      const intensity = Math.min(strength / 4.0, 1.0);
                                                      const r = Math.round(245 - intensity * 165);
                                                      const g = Math.round(245 - intensity * 245);
                                                      const b = Math.round(245 - intensity * 245);
                                                      style.backgroundColor = `rgb(${r}, ${g}, ${b})`;
                                                      if (intensity > 0.5) className += ' text-white';
                                                    } else {
                                                      className += ' bg-gray-100';
                                                    }
                                                    tooltipText += breakdown?.max_strength ? `: strength ${breakdown.max_strength.toFixed(1)}` : '';
                                                  } else {
                                                    className += ' bg-gray-100';
                                                  }
                                      
                                                  return (
                                                    <div
                                                      key={row.position}
                                                      className={className}
                                                      style={style}
                                                      title={tooltipText}
                                                    >
                                                      {row.residue}
                                                    </div>
                                                  );
                                                })}
                                              </div>
                                            </div>
                                            {epitopeColorMode === 'shared' && (
                                              <div className="flex gap-4 mt-2 text-xs text-gray-600">
                                                <span className="flex items-center gap-1">
                                                  <div className="w-3 h-3 bg-red-500 rounded"></div> Shared epitope
                                                </span>
                                                <span className="flex items-center gap-1">
                                                  <div className="w-3 h-3 bg-orange-400 rounded"></div> Most structures
                                                </span>
                                                <span className="flex items-center gap-1">
                                                  <div className="w-3 h-3 bg-yellow-400 rounded"></div> Some structures
                                                </span>
                                                <span className="flex items-center gap-1">
                                                  <div className="w-3 h-3 bg-gray-100 rounded border"></div> Not epitope
                                                </span>
                                              </div>
                                            )}
                                            {epitopeColorMode === 'interaction' && (
                                              <div className="flex flex-wrap gap-3 mt-2 text-xs text-gray-600">
                                                <span className="flex items-center gap-1">
                                                  <div className="w-3 h-3 rounded" style={{backgroundColor: '#FF0000'}}></div> Strong H-bond
                                                </span>
                                                <span className="flex items-center gap-1">
                                                  <div className="w-3 h-3 rounded" style={{backgroundColor: '#FF6666'}}></div> H-bond
                                                </span>
                                                <span className="flex items-center gap-1">
                                                  <div className="w-3 h-3 rounded" style={{backgroundColor: '#0000FF'}}></div> Salt bridge
                                                </span>
                                                <span className="flex items-center gap-1">
                                                  <div className="w-3 h-3 rounded" style={{backgroundColor: '#800080'}}></div> Pi-Pi
                                                </span>
                                                <span className="flex items-center gap-1">
                                                  <div className="w-3 h-3 rounded" style={{backgroundColor: '#90EE90'}}></div> Hydrophobic
                                                </span>
                                                <span className="flex items-center gap-1">
                                                  <div className="w-3 h-3 rounded" style={{backgroundColor: '#808080'}}></div> Van der Waals
                                                </span>
                                              </div>
                                            )}
                                            {epitopeColorMode === 'strength' && (
                                              <div className="flex items-center gap-2 mt-2 text-xs text-gray-600">
                                                <span>Contact Strength:</span>
                                                <div className="flex items-center">
                                                  <div className="w-16 h-3 rounded" style={{background: 'linear-gradient(to right, #F5F5F5, #FF0000)'}}></div>
                                                  <span className="ml-1">0</span>
                                                  <span className="ml-2">→</span>
                                                  <span className="ml-2">4</span>
                                                </div>
                                              </div>
                                            )}
                                          </div>
                                        ))}
                                      </div>

                                      <div>
                                        <h3 className="font-semibold mb-3">Paratope Analysis (CDR Usage)</h3>
                                        {Object.entries(alignmentResults.paratope_summary).map(([chainId, summary]) => (
                                          <div key={chainId} className="mb-4">
                                            <h4 className="text-sm font-medium text-gray-700 mb-2">Antibody Chain {chainId}</h4>
                                            <div className="grid grid-cols-4 gap-2 text-sm">
                                              {Object.entries(summary.cdr_usage).map(([region, count]) => (
                                                <div key={region} className={`p-2 rounded ${
                                                  region === 'CDR1' ? 'bg-coral-100' :
                                                  region === 'CDR2' ? 'bg-teal-100' :
                                                  region === 'CDR3' ? 'bg-yellow-100' : 'bg-gray-100'
                                                }`}>
                                                  <span className="text-gray-600">{region}:</span>
                                                  <span className="font-mono ml-2">{count} contacts</span>
                                                </div>
                                              ))}
                                            </div>
                                          </div>
                                        ))}
                                      </div>

                                      <div>
                                        <h3 className="font-semibold mb-3">Structure Details</h3>
                                        {alignmentResults.structures.map((structure) => (
                                          <div key={structure.structure_id} className="mb-4 p-3 bg-gray-50 rounded">
                                            <div className="flex items-center gap-2 mb-2">
                                              <h4 className="font-medium">{structure.filename}</h4>
                                              {structure.is_reference && (
                                                <span className="text-xs bg-blue-100 text-blue-700 px-2 py-0.5 rounded">Reference</span>
                                              )}
                                            </div>
                                            <div className="grid grid-cols-2 gap-4 text-sm">
                                              <div>
                                                <span className="text-gray-600">Epitope residues:</span>
                                                <span className="font-mono ml-2">{structure.epitope_residues.length}</span>
                                              </div>
                                              <div>
                                                <span className="text-gray-600">Paratope chains:</span>
                                                <span className="font-mono ml-2">{Object.keys(structure.paratope_data).length}</span>
                                              </div>
                                            </div>
                                            {Object.entries(structure.paratope_data).map(([chain, pdata]) => (
                                              <div key={chain} className="mt-3">
                                                <div className="text-sm">
                                                  <span className="text-gray-600">Chain {chain} ({pdata.chain_type}):</span>
                                                  <span className="font-mono ml-2">
                                                    {pdata.total_paratope_residues} paratope residues
                                                    (CDR1: {pdata.cdr_contact_summary.CDR1}, 
                                                     CDR2: {pdata.cdr_contact_summary.CDR2}, 
                                                     CDR3: {pdata.cdr_contact_summary.CDR3})
                                                  </span>
                                                </div>
                                                <div className="mt-2 overflow-x-auto">
                                                  <div className="flex flex-wrap gap-1">
                                                    {pdata.paratope_residues.map((res) => {
                                                      const breakdown = res.interaction_breakdown;
                                                      let style: React.CSSProperties = {};
                                                      let className = 'w-6 h-6 flex items-center justify-center text-xs font-mono rounded';
                                                      
                                                      if (epitopeColorMode === 'interaction' && breakdown) {
                                                        if (breakdown.colors && breakdown.colors.length > 0) {
                                                          if (breakdown.colors.length === 1) {
                                                            style.backgroundColor = breakdown.colors[0];
                                                          } else {
                                                            const segments = breakdown.colors.map((color, i) => {
                                                              const start = (i / breakdown.colors.length) * 100;
                                                              const end = ((i + 1) / breakdown.colors.length) * 100;
                                                              return `${color} ${start}%, ${color} ${end}%`;
                                                            }).join(', ');
                                                            style.background = `linear-gradient(to right, ${segments})`;
                                                          }
                                                          const needsWhiteText = breakdown.primary_color && 
                                                            ['#FF0000', '#FF6666', '#0000FF', '#800080'].includes(breakdown.primary_color);
                                                          if (needsWhiteText) className += ' text-white';
                                                        } else {
                                                          className += ' bg-gray-200';
                                                        }
                                                      } else if (epitopeColorMode === 'strength' && breakdown) {
                                                        const strength = breakdown.max_strength || 0;
                                                        const intensity = Math.min(strength / 4.0, 1.0);
                                                        const r = Math.round(245 - intensity * 165);
                                                        const g = Math.round(245 - intensity * 245);
                                                        const b = Math.round(245 - intensity * 245);
                                                        style.backgroundColor = `rgb(${r}, ${g}, ${b})`;
                                                        if (intensity > 0.5) className += ' text-white';
                                                      } else {
                                                        const regionColors: Record<string, string> = {
                                                          'CDR1': 'bg-red-200',
                                                          'CDR2': 'bg-teal-200',
                                                          'CDR3': 'bg-yellow-200',
                                                          'Framework': 'bg-gray-200'
                                                        };
                                                        className += ` ${regionColors[res.region] || 'bg-gray-200'}`;
                                                      }
                                                      
                                                      const tooltipText = epitopeColorMode === 'interaction' && breakdown?.primary_type
                                                        ? `${res.residue_1letter}${res.position} (${res.region}): ${breakdown.primary_type}`
                                                        : epitopeColorMode === 'strength' && breakdown?.max_strength
                                                        ? `${res.residue_1letter}${res.position} (${res.region}): strength ${breakdown.max_strength.toFixed(1)}`
                                                        : `${res.residue_1letter}${res.position} (${res.region})`;
                                                      
                                                      return (
                                                        <div
                                                          key={res.position}
                                                          className={className}
                                                          style={style}
                                                          title={tooltipText}
                                                        >
                                                          {res.residue_1letter}
                                                        </div>
                                                      );
                                                    })}
                                                  </div>
                                                </div>
                                              </div>
                                            ))}
                                            {!structure.is_reference && Object.entries(structure.sequence_alignments).map(([chain, alignment]) => (
                                              <div key={chain} className="mt-2 text-sm">
                                                <span className="text-gray-600">Antigen {chain} alignment:</span>
                                                <span className="font-mono ml-2">{alignment.identity}% identity (score: {alignment.score.toFixed(1)})</span>
                                              </div>
                                            ))}
                                          </div>
                                        ))}
                                      </div>
                                    </div>
                                  ) : (
                                    <p className="text-gray-500 text-center py-8">
                                      Select structures and click "Epitope/Paratope Alignment" to analyze epitope mapping
                                    </p>
                                  )}
                                </CardContent>
                              </Card>
                            </TabsContent>
                          </Tabs>
                        )}
          </div>
        </div>
      </main>

      {loading && (
        <div className="fixed inset-0 bg-black bg-opacity-30 flex items-center justify-center z-50">
          <div className="bg-white p-6 rounded-lg shadow-lg">
            <div className="animate-spin rounded-full h-8 w-8 border-b-2 border-blue-600 mx-auto"></div>
            <p className="mt-4 text-gray-600">Processing...</p>
          </div>
        </div>
      )}

      {contextMenu.visible && (
        <div
          className="fixed bg-white border rounded-lg shadow-lg py-1 z-50"
          style={{ left: contextMenu.x, top: contextMenu.y }}
          onClick={(e) => e.stopPropagation()}
        >
          <div className="px-3 py-1 text-xs text-gray-500 border-b">
            {contextMenu.resn} {contextMenu.resi} (Chain {contextMenu.chain})
          </div>
          <button
            className="w-full px-3 py-2 text-sm text-left hover:bg-gray-100"
            onClick={handleCenterOnResidue}
          >
            Center on residue
          </button>
          <button
            className="w-full px-3 py-2 text-sm text-left hover:bg-gray-100"
            onClick={handleShowAsSticks}
          >
            Show as sticks
          </button>
          <button
            className="w-full px-3 py-2 text-sm text-left hover:bg-gray-100"
            onClick={handleShowAsSpheres}
          >
            Show as spheres
          </button>
        </div>
      )}
    </div>
  );
}

export default App
