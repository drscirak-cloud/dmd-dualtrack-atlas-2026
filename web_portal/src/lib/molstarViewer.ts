/* Interactive 3D Molecular Viewer wrapper using PDBe Mol* (all 5 benchmark PDBs: 9D58, 3UUN, 9EC1, 1EG4, 8YT8).
 * Every focusResidues entry uses verified RCSB mmCIF auth_residue_number coordinates:
 *   - 8YT8 Chain E (murine cryo-EM): -7 offset vs human NP_003997.2 (0/331 sequence differences across resolved residues)
 *   - 9D58 Chain A: +2 offset vs human NP_003997.2 (starts at human Tyr11 = auth 13; carries Cys-Lite C188S at auth 190)
 *   - 3UUN Chain A: 0 offset (exact human numbering)
 *   - 9EC1 Chain A: -2929 offset (human Arg2937 / major allele crystal Gln2937 = auth 8)
 *   - 1EG4 Chain A: -3000 offset (human Gly3059/Cys3207/Arg3232 = auth 59/207/232)
 */

export interface StructurePreset {
  id: string;
  pdbId: string;
  chainId: string;
  title: string;
  subtitle: string;
  focusResidues: number[];
  highlightColor: { r: number; g: number; b: number };
  summary: string;
}

export const STRUCTURE_PRESETS: StructurePreset[] = [
  {
    id: '8yt8_c3313f',
    pdbId: '8yt8',
    chainId: 'E',
    title: '8YT8 (ZZ-Zn2+): p.Cys3313Phe & Cys4 Site',
    subtitle: 'Human Cys3313/3316/3337/3340 (murine 8YT8 E:3306/3309/3330/3333, -7 offset)',
    focusResidues: [3306, 3309, 3330, 3333],
    highlightColor: { r: 188, g: 60, b: 41 },
    summary:
      'Apo ThermoMPNN strips heteroatoms and scores p.Cys3313Phe at -0.30 kcal/mol (all 8 pathogenic Zn2+-Cys alleles in Broad-133 score -0.30 to +0.93 kcal/mol vs 0 benign). Murine 8YT8 Chain E is 100.0% sequence-identical to human NP_003997.2 across all 331 resolved residues (uniform -7 PDB numbering offset).',
  },
  {
    id: '8yt8_h3309r',
    pdbId: '8yt8',
    chainId: 'E',
    title: '8YT8 (ZZ): VAL_01 VUS p.His3309Arg',
    subtitle: 'Clinical BMD illustration · Human His3309 (murine 8YT8 E:3302, -7 offset)',
    focusResidues: [3302],
    highlightColor: { r: 0, g: 70, b: 139 },
    summary:
      'Clinical VUS p.His3309Arg (also in Broad-133 via LOVD) receives provisional PP3_Moderate (Pejaver 2022 REVEL calibration archived in academic Table S17; PM2_Supporting withheld pending local gnomAD read-depth verification), with concordant qualitative support from 8YT8 stability (+1.38 kcal/mol, pct 90.2 of 398 ZZ SNVs), ESM1b (-12.99), and AlphaMissense (0.9996).',
  },
  {
    id: '8yt8_benign_fp',
    pdbId: '8yt8',
    chainId: 'E',
    title: '8YT8 (ZZ-Zn2+): Benign Controls H3350Y & Y3354C',
    subtitle: 'Human His3350/Tyr3354 (murine 8YT8 E:3343/3347, -7 offset)',
    focusResidues: [3343, 3347],
    highlightColor: { r: 90, g: 138, b: 181 },
    summary:
      'Both benign ZZ controls preserve intact 4/4 Zn2+ coordination and benign apo ThermoMPNN ddG (-0.46 and +0.12 kcal/mol), whereas AlphaMissense (0.943, 0.726) exceeds standard pathogenicity cutoffs.',
  },
  {
    id: '8yt8_p3320',
    pdbId: '8yt8',
    chainId: 'E',
    title: '8YT8 (ZZ): p.Pro3320Leu & p.Pro3320Thr',
    subtitle: 'Human Pro3320 (murine 8YT8 E:3313, -7 offset) · Fold destabilization',
    focusResidues: [3313],
    highlightColor: { r: 143, g: 58, b: 94 },
    summary:
      'Both pathogenic Pro3320 substitutions destabilize the ZZ fold directly (apo ThermoMPNN +1.02 and +1.11 kcal/mol, pct 79.9 and 82.7) while leaving all four Zn2+ cysteines intact.',
  },
  {
    id: '9d58_abd1',
    pdbId: '9d58',
    chainId: 'A',
    title: '9D58 (ABD1): Core Destabilization (429/501 Strict-98 Pairs)',
    subtitle: 'Human Leu54/Leu108/Trp112/Arg145/Ala171/Pro223 (9D58 A:56/110/114/147/173/225, +2 offset)',
    focusResidues: [56, 110, 114, 147, 173, 225],
    highlightColor: { r: 0, g: 70, b: 139 },
    summary:
      'ABD1 structure 9D58 (Chain A +2 offset starting at Tyr11; C188S at auth 190) accounts for 429 of 501 within-same-PDB pairs in Strict-98. Apo ThermoMPNN reaches 0.970 concordance on 9D58 (vs AlphaMissense 0.972, ESM1b 0.932, no-gnomAD 0.754) and ranks 5 of 6 Henderson 2010 unfolding mutants >= 75th percentile (p = 0.0046).',
  },
  {
    id: '1eg4_wwef',
    pdbId: '1eg4',
    chainId: 'A',
    title: '1EG4 (WW-EF Interface): Domain Boundary & Apo Collapse',
    subtitle: 'Human Gly3059/Cys3207/Arg3232 (1EG4 A:59/207/232, -3000 offset)',
    focusResidues: [59, 207, 232],
    highlightColor: { r: 184, g: 104, b: 15 },
    summary:
      'WW-EF structure 1EG4 (27 within-PDB pairs in Strict-98: 3 P/LP, 9 B/LB) defines an explicit domain boundary where both apo ThermoMPNN (0.481) and ESM1b (0.481) collapse to chance because beta-dystroglycan interface disruption operates beyond monomer stability (vs AlphaMissense 0.667, binary gnomAD 0.778).',
  },
  {
    id: '3uun_sr1',
    pdbId: '3uun',
    chainId: 'A',
    title: '3UUN (SR1): Splicing-First Triage (c.1310C>G & c.1351G>T)',
    subtitle: 'Human Ala437 & Asp451 (exact numbering) · Cryptic exonic splice shifts',
    focusResidues: [437, 451],
    highlightColor: { r: 143, g: 58, b: 94 },
    summary:
      'Both pathogenic alleles carry high OpenSpliceAI MANE-10kb signals (c.1310C>G: 0.797, 26 nt cryptic donor shift; c.1351G>T: 0.897, 28 nt shift) while AlphaMissense scores benign. Checking splicing first prevents misapplying protein benignity criteria.',
  },
  {
    id: '9ec1_r2937q',
    pdbId: '9ec1',
    chainId: 'A',
    title: '9EC1 (SR24): Construct-Masked Control p.Arg2937Gln',
    subtitle: 'Human Arg2937 / Crystal major allele Gln2937 (9EC1 A:8, -2929 offset)',
    focusResidues: [8],
    highlightColor: { r: 106, g: 76, b: 123 },
    summary:
      'Human RefSeq carries rare Arg2937 whereas crystal structure 9EC1 carries the major allele Gln2937 (gnomAD AF 0.923). Position 2937 is masked across all v4.16 saturation-atlas JSON, bigBed, and bigWig outputs (0/27 construct leaks).',
  },
];

let scriptPromise: Promise<void> | null = null;
let viewerInstance: any = null;
let mountSeq = 0;

function loadPdbeMolstar(): Promise<void> {
  if ((window as any).PDBeMolstarPlugin) return Promise.resolve();
  if (!scriptPromise) {
    scriptPromise = new Promise((resolve, reject) => {
      const s = document.createElement('script');
      s.src = 'https://cdn.jsdelivr.net/npm/pdbe-molstar@3.2.0/build/pdbe-molstar-plugin.js';
      s.async = true;
      s.onload = () => resolve();
      s.onerror = () => reject(new Error('Could not load PDBe Mol* script from CDN'));
      document.head.appendChild(s);
    });
  }
  return scriptPromise;
}

export function disposeMolstarViewer(): void {
  mountSeq += 1;
  if (!viewerInstance) return;
  try {
    viewerInstance.plugin?.dispose?.();
    viewerInstance.clear?.();
  } catch {
    // Non-fatal disposal fallback
  }
  viewerInstance = null;
}

export async function mountMolstarPreset(container: HTMLElement, preset: StructurePreset): Promise<void> {
  disposeMolstarViewer();
  const seq = mountSeq;
  container.innerHTML = `<div style="padding:1.25rem;color:#525b66;font-size:0.9rem;">Loading RCSB PDB <strong>${preset.pdbId.toUpperCase()}</strong> (chain ${preset.chainId}) in interactive Mol* viewer...</div>`;
  try {
    await loadPdbeMolstar();
    if (seq !== mountSeq || !container.isConnected) return;
    const PluginCtor = (window as any).PDBeMolstarPlugin;
    if (!PluginCtor) throw new Error('PDBeMolstarPlugin unavailable');

    container.innerHTML = '';
    const inst = new PluginCtor();
    viewerInstance = inst;
    const options = {
      customData: {
        url: `https://files.rcsb.org/download/${preset.pdbId.toUpperCase()}.cif`,
        format: 'cif',
      },
      alphafoldView: false,
      bgColor: { r: 255, g: 255, b: 255 },
      hideControls: false,
      hideCanvasControls: ['expand', 'animation'],
      landscape: true,
    };
    inst.render(container, options);

    if (inst.events?.loadComplete) {
      inst.events.loadComplete.subscribe(() => {
        if (seq !== mountSeq || !container.isConnected) return;
        try {
          const data = preset.focusResidues.map((res) => ({
            auth_asym_id: preset.chainId,
            auth_residue_number: res,
            color: preset.highlightColor,
            focus: true,
          }));
          inst.visual.select({ data, nonSelectedColor: { r: 215, g: 222, b: 230 } });
        } catch {
          // Non-fatal fallback
        }
      });
    }
  } catch (err) {
    container.innerHTML = `
      <div style="padding:1.5rem;color:#1a1a1a;">
        <h3 style="margin-top:0;">Interactive Mol* Viewer Offline Fallback</h3>
        <p style="color:#525b66;">Live CDN/RCSB structure streaming is unavailable in this network context (${String(err)}).</p>
        <p><strong>Selected structure:</strong> RCSB PDB <code>${preset.pdbId.toUpperCase()}</code> (chain <code>${preset.chainId}</code>), verified author focus residues <code>${preset.focusResidues.join(', ')}</code>.</p>
        <p><a href="https://www.rcsb.org/3d-view/${preset.pdbId.toUpperCase()}" target="_blank" rel="noopener noreferrer">Open ${preset.pdbId.toUpperCase()} directly on RCSB PDB</a></p>
      </div>`;
  }
}
