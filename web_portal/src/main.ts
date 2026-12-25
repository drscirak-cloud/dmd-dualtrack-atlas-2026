import './styles/main.css';
import rawData from './data/dmd_v3_2_5_dataset.json';
import type { DeletionRecord, DmdDataset, MissenseRecord } from './lib/types';
import {
  downloadCsv,
  enhanceSortableTable,
  enhanceSubTabs,
  escHtml,
  initColorSchemeToggle,
  initDetailDialog,
} from './lib/uiHelpers';
import {
  renderBrierForestSvg,
  renderDmdLocusIdeogramSvg,
  renderGherardiScatterSvg,
  renderMissenseQuadrantSvg,
} from './lib/charts';
import { disposeMolstarViewer, mountMolstarPreset, STRUCTURE_PRESETS } from './lib/molstarViewer';
import {
  COLAB_V4_URL,
  DMD_LOCUS_END,
  DMD_LOCUS_START,
  fmtOffsetV4,
  formatClinVarAlleleV4,
  formatGnomadAlleleV4,
  loadV4CodingRows,
  loadV4HighSpliceRows,
  loadV4Manifest,
  REGION_CLASS_LABELS,
  resolveAndValidateQueryV4,
  type V4BaseLookup,
  type V4Manifest,
} from './lib/atlasV4';
import { renderSubmitView, wireSubmitView } from './lib/submitHelpers';

const DATA = rawData as unknown as DmdDataset;

type RouteKey = 'overview' | 'saturation' | 'deletions' | 'missense' | 'structures' | 'ucsc' | 'submit' | 'methods';
const ROUTES: RouteKey[] = ['overview', 'saturation', 'deletions', 'missense', 'structures', 'ucsc', 'submit', 'methods'];
let pendingSubmitVariant = '';

const mainEl = document.getElementById('main-content') as HTMLElement;
const dialogEl = document.getElementById('detailDialog') as HTMLDialogElement;
const themeBtn = document.getElementById('themeToggleBtn') as HTMLButtonElement;
const installBtn = document.getElementById('installPwaBtn') as HTMLButtonElement;

const modal = initDetailDialog(dialogEl);
initColorSchemeToggle(themeBtn);

// PWA Service Worker & Install Prompt
if ('serviceWorker' in navigator && window.location.protocol.startsWith('http')) {
  window.addEventListener('load', () => {
    navigator.serviceWorker.register('./sw.js').catch(() => {});
  });
}

let deferredPrompt: any = null;
window.addEventListener('beforeinstallprompt', (e: Event) => {
  e.preventDefault();
  deferredPrompt = e;
  installBtn.hidden = false;
});
installBtn.addEventListener('click', async () => {
  if (!deferredPrompt) return;
  deferredPrompt.prompt();
  await deferredPrompt.userChoice;
  deferredPrompt = null;
  installBtn.hidden = true;
});

function fmtNum(v: number | null | undefined, digits = 2, suffix = ''): string {
  if (v === null || v === undefined || Number.isNaN(v)) return 'NA';
  return `${v.toFixed(digits)}${suffix}`;
}

function ucscRegionUrl(start: number, end: number, pad = 2500): string {
  const a = Math.max(1, start - pad);
  const b = end + pad;
  return `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chrX:${a}-${b}`;
}

function openDeletionModal(delId: string): void {
  const d = DATA.deletions.find((x) => x.id === delId);
  if (!d) return;

  const seedTable = d.seeds.length
    ? `
      <h3>5-Seed AlphaFold2 / OpenMM Paired Triples (Track 1)</h3>
      <div class="table-wrapper" tabindex="0" role="region" aria-label="Per-seed structural metrics">
        <table class="data-table" style="min-inline-size:520px">
          <thead><tr><th>Seed</th><th class="num">Chimera pLDDT</th><th class="num">wtL pLDDT</th><th class="num">wtR pLDDT</th><th class="num">DeltaSASA (A^2)</th><th class="num">Backbone Strain (deg)</th><th>Strict QC</th></tr></thead>
          <tbody>
            ${d.seeds
              .map(
                (s) => `<tr>
                  <th>Seed ${s.seed}</th>
                  <td class="num">${fmtNum(s.chim_plddt, 2)}</td>
                  <td class="num">${fmtNum(s.wtL_plddt, 2)}</td>
                  <td class="num">${fmtNum(s.wtR_plddt, 2)}</td>
                  <td class="num">${fmtNum(s.delta_sasa_A2, 2)}</td>
                  <td class="num">${fmtNum(s.backbone_strain_deg, 2)}</td>
                  <td><span class="badge ${s.passed_strict ? 'badge-teal' : 'badge-slate'}">${s.passed_strict ? 'PASS' : 'FAIL'}</span></td>
                </tr>`
              )
              .join('')}
          </tbody>
        </table>
      </div>`
    : '<p class="kpi-sub">Not among the 134 canonical SR-to-SR junctions modeled in Track 1.</p>';

  const html = `
    <div class="kv-grid">
      <div class="kv-item"><div class="kv-k">Fusion Junction</div><div class="kv-v mono">${escHtml(d.fusion)}</div></div>
      <div class="kv-item"><div class="kv-k">Deleted Span (GRCh38)</div><div class="kv-v mono">chrX:${d.grch38Start.toLocaleString()}-${d.grch38End.toLocaleString()}</div></div>
      <div class="kv-item"><div class="kv-k">Deleted AA (Dp427m)</div><div class="kv-v">${d.deletedAA} AA (Ex${d.exonStart}-Ex${d.exonEnd})</div></div>
      <div class="kv-item"><div class="kv-k">Derived Length Class</div><div class="kv-v">${escHtml(d.derivedLenClass)}</div></div>
      <div class="kv-item"><div class="kv-k">eDystrophin Class</div><div class="kv-v">${escHtml(d.eDystrophin)}</div></div>
      <div class="kv-item"><div class="kv-k">1D Junction KD Delta</div><div class="kv-v">${fmtNum(d.kdDelta, 4)}</div></div>
      <div class="kv-item"><div class="kv-k">Primary QC (WT&ge;70)</div><div class="kv-v">${d.qcStrictV323 ? `PASS (${d.nTriplesStrict}/5)` : `FAIL (${d.nTriplesStrict}/5)`}</div></div>
      <div class="kv-item"><div class="kv-k">Relaxed-Flank QC (WT&ge;65)</div><div class="kv-v">${d.qcSensBV324 ? `PASS (${d.nTriplesSensB}/5)` : `FAIL (${d.nTriplesSensB}/5)`}</div></div>
      <div class="kv-item"><div class="kv-k">DeltaSASA Primary / Relaxed</div><div class="kv-v">${fmtNum(d.deltaSasaStrict, 2, ' A^2')} / ${fmtNum(d.deltaSasaSensB, 2, ' A^2')}</div></div>
      <div class="kv-item"><div class="kv-k">Clinical Cohort (n=20)</div><div class="kv-v">${d.inClinical20 ? `${d.dmdCount} DMD / ${d.bmdCount} BMD (n=${d.classifiedN})` : 'Outside primary 20'}</div></div>
      <div class="kv-item"><div class="kv-k">Gherardi 2017 WB</div><div class="kv-v">${d.inGherardi8 ? `${fmtNum(d.gherardiWB, 1, '%')} (${escHtml(d.gherardiPatient)})` : 'Not in Gherardi 8'}</div></div>
      <div class="kv-item"><div class="kv-k">60-Junction Presence</div><div class="kv-v">${escHtml(d.presence60Cat.replace('Descriptive_Presence_', ''))}</div></div>
    </div>
    ${seedTable}
    <div style="margin-block-start:1rem;display:flex;gap:0.6rem;flex-wrap:wrap;">
      <a class="btn btn-primary btn-sm" href="${ucscRegionUrl(d.grch38Start, d.grch38End, 5000)}" target="_blank" rel="noopener noreferrer">Open Span in UCSC Genome Browser (hg38)</a>
    </div>
  `;
  modal.open(`In-Frame Deletion · ${d.cohortTag}`, `${d.id} (${d.fusion})`, html);
}

function openMissenseModal(blindedId: string): void {
  const m = DATA.missense.find((x) => x.blindedId === blindedId);
  if (!m) return;

  const spliceDetail =
    m.openSpliceAI >= 0.5
      ? `<div class="callout callout-crimson">
          <strong>High-Impact OpenSpliceAI MANE 10kb Signal (maxDelta = ${m.openSpliceAI.toFixed(4)}):</strong>
          Donor loss ${m.donorLossDelta.toFixed(4)} (tx ${m.donorLossDistBp >= 0 ? '+' : ''}${m.donorLossDistBp} bp, chrX:${m.donorLossPos}),
          Donor gain ${m.donorGainDelta.toFixed(4)} (tx ${m.donorGainDistBp >= 0 ? '+' : ''}${m.donorGainDistBp} bp, chrX:${m.donorGainPos}),
          Acceptor loss ${m.acceptorLossDelta.toFixed(4)} (tx ${m.acceptorLossDistBp >= 0 ? '+' : ''}${m.acceptorLossDistBp} bp),
          Acceptor gain ${m.acceptorGainDelta.toFixed(4)} (tx ${m.acceptorGainDistBp >= 0 ? '+' : ''}${m.acceptorGainDistBp} bp).
        </div>`
      : '';

  const znDetail = m.zzZnEvaluable
    ? `<div class="callout callout-amber">
        <strong>8YT8 ZZ-Domain Zn2+ Coordination Geometry:</strong>
        ${m.znLigandsPresent}/4 Cys ligands present (${m.znLigandsLe27A} within 2.7 A), mean Zn-SG ${fmtNum(m.znMeanDistA, 3, ' A')}, max ${fmtNum(m.znMaxDistA, 3, ' A')}, tetrahedral SG-Zn-SG RMSD ${fmtNum(m.znTetRmsdDeg, 2, ' deg')}.
      </div>`
    : '';

  const presetId =
    m.zzZnEvaluable && m.protein === 'p.Cys3313Phe'
      ? '8yt8_c3313f'
      : m.zzZnEvaluable && m.group === 'B/LB'
        ? '8yt8_benign_fp'
        : m.zzZnEvaluable
          ? '8yt8_p3320'
          : m.module.startsWith('M_ABD1')
            ? '9d58_abd1'
            : m.pdbSource.includes('1EG4')
              ? '1eg4_wwef'
              : m.module.includes('SR1')
                ? '3uun_sr1'
                : m.module.includes('SR24')
                  ? '9ec1_r2937q'
                  : null;

  const html = `
    <div class="kv-grid">
      <div class="kv-item"><div class="kv-k">ClinVar &amp; Class</div><div class="kv-v">${escHtml(m.vcv)} (${escHtml(m.group)})</div></div>
      <div class="kv-item"><div class="kv-k">HGVS (NM_004006.3)</div><div class="kv-v mono">${escHtml(m.cdna)} · ${escHtml(m.protein)}</div></div>
      <div class="kv-item"><div class="kv-k">GRCh38 Variant</div><div class="kv-v mono">${escHtml(m.grch38Variant)} (Exon ${m.exon})</div></div>
      <div class="kv-item"><div class="kv-k">Structural Module</div><div class="kv-v">${escHtml(m.module)}</div></div>
      <div class="kv-item"><div class="kv-k">PDB Source</div><div class="kv-v mono">${escHtml(m.pdbSource)}</div></div>
      <div class="kv-item"><div class="kv-k">Track 1 ThermoMPNN ddG</div><div class="kv-v">${fmtNum(m.thermoMPNN, 4, ' kcal/mol')}</div></div>
      <div class="kv-item"><div class="kv-k">Exploratory Composite Rank</div><div class="kv-v">${fmtNum(m.exploratoryCompositeRank, 4)}</div></div>
      <div class="kv-item"><div class="kv-k">Track 2 OpenSpliceAI maxDelta</div><div class="kv-v">${m.openSpliceAI.toFixed(4)}</div></div>
      <div class="kv-item"><div class="kv-k">AlphaMissense (Dp427m)</div><div class="kv-v">${fmtNum(m.alphaMissense, 4)}</div></div>
      <div class="kv-item"><div class="kv-k">Pre-Unblinding Tier</div><div class="kv-v">${escHtml(m.curatedTier)}</div></div>
      <div class="kv-item"><div class="kv-k">Blinded Phase 2 ID</div><div class="kv-v mono">${escHtml(m.blindedId)}</div></div>
    </div>
    ${spliceDetail}
    ${znDetail}
    <div style="margin-block-start:1rem;display:flex;gap:0.6rem;flex-wrap:wrap;">
      <a class="btn btn-primary btn-sm" href="${ucscRegionUrl(m.grch38Pos, m.grch38Pos, 350)}" target="_blank" rel="noopener noreferrer">Open Variant in UCSC Genome Browser (hg38)</a>
      ${presetId ? `<button type="button" class="btn btn-secondary btn-sm" data-jump-preset="${presetId}">Inspect in 3D PDB Viewer</button>` : ''}
    </div>
  `;
  modal.open(`ClinVar Missense Benchmark · ${m.blindedId}`, `${m.protein} (${m.cdna})`, html);

  const jumpBtn = dialogEl.querySelector<HTMLButtonElement>('[data-jump-preset]');
  if (jumpBtn) {
    jumpBtn.addEventListener('click', () => {
      const pid = jumpBtn.dataset.jumpPreset!;
      dialogEl.close();
      selectedPresetId = pid;
      window.location.hash = '#structures';
      renderRoute('structures');
    });
  }
}

/* ==================== VIEW 1: OVERVIEW ==================== */
function renderOverview(): string {
  const ideogram = renderDmdLocusIdeogramSvg(DATA.exons, DATA.pdbModules, DATA.missense);

  return `
    <section class="page-hero">
      <div class="hero-eyebrow">
        <span class="badge badge-teal">Protocol v4.16 · Briefings in Bioinformatics</span>
        <span class="badge badge-indigo">GRCh38 / hg38 · NM_004006.3 (Dp427m)</span>
        <span class="badge badge-slate">6,725,799-SNV Atlas &amp; 100% REVEL-Free Portal/Hub</span>
      </div>
      <h1>Domain-Matched Structural Templates and Cross-Model Splicing Audits Resolve Pitfalls in <em>DMD</em> Variant Triage Across a 6.73-Million-SNV Atlas</h1>
      <p class="lead">
        Executable single-variant triage CLI with explicit offline data-availability flags, 6,725,799-SNV GRCh38 saturation atlas anchored to MANE Select
        <code>NM_004006.3</code> / <code>ENST00000357033.9</code>, rebuilt REVEL-free UCSC Track Hub (<code>ucsc_v4_16</code>),
        within-same-PDB missense concordance decomposition (<code>Strict-98</code>, 5 experimental PDBs),
        cross-model splicing threshold comparison against published muscle RNA, compact in-frame deletion evaluation,
        and a de-identified 6-family clinical case illustration.
      </p>
    </section>

    <section class="grid-4" aria-label="Key project denominators">
      <article class="card kpi-card">
        <span class="kpi-label">Full-Locus Atlas (v4.16)</span>
        <span class="kpi-value">6,725,799</span>
        <span class="kpi-sub">All 2,241,933 bp &times; 3 alt bases · 33,174 coding SNVs · 5,192 construct-masked PDB ddG · 0 REVEL</span>
      </article>
      <article class="card kpi-card">
        <span class="kpi-label">Within-PDB Strict-98</span>
        <span class="kpi-value">0.940</span>
        <span class="kpi-sub">Apo ThermoMPNN (95% CI 0.892-0.978) vs ESM1b 0.888 &amp; binary gnomAD 0.775 (p=0.005) across 501 pairs (9D58: 0.970; 1EG4: 0.481)</span>
      </article>
      <article class="card kpi-card">
        <span class="kpi-label">Muscle RNA Intronic</span>
        <span class="kpi-value">12 / 13</span>
        <span class="kpi-sub">Illumina SpliceAI &amp; Pangolin (92.3%) vs OpenSpliceAI MANE-10kb 6/13 (46.2%, unadjusted McNemar p=0.031)</span>
      </article>
      <article class="card kpi-card">
        <span class="kpi-label">In-Frame SR Deletions</span>
        <span class="kpi-value">-0.0087</span>
        <span class="kpi-sub">Primary n=10 DeltaBrier(B-C1), p=0.55 (MDE 0.057); Relaxed-flank n=14: +0.0055, p=0.60; junction QC p=0.174</span>
      </article>
    </section>

    <section class="grid-2">
      <article class="card">
        <h2>Missense Stability, Domain Boundaries &amp; Splicing First (v4.16)</h2>
        <p>
          Across the streamlined <code>Strict-98</code> exploratory benchmark (<code>53 P/LP</code>, <code>45 B/LB</code>;
          <code>501</code> within-same-PDB pairs + <code>1,884</code> cross-template pairs), within-template concordance
          reverses pooled rankings across identical alleles (<code>+0.115</code> shift on exact-same-90 alleles excluding <code>9EC1</code>, 95% CI <code>+0.036</code> to <code>+0.201</code>):
        </p>
        <ul>
          <li><strong>Within-PDB vs Pooled (Table 1 &amp; Table S3):</strong> Apo ThermoMPNN reaches <code>0.940 [0.892, 0.978]</code> within templates, beating binary gnomAD absence (<code>0.775</code>, paired <code>p = 0.005</code>) and ranking above <code>ESM1b 0.888</code> (<code>p = 0.21</code>), while pooled AUC (<code>0.847</code>) reflects cross-PDB domain-balance confounding. Same-PDB + same-provenance restriction (<code>59</code> alleles, <code>144</code> pairs) yields <code>0.917</code> vs <code>ESM1b 0.861</code>.</li>
          <li><strong>Domain Boundary &amp; Macro-Averages (Table 1 &amp; Table S3):</strong> Stability peaks on ABD1 <code>9D58</code> (<code>0.970</code>, 429 pairs) and collapses to <code>0.481</code> on WW-EF <code>1EG4</code> (27 pairs). Across 72 non-9D58 pairs, apo scores <code>0.764</code> vs binary gnomAD <code>0.903</code> and AlphaMissense <code>0.875</code>; 4-PDB macro-averages are <code>0.839</code> for apo (3-globular <code>0.786</code>) vs <code>0.910</code> AlphaMissense and <code>0.864</code> gnomAD.</li>
          <li><strong>Cross-Model Splicing &amp; Cache Scope (Table 2):</strong> Pair <code>OpenSpliceAI</code> with <code>SpliceAI</code> / <code>Pangolin</code> first: on 13 muscle-RNA intronic variants (&gt;50 bp), SpliceAI/Pangolin detect <code>12/13</code> vs <code>6/13</code> for OpenSpliceAI (<code>p = 0.031</code>; exploratory subsets in <code>Table 2</code>). The offline CLI caches SpliceAI/Pangolin for 236 variants and flags uncached alleles explicitly for external <code>m0, ±500 bp, ENST00000357033</code> lookup. Canonical anchoring prevents 3 AlphaMissense score-tier shifts among clinically benign/likely benign alleles (<code>Table S8</code>).</li>
        </ul>
        <p style="margin-bottom:0;">
          <a class="btn btn-primary btn-sm" href="#saturation">Query 6.73M Atlas</a>
          <a class="btn btn-secondary btn-sm" href="#missense">ClinVar 77 Explorer</a>
          <a class="btn btn-ghost btn-sm" href="#structures">Inspect All 5 PDBs in 3D</a>
        </p>
      </article>

      <article class="card">
        <h2>Compact In-Frame Deletion Evaluation (v4.16)</h2>
        <p>
          Across <code>134</code> canonical spectrin-repeat junctions modeled with 5-seed AlphaFold2/OpenMM triples
          (<code>102/134</code> primary QC, <code>108/134</code> relaxed-flank), adding local hydrophobic <code>DeltaSASA</code>
          to sequence predictors (<code>Model B</code>) yields no clinical Brier gain over the compact benchmark:
        </p>
        <ul>
          <li><strong>Primary QC (10 junctions, 33 patients):</strong> <code>DeltaBrier(B - C1) = -0.0087</code> (95% CI <code>[-0.0444, +0.0253]</code>, exact <code>p = 0.551</code>; observed-variance 80%-power paired-t MDE <code>0.057</code>).</li>
          <li><strong>Relaxed-Flank Sensitivity (14 junctions, 59 patients):</strong> <code>DeltaBrier = +0.0055</code> (<code>[-0.0135, +0.0246]</code>, <code>p = 0.595</code>; MDE <code>0.030</code>; exact same-10 primary junctions remain <code>-0.0090</code>); junction-level QC-bias exact permutation <code>p = 0.1744</code> across all <code>184,756</code> assignments.</li>
          <li><strong>Literature &amp; Biopsies:</strong> 60-junction presence AUC <code>0.481</code> (primary) / <code>0.433</code> (relaxed-flank); Gherardi 2017 biopsies show no consistent correlation (<code>n = 4</code>: <code>rho = -0.400</code>, <code>p = 0.750</code>; exact <code>4 vs 4</code> mean-difference permutation <code>p = 0.143</code>).</li>
        </ul>
        <p style="margin-bottom:0;">
          <a class="btn btn-secondary btn-sm" href="#deletions">Open Deletions &amp; SR Explorer</a>
          <a class="btn btn-ghost btn-sm" href="#ucsc">UCSC Track Hub (ucsc_v4_16)</a>
        </p>
      </article>
    </section>

    <section class="card">
      <h2>DMD Locus Architecture (GRCh38 / hg38 · 79 Exons · PDB Anchors &amp; Pathogenic Missense)</h2>
      <p class="kpi-sub" style="margin-block-end:0.65rem;">Hover exons or structural blocks for exact GRCh38 coordinates. Click any crimson or magenta pathogenic missense pin to inspect details.</p>
      <div class="chart-box">${ideogram}</div>
      <div class="chart-legend">
        <span><span class="legend-swatch" style="background:var(--accent)"></span>Experimental PDB anchor module</span>
        <span><span class="legend-swatch" style="background:var(--amber)"></span>Exon 44 WT flank QC landmark</span>
        <span><span class="legend-swatch" style="background:var(--magenta)"></span>P/LP High OpenSpliceAI (&gt;= 0.50)</span>
        <span><span class="legend-swatch" style="background:var(--crimson)"></span>P/LP Protein/Structural</span>
      </div>
    </section>
  `;
}

/* ==================== VIEW 2: DELETIONS & SR ==================== */
let delFilterSearch = '';
let delFilterCohort = 'all';

function renderDeletions(): string {
  const forestSvg = renderBrierForestSvg(DATA.investigation2Summary);
  const ghSvg = renderGherardiScatterSvg(DATA.deletions);
  const inv1 = DATA.investigation1;
  const p60 = DATA.investigation2Presence60;

  return `
    <section class="page-hero">
      <div class="hero-eyebrow">
        <span class="badge badge-crimson">246 Internal In-Frame Deletions</span>
        <span class="badge badge-indigo">134 SR Junctions Modeled</span>
        <span class="badge badge-amber">Compact Methodological Evaluation (10 Primary / 14 Relaxed-Flank Clinical Junctions)</span>
      </div>
      <h1>In-Frame Deletions &amp; Spectrin-Repeat Junction Explorer (v4.16)</h1>
      <p class="lead">
        Nested clinical evaluation (<code>Length_InRange_94_124AA</code> active in 7/10 primary and 10/14 relaxed-flank clinical junctions),
        Gherardi 2017 quantitative Western blots with exact 70-assignment permutation bounds, and searchable 246-deletion table with 5-seed structural details.
      </p>
    </section>

    <div data-subtabs>
      <div class="subtabs-list" focusgroup="tablist nomemory" role="tablist" aria-label="Deletion analysis sections">
        <button type="button" role="tab" id="tab-del-clin" data-panel="panel-del-clin" aria-selected="true" focusgroupstart>Investigation II: Clinical LOJO-CV</button>
        <button type="button" role="tab" id="tab-del-bio" data-panel="panel-del-bio" aria-selected="false">Investigation I: Gherardi Biopsies</button>
        <button type="button" role="tab" id="tab-del-table" data-panel="panel-del-table" aria-selected="false">All 246 Deletions &amp; 134 SR Table</button>
      </div>

      <div role="tabpanel" id="panel-del-clin" aria-labelledby="tab-del-clin" tabindex="0">
        <div class="tabpanel-inner">
          <div class="grid-2">
            <article class="card">
              <h2>Paired DeltaBrier Forest Plot (Model B vs Model C1)</h2>
              <p class="kpi-sub">Inner-LOJO C grid {0.05, 0.2, 1.0, 5.0}; 10,000 junction-cluster bootstrap draws (omitted at n &lt;= 6); separate exact sign-flip permutation p-values. Null model achieves lower Brier (0.28708 primary, 0.24062 relaxed-flank) than both B and C1.</p>
              <div class="chart-box">${forestSvg}</div>
            </article>
            <article class="card">
              <h2>60-Junction Descriptive Presence Check</h2>
              <p>Assesses whether any DMD/IMD phenotype was ever reported for a deletion pattern (31 DMD/IMD reported vs 29 BMD-only; unaffected by the coding fix; does not estimate individual-patient probability).</p>
              <div class="kv-grid">
                <div class="kv-item"><div class="kv-k">Primary QC (42/60)</div><div class="kv-v">AUC ${p60.primary_strict.roc_auc.toFixed(4)} (p=${p60.primary_strict.mwu_p_two_sided.toFixed(4)})</div></div>
                <div class="kv-item"><div class="kv-k">Primary Medians (DMD vs BMD)</div><div class="kv-v">+${p60.primary_strict.median_dsasa_dmd_imd} vs +${p60.primary_strict.median_dsasa_bmd_only} A^2</div></div>
                <div class="kv-item"><div class="kv-k">Relaxed-Flank (47/60)</div><div class="kv-v">AUC ${p60.sensitivityB_wt65.roc_auc.toFixed(4)} (p=${p60.sensitivityB_wt65.mwu_p_two_sided.toFixed(4)})</div></div>
                <div class="kv-item"><div class="kv-k">Relaxed Medians (DMD vs BMD)</div><div class="kv-v">+${p60.sensitivityB_wt65.median_dsasa_dmd_imd} vs +${p60.sensitivityB_wt65.median_dsasa_bmd_only} A^2</div></div>
              </div>
              <div class="callout callout-amber">
                <strong>Coverage Scope Note:</strong> Primary QC covers 33/96 classified clinical patients (10/16 DMD, 23/80 BMD); Relaxed-flank QC (frozen 25 min before unblinding) covers 59/96 patients (11/16 DMD, 48/80 BMD). Five unclear-phenotype patients are excluded from the binary endpoint.
              </div>
            </article>
          </div>

          <article class="card">
            <h2>Compact Nested Clinical Summary Table (Table 3)</h2>
            <div class="table-wrapper" tabindex="0" role="region" aria-labelledby="cap-inv2-sum">
              <table class="data-table" id="inv2SummaryTable">
                <caption id="cap-inv2-sum">All 11 nested clinical model evaluations (Model B = 16 features; Model C1 = 17 features; bootstrap CIs omitted for n &lt;= 6 clusters)</caption>
                <thead>
                  <tr>
                    <th scope="col">Analysis Regime</th>
                    <th scope="col" class="num">Junctions (InRange)</th>
                    <th scope="col" class="num">Patients (DMD)</th>
                    <th scope="col" class="num">Brier Null</th>
                    <th scope="col" class="num">Brier A</th>
                    <th scope="col" class="num">Brier B</th>
                    <th scope="col" class="num">Brier C1</th>
                    <th scope="col" class="num">DeltaBrier (B-C1)</th>
                    <th scope="col">95% CI</th>
                    <th scope="col" class="num">Perm p</th>
                  </tr>
                </thead>
                <tbody>
                  ${DATA.investigation2Summary
                    .map(
                      (r) => `<tr>
                        <th class="mono" style="font-size:0.78rem;">${escHtml(r.analysis)}</th>
                        <td class="num">${r.n_junctions} (${r.n_length_in_range_94_124aa})</td>
                        <td class="num">${r.n_patients} (${r.n_dmd})</td>
                        <td class="num">${r.Brier_Null.toFixed(5)}</td>
                        <td class="num">${r.Brier_A.toFixed(5)}</td>
                        <td class="num">${r.Brier_B.toFixed(5)}</td>
                        <td class="num">${r.Brier_C1_dSASA !== null ? r.Brier_C1_dSASA.toFixed(5) : 'NA'}</td>
                        <td class="num" style="font-weight:700;color:${r.DeltaBrier_B_minus_C1 !== null && r.DeltaBrier_B_minus_C1 > 0 ? 'var(--accent)' : 'var(--crimson)'};">${r.DeltaBrier_B_minus_C1 !== null ? (r.DeltaBrier_B_minus_C1 >= 0 ? '+' : '') + r.DeltaBrier_B_minus_C1.toFixed(5) : 'NA'}</td>
                        <td class="mono">${escHtml(r.n_junctions <= 6 ? 'Omitted (n<=6)' : (r.CI95_B_minus_C1 ?? 'NA'))}</td>
                        <td class="num">${r.p_perm_B_minus_C1 !== null ? r.p_perm_B_minus_C1.toFixed(4) : 'NA'}</td>
                      </tr>`
                    )
                    .join('')}
                </tbody>
              </table>
            </div>
          </article>
        </div>
      </div>

      <div role="tabpanel" id="panel-del-bio" aria-labelledby="tab-del-bio" hidden="until-found">
        <div class="tabpanel-inner">
          <div class="grid-2">
            <article class="card">
              <h2>Gherardi 2017 Muscle Dys2 WB (%) vs Local 3D DeltaSASA</h2>
              <p class="kpi-sub">Click any point to inspect its 5-seed structural metrics. Amber bar on the right shows Fiorillo et al. (2015) within-junction spread across 10 independent delEx45-47 biopsies (8% to 63%).</p>
              <div class="chart-box">${ghSvg}</div>
            </article>
            <article class="card">
              <h2>Exact Two-Sided Permutation Summary</h2>
              <div class="table-wrapper" tabindex="0" role="region" aria-label="Gherardi exact permutation summary">
                <table class="data-table" style="min-inline-size:480px">
                  <thead><tr><th>Regime</th><th class="num">n</th><th class="num">Spearman rho</th><th class="num">Exact p</th><th class="num">MAE Null / B / C (pp)</th></tr></thead>
                  <tbody>
                    ${[
                      ['Primary QC (WT>=70)', inv1.primary_strict_v3_2_3_n4],
                      ['Relaxed-Flank QC (WT>=65)', inv1.sensitivity_b_wt65_v3_2_4_n5],
                      ['Descriptive All 8 Raw', inv1.exploratory_all8_raw_5seed_mean_DIAGNOSTIC_ONLY],
                      ['Descriptive 7 (Excl. Pat. 5648)', inv1.exploratory_all7_raw_excl_pat5648_DIAGNOSTIC_ONLY],
                    ]
                      .map(
                        ([lbl, d]) => `<tr>
                          <th>${lbl}</th>
                          <td class="num">${d.n_junctions}</td>
                          <td class="num">${d.spearman_rho_dsasa_vs_wb.toFixed(4)}</td>
                          <td class="num"><strong>${d.spearman_p_exact_two_sided.toFixed(4)}</strong></td>
                          <td class="num mono">${d.lojo_mae_pct_points.Null_mean.toFixed(2)} / ${d.lojo_mae_pct_points.Model_B_plus_1D_kd.toFixed(2)} / ${d.lojo_mae_pct_points.Model_C_plus_3D_dSASA.toFixed(2)}</td>
                        </tr>`
                      )
                      .join('')}
                  </tbody>
                </table>
              </div>
              <div class="callout callout-amber">
                <strong>Dystrophin Distribution Across QC Status:</strong> Median Dys2 WB is <strong>${inv1.strict_qc_dystrophin_distribution_audit.median_wb_strict_included_n4_pct.toFixed(2)}%</strong> in the 4 strict-passing biopsies vs <strong>${inv1.strict_qc_dystrophin_distribution_audit.median_wb_strict_excluded_n4_pct.toFixed(2)}%</strong> in the 4 strict-excluded biopsies. Even a perfect rank order at n=4 yields exact two-sided p = 0.0833.
              </div>
            </article>
          </div>
        </div>
      </div>

      <div role="tabpanel" id="panel-del-table" aria-labelledby="tab-del-table" hidden="until-found">
        <div class="tabpanel-inner">
          <div class="toolbar">
            <div class="field" style="flex:1;min-inline-size:210px;">
              <label for="delSearchInput">Search Deletion / Exon / Fusion</label>
              <input id="delSearchInput" type="search" placeholder="e.g. delEx45-48, Ex44|Ex49, Hybrid..." value="${escHtml(delFilterSearch)}" />
            </div>
            <div class="field">
              <label for="delCohortSelect">Subset Filter</label>
              <select id="delCohortSelect">
                <option value="all" ${delFilterCohort === 'all' ? 'selected' : ''}>All 246 In-Frame Deletions</option>
                <option value="sr134" ${delFilterCohort === 'sr134' ? 'selected' : ''}>134 Canonical SR Junctions</option>
                <option value="clin20" ${delFilterCohort === 'clin20' ? 'selected' : ''}>Investigation II: 20 Clinical Junctions</option>
                <option value="gherardi8" ${delFilterCohort === 'gherardi8' ? 'selected' : ''}>Investigation I: 8 Gherardi Biopsies</option>
                <option value="strict_pass" ${delFilterCohort === 'strict_pass' ? 'selected' : ''}>Primary QC Pass (102)</option>
                <option value="sensb_pass" ${delFilterCohort === 'sensb_pass' ? 'selected' : ''}>Relaxed-Flank QC Pass (108)</option>
                <option value="inrange" ${delFilterCohort === 'inrange' ? 'selected' : ''}>Length_InRange_94_124AA (57)</option>
              </select>
            </div>
            <button type="button" id="exportDelCsvBtn" class="btn btn-secondary">Export Filtered CSV</button>
          </div>

          <div class="table-wrapper" tabindex="0" role="region" aria-labelledby="cap-del-main">
            <table class="data-table" id="deletionsTable">
              <caption id="cap-del-main">Showing <span id="delRowCount">0</span> of 246 DMD in-frame deletions (click a row button to open 5-seed details &amp; UCSC link)</caption>
              <thead>
                <tr>
                  <th scope="col" data-type="string"><button type="button" data-sort-btn commandfor="deletionsTable" command="--sort">Deletion <span class="sort-icon" aria-hidden="true"></span></button></th>
                  <th scope="col" data-type="string"><button type="button" data-sort-btn commandfor="deletionsTable" command="--sort">Fusion <span class="sort-icon" aria-hidden="true"></span></button></th>
                  <th scope="col" data-type="number" class="num"><button type="button" data-sort-btn commandfor="deletionsTable" command="--sort">Del AA <span class="sort-icon" aria-hidden="true"></span></button></th>
                  <th scope="col" data-type="string"><button type="button" data-sort-btn commandfor="deletionsTable" command="--sort">94-124 AA Class <span class="sort-icon" aria-hidden="true"></span></button></th>
                  <th scope="col" data-type="string"><button type="button" data-sort-btn commandfor="deletionsTable" command="--sort">Primary / Relaxed QC <span class="sort-icon" aria-hidden="true"></span></button></th>
                  <th scope="col" data-type="number" class="num"><button type="button" data-sort-btn commandfor="deletionsTable" command="--sort">DeltaSASA (A^2) <span class="sort-icon" aria-hidden="true"></span></button></th>
                  <th scope="col" data-type="number" class="num"><button type="button" data-sort-btn commandfor="deletionsTable" command="--sort">Clinical (DMD/n) <span class="sort-icon" aria-hidden="true"></span></button></th>
                  <th scope="col" data-type="number" class="num"><button type="button" data-sort-btn commandfor="deletionsTable" command="--sort">Gherardi WB <span class="sort-icon" aria-hidden="true"></span></button></th>
                  <th scope="col">Details</th>
                </tr>
              </thead>
              <tbody id="deletionsTbody"></tbody>
            </table>
          </div>
        </div>
      </div>
    </div>
  `;
}

function getFilteredDeletions(): DeletionRecord[] {
  const q = delFilterSearch.trim().toLowerCase();
  return DATA.deletions.filter((d) => {
    if (delFilterCohort === 'sr134' && !d.sr134) return false;
    if (delFilterCohort === 'clin20' && !d.inClinical20) return false;
    if (delFilterCohort === 'gherardi8' && !d.inGherardi8) return false;
    if (delFilterCohort === 'strict_pass' && !d.qcStrictV323) return false;
    if (delFilterCohort === 'sensb_pass' && !d.qcSensBV324) return false;
    if (delFilterCohort === 'inrange' && d.derivedLenClass !== 'Length_InRange_94_124AA') return false;
    if (!q) return true;
    return (
      d.id.toLowerCase().includes(q) ||
      d.fusion.toLowerCase().includes(q) ||
      d.eDystrophin.toLowerCase().includes(q) ||
      d.derivedLenClass.toLowerCase().includes(q)
    );
  });
}

function populateDeletionsTable(): void {
  const tbody = document.getElementById('deletionsTbody');
  const countEl = document.getElementById('delRowCount');
  if (!tbody) return;
  const rows = getFilteredDeletions();
  if (countEl) countEl.textContent = String(rows.length);
  tbody.innerHTML = rows
    .map((d) => {
      const ds = d.deltaSasaStrict ?? d.deltaSasaSensB;
      const qcBadge = d.qcStrictV323
        ? `<span class="badge badge-teal">Primary ${d.nTriplesStrict}/5</span>`
        : d.qcSensBV324
          ? `<span class="badge badge-indigo">Relaxed ${d.nTriplesSensB}/5</span>`
          : d.sr134
            ? `<span class="badge badge-slate">QC Fail</span>`
            : `<span class="badge badge-slate">Non-SR</span>`;
      return `<tr>
        <th class="mono" data-value="${escHtml(d.id)}">${escHtml(d.id)}</th>
        <td class="mono" data-value="${escHtml(d.fusion)}">${escHtml(d.fusion)}</td>
        <td class="num" data-value="${d.deletedAA}">${d.deletedAA}</td>
        <td data-value="${escHtml(d.derivedLenClass)}">${d.derivedLenClass === 'Length_InRange_94_124AA' ? '<span class="badge badge-teal">InRange 94-124</span>' : escHtml(d.derivedLenClass.replace('Length_', ''))}</td>
        <td data-value="${d.qcStrictV323 ? '1' : d.qcSensBV324 ? '2' : '3'}">${qcBadge}</td>
        <td class="num" data-value="${ds !== null ? ds : ''}">${ds !== null ? ds.toFixed(2) : 'NA'}</td>
        <td class="num" data-value="${d.dmdCount !== null ? d.dmdCount : -1}">${d.inClinical20 ? `${d.dmdCount}/${d.classifiedN}` : 'NA'}</td>
        <td class="num" data-value="${d.gherardiWB !== null ? d.gherardiWB : -1}">${d.gherardiWB !== null ? `${d.gherardiWB.toFixed(1)}%` : 'NA'}</td>
        <td><button type="button" class="btn btn-ghost btn-sm" data-open-del="${escHtml(d.id)}">Inspect</button></td>
      </tr>`;
    })
    .join('');
}

/* ==================== VIEW 3: MISSENSE & SPLICING ==================== */
let msXAxis: 'thermompnn' | 'alphamissense' = 'thermompnn';
let msFilterSearch = '';
let msFilterGroup = 'all';

function renderMissense(): string {
  const quadSvg = renderMissenseQuadrantSvg(DATA.missense, msXAxis);
  const keySubsets = ['Narrow_Protein_ExpPDB_Primary_49', 'Narrow_Protein_ExpPDB_Excl_c1310CG_48', 'M_ABD1_Narrow_ExpPDB_16', 'ZZ_Zn2_8YT8_Module_5'];
  const benchRows = DATA.missenseBenchmarks.filter((b) => keySubsets.includes(b.subset) && !b.method.toLowerCase().includes('revel'));
  const pairedRows = DATA.missensePairedAuc.filter((p) => !p.comparison.toLowerCase().includes('revel'));

  return `
    <section class="page-hero">
      <div class="hero-eyebrow">
        <span class="badge badge-magenta">5/5 OpenSpliceAI >= 0.50 are P/LP (0/64 B/LB)</span>
        <span class="badge badge-teal">49 Initial ExpPDB Alleles · REVEL-Free Portal</span>
        <span class="badge badge-amber">Categorical Zn2+ Flag (+1/501 Within-PDB)</span>
      </div>
      <h1>ClinVar Missense &amp; RNA Splicing Explorer (77 Initial Alleles; REVEL-Free)</h1>
      <p class="lead">
        Interactive explorer of the initial 77 ClinVar missense panel comparing Track 1 (experimental-PDB ThermoMPNN and 8YT8 Zn2+ coordination geometry)
        against Track 2 (OpenSpliceAI MANE 10kb and canonical ENST00000357033 AlphaMissense). Non-commercial REVEL reference scores are excluded from this public portal
        and isolated in academic Table S17 (reproducible via <code>fetch_revel_enst00000357033_v4_16.py</code>); see Table 1 for the expanded Strict-98 within-PDB benchmark.
      </p>
    </section>

    <section class="grid-2">
      <article class="card">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:0.6rem;flex-wrap:wrap;margin-block-end:0.5rem;">
          <h2 style="margin:0;">2D Mechanistic Quadrant (Click Any Variant)</h2>
          <div class="field" style="min-inline-size:185px;">
            <label for="msXAxisSelect">X-Axis Predictor</label>
            <select id="msXAxisSelect">
              <option value="thermompnn" ${msXAxis === 'thermompnn' ? 'selected' : ''}>Track 1: ThermoMPNN ddG (n=51)</option>
              <option value="alphamissense" ${msXAxis === 'alphamissense' ? 'selected' : ''}>Track 2: AlphaMissense (n=77)</option>
            </select>
          </div>
        </div>
        <div class="chart-box" id="msQuadBox">${quadSvg}</div>
        <div class="chart-legend">
          <span><span class="legend-swatch" style="background:var(--magenta)"></span>P/LP High OpenSpliceAI (&gt;= 0.50)</span>
          <span><span class="legend-swatch" style="background:var(--crimson)"></span>P/LP Protein/Structural</span>
          <span><span class="legend-swatch" style="background:var(--blue)"></span>B/LB Control</span>
          <span><span class="legend-swatch" style="border:2px solid var(--amber);background:transparent"></span>8YT8 Zn2+ Ligand Loss (p.Cys3313Phe)</span>
        </div>
      </article>

      <article class="card">
        <h2>Paired Method Comparisons &amp; Sensitivity to c.1310C&gt;G</h2>
        <div class="table-wrapper" tabindex="0" role="region" aria-label="Paired AUC differences">
          <table class="data-table" style="min-inline-size:480px">
            <thead><tr><th>Paired Comparison (10,000 Stratified Bootstraps)</th><th class="num">n</th><th class="num">DeltaAUC</th><th class="num">95% CI</th></tr></thead>
            <tbody>
              ${pairedRows
                .map(
                  (p) => `<tr>
                    <th class="mono" style="font-size:0.75rem;">${escHtml(p.comparison)}</th>
                    <td class="num">${p.n_eval}</td>
                    <td class="num" style="font-weight:700;">${p.delta_auc_m1_minus_m2 >= 0 ? '+' : ''}${p.delta_auc_m1_minus_m2.toFixed(4)}</td>
                    <td class="num mono">[${p.ci95_lo >= 0 ? '+' : ''}${p.ci95_lo.toFixed(4)}, ${p.ci95_hi >= 0 ? '+' : ''}${p.ci95_hi.toFixed(4)}]</td>
                  </tr>`
                )
                .join('')}
            </tbody>
          </table>
        </div>
        <div class="callout">
          <strong>Key Peer-Review Precision:</strong> In the initial 49-allele panel, all 37 additional concordant P/LP-B/LB pairs over apo ThermoMPNN alone come from <code>p.Cys3313Phe</code>; across expanded Strict-98, 101/102 pooled zinc-flag gains cross PDB templates (+1/501 within templates). In the 5-allele ZZ module, both the categorical zinc flag and AlphaMissense reach rank <code>AUC = 1.0000</code>, while AlphaMissense (0.943, 0.726) places both benign controls above standard clinical cutoffs (academic REVEL reference archived in Table S17). For <code>c.1310C&gt;G</code> (<code>p.Ala437Gly</code>), clinical occurrence and minigene donor shift were previously documented (Kumar et al. 2020; Davydenko et al. 2024 preprint), with patient muscle RNA not documented.
        </div>
      </article>
    </section>

    <section class="card" style="margin-block-end:1.25rem;">
      <h2>Benchmark Ranking Table (Frozen n=49, Excl. c.1310C&gt;G n=48, M_ABD1 n=16, ZZ n=5)</h2>
      <div class="table-wrapper" tabindex="0" role="region" aria-label="Missense benchmark rankings">
        <table class="data-table">
          <thead>
            <tr>
              <th>Subset</th>
              <th>Method</th>
              <th class="num">n (P/LP / B/LB)</th>
              <th class="num">ROC-AUC</th>
              <th class="num">95% CI</th>
              <th class="num">PR-AUC (AP)</th>
              <th class="num">MWU p (1-sided)</th>
            </tr>
          </thead>
          <tbody>
            ${benchRows
              .map(
                (b) => `<tr>
                  <th class="mono" style="font-size:0.76rem;">${escHtml(b.subset)}</th>
                  <td>${escHtml(b.method)}</td>
                  <td class="num">${b.n_eval} (${b.n_plp}/${b.n_blb})</td>
                  <td class="num"><strong>${b.roc_auc.toFixed(4)}</strong></td>
                  <td class="num mono">[${b.auc_ci95_lo.toFixed(4)}, ${b.auc_ci95_hi.toFixed(4)}]</td>
                  <td class="num">${b.pr_auc_ap.toFixed(4)}</td>
                  <td class="num mono">${b.mwu_p_one_sided < 1e-4 ? b.mwu_p_one_sided.toExponential(2) : b.mwu_p_one_sided.toFixed(4)}</td>
                </tr>`
              )
              .join('')}
          </tbody>
        </table>
      </div>
    </section>

    <section class="card">
      <h2>All 77 Unblinded ClinVar Missense Alleles</h2>
      <div class="toolbar">
        <div class="field" style="flex:1;min-inline-size:210px;">
          <label for="msSearchInput">Search Protein / cDNA / VCV / Module</label>
          <input id="msSearchInput" type="search" placeholder="e.g. Ala437Gly, Cys3313Phe, VCV000447251..." value="${escHtml(msFilterSearch)}" />
        </div>
        <div class="field">
          <label for="msGroupSelect">Filter Subset</label>
          <select id="msGroupSelect">
            <option value="all" ${msFilterGroup === 'all' ? 'selected' : ''}>All 77 Alleles</option>
            <option value="plp" ${msFilterGroup === 'plp' ? 'selected' : ''}>P/LP Only (13)</option>
            <option value="blb" ${msFilterGroup === 'blb' ? 'selected' : ''}>B/LB Controls (64)</option>
            <option value="splice" ${msFilterGroup === 'splice' ? 'selected' : ''}>OpenSpliceAI >= 0.50 (5)</option>
            <option value="zz" ${msFilterGroup === 'zz' ? 'selected' : ''}>8YT8 ZZ-Zn2+ Module (5)</option>
            <option value="abd1" ${msFilterGroup === 'abd1' ? 'selected' : ''}>M_ABD1 9D58 Module (16)</option>
            <option value="pdb" ${msFilterGroup === 'pdb' ? 'selected' : ''}>Experimental PDB Anchor (51)</option>
          </select>
        </div>
        <button type="button" id="exportMsCsvBtn" class="btn btn-secondary">Export Filtered CSV</button>
      </div>

      <div class="table-wrapper" tabindex="0" role="region" aria-labelledby="cap-ms-main">
        <table class="data-table" id="missenseTable">
          <caption id="cap-ms-main">Showing <span id="msRowCount">0</span> of 77 ClinVar missense benchmark alleles</caption>
          <thead>
            <tr>
              <th scope="col" data-type="string"><button type="button" data-sort-btn commandfor="missenseTable" command="--sort">Protein <span class="sort-icon" aria-hidden="true"></span></button></th>
              <th scope="col" data-type="string"><button type="button" data-sort-btn commandfor="missenseTable" command="--sort">Class <span class="sort-icon" aria-hidden="true"></span></button></th>
              <th scope="col" data-type="string"><button type="button" data-sort-btn commandfor="missenseTable" command="--sort">cDNA / VCV <span class="sort-icon" aria-hidden="true"></span></button></th>
              <th scope="col" data-type="number" class="num"><button type="button" data-sort-btn commandfor="missenseTable" command="--sort">Exon <span class="sort-icon" aria-hidden="true"></span></button></th>
              <th scope="col" data-type="number" class="num"><button type="button" data-sort-btn commandfor="missenseTable" command="--sort">OpenSpliceAI <span class="sort-icon" aria-hidden="true"></span></button></th>
              <th scope="col" data-type="number" class="num"><button type="button" data-sort-btn commandfor="missenseTable" command="--sort">ThermoMPNN <span class="sort-icon" aria-hidden="true"></span></button></th>
              <th scope="col" data-type="number" class="num"><button type="button" data-sort-btn commandfor="missenseTable" command="--sort">AlphaMissense <span class="sort-icon" aria-hidden="true"></span></button></th>
              <th scope="col">Details</th>
            </tr>
          </thead>
          <tbody id="missenseTbody"></tbody>
        </table>
      </div>
    </section>
  `;
}

function getFilteredMissense(): MissenseRecord[] {
  const q = msFilterSearch.trim().toLowerCase();
  return DATA.missense.filter((m) => {
    if (msFilterGroup === 'plp' && m.group !== 'P/LP') return false;
    if (msFilterGroup === 'blb' && m.group !== 'B/LB') return false;
    if (msFilterGroup === 'splice' && m.openSpliceAI < 0.5) return false;
    if (msFilterGroup === 'zz' && !m.zzZnEvaluable) return false;
    if (msFilterGroup === 'abd1' && !m.module.startsWith('M_ABD1')) return false;
    if (msFilterGroup === 'pdb' && !m.expPdbEvaluable) return false;
    if (!q) return true;
    return (
      m.protein.toLowerCase().includes(q) ||
      m.cdna.toLowerCase().includes(q) ||
      m.vcv.toLowerCase().includes(q) ||
      m.blindedId.toLowerCase().includes(q) ||
      m.module.toLowerCase().includes(q)
    );
  });
}

function populateMissenseTable(): void {
  const tbody = document.getElementById('missenseTbody');
  const countEl = document.getElementById('msRowCount');
  if (!tbody) return;
  const rows = getFilteredMissense();
  if (countEl) countEl.textContent = String(rows.length);
  tbody.innerHTML = rows
    .map((m) => {
      const clsBadge =
        m.mechTag === 'PLP_HighSplice'
          ? '<span class="badge badge-magenta">P/LP · Splice</span>'
          : m.group === 'P/LP'
            ? '<span class="badge badge-crimson">P/LP · Protein</span>'
            : '<span class="badge badge-blue">B/LB</span>';
      return `<tr>
        <th class="mono" data-value="${escHtml(m.protein)}">${escHtml(m.protein)}${m.znLigandsPresent !== null && m.znLigandsPresent < 4 ? ' <span class="badge badge-amber">Zn2+</span>' : ''}</th>
        <td data-value="${escHtml(m.mechTag)}">${clsBadge}</td>
        <td class="mono" data-value="${escHtml(m.cdna)}">${escHtml(m.cdna)}<br><span style="color:var(--ink-muted);font-size:0.74rem;">${escHtml(m.vcv)}</span></td>
        <td class="num" data-value="${m.exon}">${m.exon}</td>
        <td class="num" data-value="${m.openSpliceAI}" style="${m.openSpliceAI >= 0.5 ? 'font-weight:700;color:var(--magenta);' : ''}">${m.openSpliceAI.toFixed(4)}</td>
        <td class="num" data-value="${m.thermoMPNN !== null ? m.thermoMPNN : ''}">${m.thermoMPNN !== null ? m.thermoMPNN.toFixed(4) : 'NA'}</td>
        <td class="num" data-value="${m.alphaMissense !== null ? m.alphaMissense : ''}">${m.alphaMissense !== null ? m.alphaMissense.toFixed(4) : 'NA'}</td>
        <td><button type="button" class="btn btn-ghost btn-sm" data-open-ms="${escHtml(m.blindedId)}">Inspect</button></td>
      </tr>`;
    })
    .join('');
}

/* ==================== VIEW 4: 3D PDB VIEWER ==================== */
let selectedPresetId = STRUCTURE_PRESETS[0].id;

function renderStructures(): string {
  const active = STRUCTURE_PRESETS.find((p) => p.id === selectedPresetId) ?? STRUCTURE_PRESETS[0];
  return `
    <section class="page-hero">
      <div class="hero-eyebrow">
        <span class="badge badge-teal">5 Experimental RCSB PDB Anchors</span>
        <span class="badge badge-indigo">9D58 · 3UUN · 9EC1 · 1EG4 · 8YT8</span>
        <span class="badge badge-slate">mmCIF-Verified Residue Offsets</span>
      </div>
      <h1>Interactive 3D Structural Module Viewer (Mol*)</h1>
      <p class="lead">
        Explore all five experimental <em>DMD</em> crystal and cryo-EM anchor structures evaluated in <code>v4.16</code>
        (<code>9D58</code> ABD1 [+2 offset], <code>3UUN</code> SR1, <code>9EC1</code> SR24, <code>1EG4</code> WW-EF interface, and
        <code>8YT8</code> ZZ-Zn<sup>2+</sup> [-7 offset]). Every preset maps human <code>NP_003997.2</code> positions onto verified
        RCSB mmCIF <code>auth_residue_number</code> coordinates.
      </p>
    </section>

    <div class="viewer-layout">
      <aside class="card">
        <h2>Structural Presets</h2>
        <div class="preset-list">
          ${STRUCTURE_PRESETS.map(
            (p) => `
            <button type="button" class="preset-btn" data-preset-id="${p.id}" aria-pressed="${p.id === active.id ? 'true' : 'false'}">
              <strong style="font-size:0.86rem;">${escHtml(p.title)}</strong>
              <span style="font-size:0.76rem;color:var(--ink-muted);">${escHtml(p.subtitle)}</span>
            </button>`
          ).join('')}
        </div>
        <div class="callout" style="margin-block-start:1rem;">
          <strong>Active Focus (${active.pdbId.toUpperCase()} chain ${active.chainId}):</strong><br/>
          ${escHtml(active.summary)}
        </div>
      </aside>

      <section class="card" style="padding:0.75rem;">
        <div id="molstarStage" class="molstar-stage" aria-label="Interactive 3D protein structure viewer"></div>
      </section>
    </div>
  `;
}

/* ==================== VIEW 1B: FULL-LOCUS 6.73M SATURATION ATLAS (v4.16) ==================== */
let v4ManifestState: V4Manifest | null = null;

function renderV4LookupResultHtml(res: V4BaseLookup, highlightAlt?: string): string {
  const tags: string[] = [];
  if (res.isCds) tags.push('<span class="badge badge-teal">CDS Exon</span>');
  else if (res.isExon) tags.push('<span class="badge badge-indigo">UTR Exon</span>');
  else if (res.isOutsideMane) tags.push('<span class="badge badge-slate">Outside MANE (gene span)</span>');
  else if (res.isCanonicalSplice) tags.push('<span class="badge badge-crimson">Canonical Splice Site ±1/2</span>');
  else if (res.isFlank50) tags.push('<span class="badge badge-amber">Splice Flank ±50 bp</span>');
  else tags.push('<span class="badge badge-slate">Intronic (&gt;50 bp)</span>');
  if (res.hasPdb) tags.push('<span class="badge badge-teal">Experimental PDB</span>');
  if (res.hasClinvar) tags.push('<span class="badge badge-magenta">ClinVar Present</span>');
  if (res.hasGnomad) tags.push('<span class="badge badge-slate">gnomAD v4.1 Present</span>');

  const rowsHtml = res.alts
    .map((a) => {
      const c = a.coding;
      const cur = a.curated;
      const isHi = highlightAlt && highlightAlt === a.alt;
      const spCol = a.max_delta >= 0.5 ? 'badge-crimson' : a.max_delta >= 0.2 ? 'badge-amber' : 'badge-slate';
      const cln = formatClinVarAlleleV4(a, res.hasClinvar);
      const gn = formatGnomadAlleleV4(a, res.isCds, res.hasGnomad);
      const hgvsLabel = c
        ? `${escHtml(c.cdna)} · ${escHtml(c.prot)}`
        : a.highSplice?.cdna
        ? `${escHtml(a.highSplice.cdna)} (non-coding)`
        : cur?.cdna
        ? `${escHtml(cur.cdna)} (${escHtml(cur.region || 'intronic')})`
        : 'Non-coding / Intronic';
      return `<tr ${isHi ? 'style="background:color-mix(in srgb,var(--accent-teal) 12%,transparent)"' : ''}>
        <th class="mono"><strong>${res.ref} → ${a.alt}</strong></th>
        <td class="mono">${hgvsLabel}</td>
        <td>${c ? escHtml(c.csq) : 'intronic'}</td>
        <td class="num"><span class="badge ${spCol}">${a.max_delta.toFixed(4)}</span></td>
        <td class="mono" style="font-size:0.76rem;">AG ${a.ds_ag.toFixed(3)} (${fmtOffsetV4(a.dp_ag, Boolean(a.highSplice))}) · AL ${a.ds_al.toFixed(3)} (${fmtOffsetV4(a.dp_al, Boolean(a.highSplice))})<br>DG ${a.ds_dg.toFixed(3)} (${fmtOffsetV4(a.dp_dg, Boolean(a.highSplice))}) · DL ${a.ds_dl.toFixed(3)} (${fmtOffsetV4(a.dp_dl, Boolean(a.highSplice))})</td>
        <td class="num">${c?.am !== null && c?.am !== undefined ? c.am.toFixed(4) : 'NA'}</td>
        <td class="num">${c?.esm1b_llr !== null && c?.esm1b_llr !== undefined ? c.esm1b_llr.toFixed(2) : 'NA'}</td>
        <td class="num">${c?.ddg !== null && c?.ddg !== undefined ? `${c.ddg > 0 ? '+' : ''}${c.ddg.toFixed(2)}${c.zn_lig ? ' (Zn²⁺!)' : ''}` : 'NA'}</td>
        <td class="mono" style="font-size:0.75rem;">${cln.matched ? escHtml(cln.text) : '<span title="' + escHtml(cln.text) + '">—</span>'}</td>
        <td class="mono" style="font-size:0.75rem;" title="${escHtml(gn.detailText)}">${escHtml(gn.shortText)}</td>
      </tr>`;
    })
    .join('');

  return `
    <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:0.6rem;margin-block-end:0.75rem;">
      <div>
        <h3 class="mono" style="margin:0;">GRCh38 chrX:${res.pos.toLocaleString()} (Ref: ${res.ref}, phyloP100way: ${res.phylop !== null ? res.phylop.toFixed(2) : 'NA'})</h3>
        <div style="display:flex;gap:0.4rem;flex-wrap:wrap;margin-block-start:0.35rem;">${tags.join('')}</div>
      </div>
      <div style="display:flex;gap:0.45rem;flex-wrap:wrap;">
        <a class="btn btn-secondary btn-sm" href="${ucscRegionUrl(res.pos, res.pos, 150)}" target="_blank" rel="noopener noreferrer">Open Base in UCSC (hg38)</a>
        <button type="button" class="btn btn-ghost btn-sm" data-submit-variant="${highlightAlt ? `chrX:${res.pos}:${res.ref}:${highlightAlt}` : `chrX:${res.pos}`}">Submit Evidence for ${highlightAlt ? `${res.ref}&gt;${highlightAlt}` : 'Base'}</button>
      </div>
    </div>
    <div class="table-wrapper" tabindex="0" role="region" aria-label="All 3 alternative base mutations">
      <table class="data-table">
        <thead>
          <tr>
            <th>Mutation</th><th>MANE Select HGVS</th><th>Consequence</th>
            <th class="num">OpenSpliceAI maxΔ</th><th>4-Channel Deltas &amp; Offsets (bp)</th>
            <th class="num">AlphaMissense</th><th class="num">ESM1b LLR</th>
            <th class="num">ThermoMPNN ΔΔG</th><th>ClinVar (Allele)</th><th>gnomAD v4.1 AF · XY</th>
          </tr>
        </thead>
        <tbody>${rowsHtml}</tbody>
      </table>
    </div>
    <p class="kpi-sub" style="margin-block-start:0.45rem;">*<strong>Not in overlay / No allele dataset:</strong> Not observed in the bundled coding or high-splice gnomAD v4.1 overlay, or outside bundled allele-level non-coding coverage. Local site read depth is not verified; do not interpret as a measured zero.</p>
  `;
}

function renderSaturationAtlas(manifest: V4Manifest | null): string {
  const isLive = manifest !== null && manifest.counts !== undefined && Array.isArray(manifest.bins);
  const atlasVer = manifest?.version || 'v4.16';
  const thermoSnvs = manifest?.counts?.thermompnn_clean_human_wt_missense_snvs ?? manifest?.counts?.thermompnn_pdb_subs ?? 0;
  const thermoRes = manifest?.counts?.thermompnn_clean_human_wt_residues;
  const thermoTheoretical = manifest?.counts?.thermompnn_clean_human_wt_theoretical_subs;
  const esm1bCount = manifest?.counts?.esm1b_p11532 ?? 24451;
  const thermoSummary = thermoRes && thermoTheoretical
    ? `<strong>${thermoSnvs.toLocaleString()}</strong> construct-masked experimental-PDB ThermoMPNN missense SNVs across <strong>${thermoRes.toLocaleString()}</strong> human residues (<strong>${thermoTheoretical.toLocaleString()}</strong> theoretical substitutions)`
    : `<strong>${thermoSnvs.toLocaleString()}</strong> experimental-PDB ThermoMPNN substitutions`;
  const statusBanner = isLive
    ? `<div class="callout callout-teal">
         <strong>Full-Locus Atlas (${atlasVer}, REVEL-free) loaded:</strong> All <strong>${manifest.counts.total_snvs.toLocaleString()}</strong> SNVs across
         <code>chrX:${DMD_LOCUS_START.toLocaleString()}-${DMD_LOCUS_END.toLocaleString()}</code> (<code>${manifest.n_bins}</code> binary shards),
         <strong>${manifest.counts.coding_snvs.toLocaleString()}</strong> coding SNVs (<strong>${esm1bCount.toLocaleString()}</strong> ESM1b LLR, <strong>0</strong> bundled REVEL),
         <strong>${manifest.counts.high_splice_ge_0p20.toLocaleString()}</strong> SNVs with OpenSpliceAI maxΔ ≥ 0.20 at ±500 bp,
         and ${thermoSummary}, served as static files.
         Locus-wide screen at ±50 bp; exonic, ±50 bp flank, all screen values ≥ 0.20 and non-coding screen values 0.05-0.20 (78,530 distinct SNVs) rescored at ±500 bp.
         Note: This browser atlas serves <code>OpenSpliceAI MANE-10kb</code> locus-wide; for uncached alleles outside the 236-variant CLI cache, query <code>Illumina SpliceAI</code> and <code>Pangolin</code> externally (unmasked <code>m0</code>, <code>±500 bp</code>, <code>NM_004006.3</code> / <code>ENST00000357033.9</code>).
       </div>`
    : `<div class="callout callout-amber">
         <strong>Atlas Manifest Loading Fallback:</strong> Binary shards for <code>v4.16</code> could not be loaded from
         <code>./web_v4_atlas/manifest_v4_16.json</code>. Quick-lookup queries below resolve the bundled benchmark alleles.
       </div>`;

  return `
    <section class="page-hero">
      <div class="hero-eyebrow">
        <span class="badge ${isLive ? 'badge-teal' : 'badge-amber'}">${isLive ? `${atlasVer} (6,725,799 SNVs · REVEL-Free)` : 'Fallback mode'}</span>
        <span class="badge badge-indigo">2,241,933 bp × 3 Alt Bases</span>
        <span class="badge badge-magenta">Static O(1) Binary Shards + UCSC bigWig/bigBed</span>
      </div>
      <h1>Full-Locus <em>DMD</em> Saturation Mutagenesis Atlas (Every Base &times; 3)</h1>
      <p class="lead">
        Query <strong>any single nucleotide</strong> across all 79 exons and 78 introns of <em>DMD</em>
        (<code>GRCh38 chrX:31,097,677-33,339,609</code>, minus strand, <code>NM_004006.3</code>) to inspect all 3 alternative
        base substitutions with SHA-256-verified <code>OpenSpliceAI MANE 10kb</code>, canonical <code>ENST00000357033</code>
        <code>AlphaMissense</code>, <code>ESM1b LLR</code>, construct-masked experimental-PDB <code>ThermoMPNN ΔΔG</code>,
        <code>Zn²⁺</code> ligand geometry, <code>gnomAD v4.1</code> (CC0 1.0), <code>ClinVar</code>, and <code>phyloP100way</code>.
      </p>
      ${statusBanner}
    </section>

    <section class="card">
      <h2>Instant Any-Base Variant Lookup (GRCh38, cDNA c., or Protein p.)</h2>
      <form id="v4LookupForm" class="toolbar" style="margin-block-end:0.6rem;">
        <div class="field" style="flex:1;min-inline-size:260px;">
          <label for="v4QueryInput">Enter Coordinate or HGVS Variant</label>
          <input id="v4QueryInput" type="search" placeholder="e.g. chrX:32644153 G>C, c.1310C>G, p.Cys3313Phe, or chrX:31182786 T>C..." value="chrX:32644153 G>C" />
        </div>
        <button type="submit" class="btn btn-primary">Predict All 3 Alt Bases</button>
        <a class="btn btn-secondary" href="${COLAB_V4_URL}" target="_blank" rel="noopener noreferrer">Open Colab GPU Notebook</a>
      </form>
      <div style="display:flex;gap:0.45rem;flex-wrap:wrap;margin-block-end:0.9rem;">
        <button type="button" class="btn btn-ghost btn-sm" data-v4-preset="chrX:32644153 G>C">Exon 11 c.1310C&gt;G (26 nt shift)</button>
        <button type="button" class="btn btn-ghost btn-sm" data-v4-preset="chrX:32614434 C>A">Exon 12 c.1351G&gt;T (28 nt shift)</button>
        <button type="button" class="btn btn-ghost btn-sm" data-v4-preset="chrX:31182786 T>C">Exon 68 VAL_01 p.His3309Arg (ZZ)</button>
        <button type="button" class="btn btn-ghost btn-sm" data-v4-preset="chrX:31182774 C>A">Exon 68 p.Cys3313Phe (Zn²⁺ loss)</button>
        <button type="button" class="btn btn-ghost btn-sm" data-v4-preset="chrX:32100000">Deep Intron 44 (chrX:32,100,000)</button>
      </div>
      <div id="v4LookupOutput">
        <p class="kpi-sub">Click <strong>Predict All 3 Alt Bases</strong> or select a preset above.</p>
      </div>
    </section>

    <section class="grid-2">
      <article class="card">
        <h2>Locus-Wide Splice-Altering SNVs (maxΔ ≥ 0.20 at ±500 bp)</h2>
        <p class="kpi-sub">Strongest exonic, splice-site, intronic and outside-MANE splice predictions across all 6,725,799 substitutions.</p>
        <div id="v4HighSpliceContainer">
          ${isLive ? '<p class="kpi-sub">Loading locus-wide high-splice table...</p>' : '<p class="kpi-sub">Atlas manifest unavailable in fallback mode.</p>'}
        </div>
      </article>
      <article class="card">
        <h2>All 33,174 Coding Saturation SNVs (79 Exons · REVEL-Free)</h2>
        <p class="kpi-sub">Every coding base × 3 with OpenSpliceAI, canonical AlphaMissense, ESM1b LLR, construct-masked PDB ThermoMPNN, and Zn²⁺ ligand status.</p>
        <div id="v4CodingContainer">
          ${isLive ? '<p class="kpi-sub">Loading 33,174 coding saturation rows...</p>' : '<p class="kpi-sub">Atlas manifest unavailable in fallback mode.</p>'}
        </div>
      </article>
    </section>
  `;
}

/* ==================== VIEW 5: UCSC TRACK HUB ==================== */
function renderUcscHub(): string {
  const isHttps = window.location.protocol === 'https:';
  const defaultHubUrl = isHttps
    ? new URL('./ucsc_v4_16/hub.txt', window.location.href).href
    : 'https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/ucsc_v4_16/hub.txt';
  const ucscLaunchUrl = `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chrX:31097677-33339609&hubUrl=${encodeURIComponent(defaultHubUrl)}`;

  return `
    <section class="page-hero">
      <div class="hero-eyebrow">
        <span class="badge badge-teal">GRCh38 / hg38 · ucsc_v4_16</span>
        <span class="badge badge-indigo">9 Indexed bigBed &amp; bigWig Binaries</span>
        <span class="badge badge-magenta">REVEL-Free &amp; Construct-Masked</span>
      </div>
      <h1>UCSC Genome Browser Track Hub (<code>ucsc_v4_16</code>, hg38)</h1>
      <p class="lead">
        Complete GRCh38 / hg38 UCSC Track Hub (<code>ucsc_v4_16/hub.txt</code>, <code>genomes.txt</code>,
        <code>hg38/trackDb.txt</code>, embedded <code>autoSql</code> schemas, 7 continuous <code>bigWig</code> tracks,
        and 2 indexed <code>bigBed 9+12</code> tracks) covering all 6,725,799 SNVs across 2.24 Mb with zero bundled REVEL
        and full masking of construct-mutant codons <code>Cys10</code> (1DXX), <code>Cys188</code> (1DXX/9D58), and <code>Arg2937</code> (9EC1).
      </p>
    </section>

    <section class="grid-2">
      <article class="card">
        <h2>Option 1: Live HTTPS UCSC Track Hub Launcher</h2>
        <p>
          Load the <code>v4.16</code> Track Hub directly in the UCSC Genome Browser (pre-configured for GitHub Pages HTTPS
          hosting with HTTP byte-range support; native macOS arm64 <code>hubCheck ucsc_v4_16/hub.txt</code> exits
          <code>0</code> with zero stderr, and <code>17/17</code> <code>trackDb.txt</code> setting keys were audited against
          live UCSC <code>trackDbHub.html</code>).
        </p>
        <div class="field" style="margin-block:0.65rem;">
          <label for="hubUrlInput">Public HTTPS hub.txt URL</label>
          <input id="hubUrlInput" type="url" placeholder="https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/ucsc_v4_16/hub.txt" value="${escHtml(defaultHubUrl)}" />
        </div>
        <div style="display:flex;gap:0.6rem;flex-wrap:wrap;">
          <a id="launchUcscHubBtn" class="btn btn-primary" href="${ucscLaunchUrl}" target="_blank" rel="noopener noreferrer">
            Open Live Track Hub in UCSC Genome Browser
          </a>
          <a class="btn btn-ghost" href="./ucsc_v4_16/hub.txt" download>ucsc_v4_16/hub.txt</a>
          <a class="btn btn-ghost" href="./ucsc_v4_16/hg38/trackDb.txt" download>ucsc_v4_16/hg38/trackDb.txt</a>
          <a class="btn btn-ghost" href="./ucsc_v4_16/hg38/dmd_v4_16_hub.html" target="_blank" rel="noopener noreferrer">Track Hub Docs (.html)</a>
          <a class="btn btn-ghost" href="./ucsc_v4_16/hubCheck_v4_16.log" download>hubCheck_v4_16.log</a>
        </div>
      </article>

      <article class="card">
        <h2>Option 2: Offline Single-Variant Triage CLI</h2>
        <p>
          Download and extract the standalone package, then run either command from the extracted folder with Python 3.9 or later.
          Single-variant triage requires no network connection or third-party packages; the separate academic reviewer archive contains full statistical verification scripts and dependencies.
        </p>
        <pre class="code-block">python3 code_reproducibility/triage_dmd_variant.py --demo --table
python3 code_reproducibility/triage_dmd_variant.py chrX:31182786:T:C</pre>
        <div style="display:flex;gap:0.6rem;flex-wrap:wrap;margin-block-start:0.65rem;">
          <a class="btn btn-secondary btn-sm" href="./downloads/DMD_v4_16_Offline_CLI_NC.zip" download>Download offline CLI with data (ZIP, academic use only)</a>
          <a class="btn btn-ghost btn-sm" href="#methods">Open Full Download Center</a>
        </div>
      </article>
    </section>

    <section class="card">
      <h2>Full-Locus UCSC Track Hub (v4.16 Construct-Masked &amp; REVEL-Free: All 6,725,799 SNVs across 2.24 Mb)</h2>
      <p class="kpi-sub">
        Integrated <code>ucsc_v4_16/hub.txt</code> (native <code>hubCheck</code> exit code <code>0</code> + <code>17/17</code>
        <code>trackDbHub.html</code> spec keys verified; 7 continuous <code>bigWig</code> tracks over all 2,241,933 bp +
        2 indexed <code>bigBed 9+12</code> tracks; zero bundled REVEL; 24,451 ESM1b LLR scores [24,442 missense + 9 start-loss; academic non-commercial use];
        construct-mutant codons <code>Cys10</code> [1DXX], <code>Cys188</code> [1DXX/9D58], and <code>Arg2937</code> [9EC1] masked across all tracks).
      </p>
      <div class="table-wrapper" tabindex="0" role="region" aria-label="v4.16 UCSC Track Hub files">
        <table class="data-table">
          <thead><tr><th>v4.16 Track File</th><th>UCSC Type</th><th>Coverage Across GRCh38 chrX:31.10-33.34 Mb</th><th>Download</th></tr></thead>
          <tbody>
            <tr><th class="mono">dmd_v4_openspliceai_maxdelta_2p24mb.bw</th><td class="mono">bigWig (0..1)</td><td>Max OpenSpliceAI MANE 10kb delta across all 3 alt bases at every base of DMD (6,725,799 SNVs)</td><td><a href="./ucsc_v4_16/hg38/dmd_v4_openspliceai_maxdelta_2p24mb.bw" download>BW</a></td></tr>
            <tr><th class="mono">dmd_v4_openspliceai_alt{A,C,G,T}.bw</th><td class="mono">4 × bigWig</td><td>Allele-specific OpenSpliceAI delta signal for mutating any base to A, C, G, or T across 2.24 Mb</td><td><a href="./ucsc_v4_16/hg38/dmd_v4_openspliceai_altA.bw" download>A</a> · <a href="./ucsc_v4_16/hg38/dmd_v4_openspliceai_altC.bw" download>C</a> · <a href="./ucsc_v4_16/hg38/dmd_v4_openspliceai_altG.bw" download>G</a> · <a href="./ucsc_v4_16/hg38/dmd_v4_openspliceai_altT.bw" download>T</a></td></tr>
            <tr><th class="mono">dmd_v4_high_splice_all_locus.bb</th><td class="mono">bigBed 9 + 12</td><td>All 6,228 locus-wide SNVs with maxDelta ≥ 0.20 (6.73M screened +/-50 bp; 78,530 rescored +/-500 bp; 2,484 ≥ 0.50)</td><td><a href="./ucsc_v4_16/hg38/dmd_v4_high_splice_all_locus.bb" download>BB</a></td></tr>
            <tr><th class="mono">dmd_v4_16_coding_33174_saturation.bb</th><td class="mono">bigBed 9 + 12</td><td>All 33,174 coding SNVs across 79 exons (v4.16 REVEL-free, construct-masked: 5,192 valid missense ΔΔG across 782 human residues, 24,451 ESM1b LLR, 0 REVEL)</td><td><a href="./ucsc_v4_16/hg38/dmd_v4_16_coding_33174_saturation.bb" download>BB</a></td></tr>
            <tr><th class="mono">dmd_v4_16_thermompnn_pdb_maxddg.bw</th><td class="mono">bigWig (0..5)</td><td>Experimental-PDB ThermoMPNN max ΔΔG across 782 human residues (2,346 bases; Cys10/Cys188/Arg2937 masked)</td><td><a href="./ucsc_v4_16/hg38/dmd_v4_16_thermompnn_pdb_maxddg.bw" download>BW</a></td></tr>
            <tr><th class="mono">dmd_v4_phylop100way.bw</th><td class="mono">bigWig (-8..10.1)</td><td>Vertebrate phyloP100way evolutionary conservation across 2,229,718 bases</td><td><a href="./ucsc_v4_16/hg38/dmd_v4_phylop100way.bw" download>BW</a></td></tr>
          </tbody>
        </table>
      </div>
    </section>
  `;
}

/* ==================== VIEW 6: METHODS & DOWNLOADS ==================== */
function renderMethods(): string {
  const v325Hashes = DATA.metadata.v325OutputSha256;
  const inHashes = DATA.metadata.verifiedInputSha256;

  return `
    <section class="page-hero">
      <div class="hero-eyebrow">
        <span class="badge badge-teal">v4.16 Reproducibility Registry</span>
        <span class="badge badge-indigo">19 Open Tables (Tables 1-3, S1-S16) · 0 REVEL</span>
        <span class="badge badge-slate">All Frozen Inputs SHA-256 Verified</span>
      </div>
      <h1>Methods, Provenance &amp; Download Center (v4.16)</h1>
      <p class="lead">
        Complete open download package for the <code>v4.16</code> <em>Briefings in Bioinformatics</em> Problem Solving Protocol:
        manuscript and supplementary notes, 600-DPI editable figures, 19 REVEL-free open tables (CSV + 19-sheet Open Excel),
        offline triage CLI, MIT on-demand LOVD and REVEL fetchers, and component-licensed data bundles.
        Consolidated academic non-commercial REVEL references (<code>Table S17</code>, 191 alleles) are archived in the Zenodo/peer-review bundle and reproducible live via <code>fetch_revel_enst00000357033_v4_16.py</code>.
      </p>
    </section>

    <section class="grid-2">
      <article class="card">
        <h2>Direct Downloads (v4.16 Manuscript, CLI, Figures, Open Tables &amp; Component-Licensed Data)</h2>
        <div style="display:flex;flex-direction:column;gap:0.5rem;">
          <a class="btn btn-primary" href="./downloads/DMD_DualTrack_v4_16_Manuscript_BriefingsInBioinformatics.docx" download>Manuscript v4.16 - Briefings in Bioinformatics (Word .docx)</a>
          <a class="btn btn-primary" href="./downloads/DMD_DualTrack_v4_16_All_Figures_600DPI.pptx" download>All 8 Publication Figures v4.16 (Editable 600-DPI PowerPoint .pptx)</a>
          <a class="btn btn-secondary" href="./downloads/DMD_DualTrack_v4_16_Supplementary_Notes.docx" download>Supplementary Notes 1-6 &amp; Legends v4.16 (Word .docx)</a>
          <a class="btn btn-secondary" href="./downloads/DMD_DualTrack_v4_16_Main_and_Supplementary_Tables_Open.xlsx" download>All 19 Open Main &amp; Supplementary Tables v4.16 (REVEL-Free Excel .xlsx)</a>
          <a class="btn btn-secondary" href="./downloads/DMD_v4_16_Offline_CLI_NC.zip" download>Offline Triage CLI with Bundled Data (ZIP, academic use only)</a>
          <a class="btn btn-ghost" href="./downloads/Table1_Missense_Benchmark_Summary_v4_16.csv" download>Table 1: Strict-98 Within-PDB (95% CI, 3-Globular &amp; 4-PDB Macro) vs Pooled (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/Table2_CrossModel_Splicing_Threshold_Performance_v4_16.csv" download>Table 2: Cross-Model Splicing Threshold Performance, Waldrop Subsets &amp; CIs (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/Table3_Deletion_Methodological_Evaluation_v4_16.csv" download>Table 3: Compact In-Frame Deletion Methodological Evaluation (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS1_Original_77_ClinVar_Missense_v4_16.csv" download>Table S1: Original 77 ClinVar Missense Alleles &amp; External RNA Audit (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv" download>Table S2: Expanded 5-PDB Missense Set (LOVD_DBID Pointers &amp; Cohort Flags .csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS3_Missense_Paired_Comparisons_and_PerPDB_v4_16.csv" download>Table S3: Paired Concordance, Exact-Same-90 Shift, Same-Provenance &amp; Per-PDB (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS4_Missense_Sensitivity_Cohorts_v4_16.csv" download>Table S4: Sensitivity Cohorts &amp; Same-Provenance Controls (Strict-52/62/71/97, Narrow-47 .csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS5_Strict62_11Control_LOO_Diagnostic_v4_16.csv" download>Table S5: Full 11-Control Leave-One-Out Diagnostic on Strict-62 (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS6_External_Experimental_RNA_CrossModel_v4_16.csv" download>Table S6: External RNA Cross-Model Audit with Per-Row Search Radii (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS7_FullLocus_Saturation_Summary_and_ClinVar_v4_16.csv" download>Table S7: Full-Locus Minus-Strand Summary &amp; ClinVar Concordance (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS8_AlphaMissense_Isoform_Anchoring_76Alleles_v4_16.csv" download>Table S8: AlphaMissense 76-Allele Isoform-Anchoring Audit &amp; 3 Score-Tier Shifts (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS9_DeepIntronic_ClinVar_and_Candidates_v4_16.csv" download>Table S9: Deep-Intronic ClinVar &amp; Candidate Saturation Signals (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS10_Henderson2010_ABD1_9D58_Validation_v4_16.csv" download>Table S10: Direct External ABD1 Biophysics Validation (Henderson 2010 .csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS11_Protocol_Deviations_and_Timestamps_v4_16.csv" download>Table S11: Protocol Deviations &amp; Verified UTC Timestamps (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS12_Clinical_20Junctions_v4_16.csv" download>Table S12: 20 Clinical Deletion Junctions &amp; Full-Precision LOJO Predictions (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS13_Literature_60Junctions_Presence_v4_16.csv" download>Table S13: 60 Literature Deletion Junctions Presence Audit (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS14_Biopsy_WesternBlot_Evaluation_v4_16.csv" download>Table S14: Gherardi 2017 Muscle Biopsy Western-Blot Evaluation (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS15_Cologne_WES_WGS_Clinical_Series_v4_16.csv" download>Table S15: De-Identified Clinical Case Illustration &amp; ACMG Criteria (6 Families .csv)</a>
          <a class="btn btn-ghost" href="./downloads/TableS16_Data_Provenance_and_Split_Licenses_v4_16.csv" download>Table S16: Verified Data Provenance &amp; Per-Component License Registry (.csv)</a>
          <a class="btn btn-ghost" href="./downloads/cds_33174_original_v4_16_CC_BY_NC.json.gz" download>Original Coding Atlas (33,174 SNVs + ESM1b, 0 REVEL, CC-BY-NC-4.0 .json.gz)</a>
          <a class="btn btn-ghost" href="./downloads/gnomad_v4_1_dmd_cds_overlay_v4_16_CC0.tsv.gz" download>gnomAD v4.1 Primary Coding Overlay (CC0 1.0 .tsv.gz)</a>
          <a class="btn btn-ghost" href="./downloads/delEx44_45_InterRun_Seed_Audit_v4_16.csv" download>delEx44-45 5-Seed Inter-Run Drift Audit (Pilot vs Production .csv)</a>
          <a class="btn btn-ghost" href="./downloads/fetch_lovd_dmd_pdb_v4_16.py" download>On-Demand Live Leiden LOVD v3 DMD Fetcher Script (MIT, Python 3.9+ .py)</a>
          <a class="btn btn-ghost" href="./downloads/fetch_revel_enst00000357033_v4_16.py" download>On-Demand Canonical ENST00000357033 REVEL Lookup Script (MIT, Python 3.9+ .py)</a>
          <a class="btn btn-ghost" href="./downloads/Track3_Full_Evaluation_Results_v4_16_strict_precision.json" download>Full-Precision Strict RFC-8259 Evaluation JSON v4.16 (0 REVEL .json)</a>
        </div>
        <h3 style="margin-block-start:1rem;">Vector Publication Figures v4.16 (SVG)</h3>
        <div style="display:flex;gap:0.45rem;flex-wrap:wrap;margin-block-start:0.4rem;">
          <a class="btn btn-ghost" href="./downloads/Fig1_Protocol_Flowchart_and_3D_Structural_Templates_v4_16.svg" download>Fig 1 v4.16 (.svg)</a>
          <a class="btn btn-ghost" href="./downloads/Fig2_Missense_Benchmark_and_WithinTemplate_Concordance_v4_16.svg" download>Fig 2 v4.16 (.svg)</a>
          <a class="btn btn-ghost" href="./downloads/Fig3_CrossModel_Splicing_Calibration_v4_16.svg" download>Fig 3 v4.16 (.svg)</a>
          <a class="btn btn-ghost" href="./downloads/Fig4_FullLocus_Atlas_Isoform_Audit_and_Henderson_v4_16.svg" download>Fig 4 v4.16 (.svg)</a>
          <a class="btn btn-ghost" href="./downloads/Fig5_Compact_InFrame_Deletion_Methodological_Evaluation_v4_16.svg" download>Fig 5 v4.16 (.svg)</a>
          <a class="btn btn-ghost" href="./downloads/Fig6_Cologne_Clinical_Flowchart_and_Case_Profiles_v4_16.svg" download>Fig 6 v4.16 (.svg)</a>
          <a class="btn btn-ghost" href="./downloads/FigS1_Expanded_Sensitivity_and_Biopsy_Descriptive_v4_16.svg" download>Fig S1 v4.16 (.svg)</a>
          <a class="btn btn-ghost" href="./downloads/FigS2_Genomic_Builds_ncRNA_Chromatin_v4_16.svg" download>Fig S2 v4.16 (.svg)</a>
        </div>
      </article>

      <article class="card">
        <h2>Deploy Website, PWA &amp; Live UCSC Track Hub</h2>
        <h3>GitHub Pages (Primary Live HTTPS Hosting &amp; Automated CI)</h3>
        <pre class="code-block"># Repository: https://github.com/drscirak-cloud/dmd-dualtrack-atlas-2026
# Enable Settings -&gt; Pages -&gt; Source: GitHub Actions
# Workflow .github/workflows/deploy-pages.yml builds web_portal/dist
# Live Portal: https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/
# Live REVEL-Free UCSC Hub: https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/ucsc_v4_16/hub.txt</pre>
        <h3>Firebase Hosting (Optional Secondary Mirror)</h3>
        <pre class="code-block">cd web_portal
npm ci &amp;&amp; npm run build
npx firebase-tools@latest login
npx firebase-tools@latest deploy --only hosting</pre>
      </article>
    </section>

    <section class="card">
      <h2>SHA-256 Integrity Registry (Frozen Track 1/2 Inputs &amp; Track 3 Reference Outputs)</h2>
      <div class="table-wrapper" tabindex="0" role="region" aria-label="SHA-256 verification hashes">
        <table class="data-table">
          <thead><tr><th>Category</th><th>File Name</th><th>SHA-256 Digest</th></tr></thead>
          <tbody>
            ${Object.entries(inHashes)
              .map(([k, v]) => `<tr><td><span class="badge badge-slate">Frozen Input</span></td><th class="mono">${escHtml(k)}</th><td class="mono" style="font-size:0.75rem;">${escHtml(v)}</td></tr>`)
              .join('')}
            ${Object.entries(v325Hashes)
              .map(([k, v]) => `<tr><td><span class="badge badge-teal">v3.2.5 Output</span></td><th class="mono">${escHtml(k)}</th><td class="mono" style="font-size:0.75rem;">${escHtml(v)}</td></tr>`)
              .join('')}
          </tbody>
        </table>
      </div>
    </section>
  `;
}

/* ==================== ROUTER & EVENT WIRING ==================== */
function getCurrentRoute(): RouteKey {
  const h = window.location.hash.replace(/^#/, '') as RouteKey;
  return ROUTES.includes(h) ? h : 'overview';
}

function updateNavActive(route: RouteKey): void {
  for (const a of Array.from(document.querySelectorAll<HTMLAnchorElement>('.primary-nav a[data-route]'))) {
    if (a.dataset.route === route) {
      a.setAttribute('aria-current', 'page');
    } else {
      a.removeAttribute('aria-current');
    }
  }
}

async function renderRoute(route: RouteKey): Promise<void> {
  if (route !== 'structures') disposeMolstarViewer();
  updateNavActive(route);
  if (route === 'overview') mainEl.innerHTML = renderOverview();
  else if (route === 'saturation') {
    v4ManifestState = await loadV4Manifest();
    mainEl.innerHTML = renderSaturationAtlas(v4ManifestState);
  }
  else if (route === 'deletions') mainEl.innerHTML = renderDeletions();
  else if (route === 'missense') mainEl.innerHTML = renderMissense();
  else if (route === 'structures') mainEl.innerHTML = renderStructures();
  else if (route === 'ucsc') mainEl.innerHTML = renderUcscHub();
  else if (route === 'submit') mainEl.innerHTML = renderSubmitView();
  else mainEl.innerHTML = renderMethods();

  await enhanceSubTabs(mainEl);

  if (route === 'saturation') {
    const form = document.getElementById('v4LookupForm') as HTMLFormElement | null;
    const input = document.getElementById('v4QueryInput') as HTMLInputElement | null;
    const outBox = document.getElementById('v4LookupOutput');

    const runLookup = async (rawQ: string) => {
      if (!outBox) return;
      if (v4ManifestState) {
        outBox.innerHTML = '<p class="kpi-sub">Validating GRCh38 reference and decoding 51.2 kb binary shard...</p>';
        try {
          const checked = await resolveAndValidateQueryV4(rawQ);
          if (checked.kind === 'error') {
            const cls = checked.code === 'REF_MISMATCH' || checked.code === 'REF_EQUALS_ALT' || checked.code === 'OUT_OF_LOCUS' ? 'callout-crimson' : 'callout-amber';
            outBox.innerHTML = `<div class="callout ${cls}"><strong>${escHtml(checked.code)}:</strong> ${escHtml(checked.message)}</div>`;
            return;
          }
          if (checked.kind === 'ambiguous_protein') {
            const btns = checked.candidates
              .map(
                (cand) =>
                  `<button type="button" class="btn btn-secondary btn-sm mono" data-v4-pick="${escHtml(cand.cdna)}">${escHtml(cand.cdna)} (chrX:${cand.pos.toLocaleString()} ${escHtml(cand.ref)}&gt;${escHtml(cand.alt)})</button>`
              )
              .join(' ');
            outBox.innerHTML = `
              <div class="callout callout-amber">
                <strong>Ambiguous protein-only query (<code>${escHtml(checked.proteinLabel)}</code>):</strong>
                ${checked.candidates.length} distinct <code>NM_004006.3</code> nucleotide alleles encode this protein change and can have different splicing scores.
                Select one explicit nucleotide allele below before displaying splicing scores:
                <div style="display:flex;gap:0.45rem;flex-wrap:wrap;margin-block-start:0.55rem;">${btns}</div>
              </div>`;
            for (const b of Array.from(outBox.querySelectorAll<HTMLButtonElement>('[data-v4-pick]'))) {
              b.addEventListener('click', () => {
                const val = b.dataset.v4Pick ?? '';
                if (input) input.value = val;
                void runLookup(val);
              });
            }
            return;
          }
          outBox.innerHTML = renderV4LookupResultHtml(checked.lookup, checked.highlightAlt);
        } catch (err: any) {
          outBox.innerHTML = `<div class="callout callout-crimson">Lookup error: ${escHtml(String(err?.message ?? err))}</div>`;
        }
      } else {
        // Fallback preview against bundled ClinVar-77 benchmark alleles when manifest_v4_16.json is unavailable
        const ql = rawQ.trim().toLowerCase().replace(/,/g, '');
        const match = DATA.missense.find(
          (m) =>
            ql.includes(String(m.grch38Pos)) ||
            m.cdna.toLowerCase() === ql ||
            m.protein.toLowerCase() === ql ||
            m.protein.toLowerCase().replace(/^p\./, '') === ql
        );
        if (match) {
          outBox.innerHTML = `
            <div class="callout callout-teal">
              <strong>Matched Bundled Benchmark Allele:</strong> <code>${escHtml(match.cdna)}</code> (<code>${escHtml(match.protein)}</code>, <code>${escHtml(match.grch38Variant)}</code>, ${escHtml(match.vcv)}) ·
              OpenSpliceAI <strong>${fmtNum(match.openSpliceAI, 4)}</strong> · AlphaMissense <strong>${fmtNum(match.alphaMissense, 4)}</strong> · ThermoMPNN <strong>${fmtNum(match.thermoMPNN, 2, ' kcal/mol')}</strong>
              <button type="button" class="btn btn-secondary btn-sm" style="margin-inline-start:0.6rem;" data-open-ms="${escHtml(match.blindedId)}">Open Full Details</button>
            </div>`;
        } else {
          outBox.innerHTML = `<div class="callout callout-amber">Coordinate <code>${escHtml(rawQ)}</code> requires the static <code>v4.16</code> binary shards (<code>./web_v4_atlas/manifest_v4_16.json</code> and 44 shard bins). Deploy the built <code>web_portal/dist/</code> bundle or inspect the UCSC hg38 bigWigs to resolve all 6,725,799 SNVs (<code>code_reproducibility/triage_dmd_variant.py</code> resolves the 33,174 coding SNVs, 6,228 high-splice SNVs &gt;= 0.20, and 236 cached splice variants offline).</div>`;
        }
      }
    };

    form?.addEventListener('submit', (ev) => {
      ev.preventDefault();
      if (input) void runLookup(input.value);
    });
    for (const btn of Array.from(mainEl.querySelectorAll<HTMLButtonElement>('[data-v4-preset]'))) {
      btn.addEventListener('click', () => {
        const val = btn.dataset.v4Preset ?? '';
        if (input) input.value = val;
        void runLookup(val);
      });
    }
    if (input) void runLookup(input.value);

    if (v4ManifestState) {
      const hiBox = document.getElementById('v4HighSpliceContainer');
      const cdsBox = document.getElementById('v4CodingContainer');
      void loadV4HighSpliceRows().then((rows) => {
        if (!hiBox) return;
        const top = rows.slice(0, 40);
        hiBox.innerHTML = `
          <p class="kpi-sub">Showing top 40 of <strong>${rows.length.toLocaleString()}</strong> SNVs with maxΔ ≥ 0.20 at ±500 bp. Click any coordinate to inspect all 3 alt bases.</p>
          <div class="table-wrapper" tabindex="0" role="region" aria-label="Top locus-wide splice hits">
            <table class="data-table" style="min-inline-size:480px">
              <thead><tr><th>GRCh38</th><th>Region</th><th>Class</th><th class="num">maxΔ</th><th>HGVS / ClinVar</th></tr></thead>
              <tbody>${top.map((r) => `<tr><td><button type="button" class="btn btn-ghost btn-sm mono" data-v4-preset="chrX:${r.pos} ${r.ref}>${r.alt}">chrX:${r.pos.toLocaleString()} ${r.ref}&gt;${r.alt}</button></td><td>${escHtml(r.region === 'Flank' ? 'Outside MANE (gene span)' : r.region)}</td><td style="font-size:0.78rem;">${escHtml(r.region_class ? (REGION_CLASS_LABELS[r.region_class] ?? r.region_class) : (r.is_exon ? 'Exonic' : r.is_flank50 ? 'Splice flank (±50 bp)' : 'Intronic (>50 bp)'))}</td><td class="num"><strong>${r.max_delta.toFixed(4)}</strong></td><td class="mono" style="font-size:0.75rem;">${escHtml(r.cdna || 'non-coding')} ${r.clnsig ? '· ' + escHtml(r.clnsig) : ''}</td></tr>`).join('')}</tbody>
            </table>
          </div>`;
        for (const b of Array.from(hiBox.querySelectorAll<HTMLButtonElement>('[data-v4-preset]'))) {
          b.addEventListener('click', () => {
            if (input) input.value = b.dataset.v4Preset ?? '';
            void runLookup(b.dataset.v4Preset ?? '');
          });
        }
      });
      void loadV4CodingRows().then((rows) => {
        if (!cdsBox) return;
        const top = rows.filter((r) => (r.osai ?? 0) >= 0.5 || (r.ddg ?? 0) >= 2.5 || r.zn_lig).slice(0, 40);
        cdsBox.innerHTML = `
          <p class="kpi-sub">Loaded <strong>${rows.length.toLocaleString()}</strong> coding SNVs. Highlighting ${top.length} high-impact splicing, folding (ΔΔG ≥ 2.5), or Zn²⁺ Cys4-ligand variants:</p>
          <div class="table-wrapper" tabindex="0" role="region" aria-label="High-impact coding saturation hits">
            <table class="data-table" style="min-inline-size:480px">
              <thead><tr><th>Variant</th><th class="num">OpenSpliceAI</th><th class="num">AM</th><th class="num">ΔΔG</th></tr></thead>
              <tbody>${top.map((r) => `<tr><td><button type="button" class="btn btn-ghost btn-sm mono" data-v4-preset="chrX:${r.pos} ${r.ref}>${r.alt}">${escHtml(r.cdna)} (${escHtml(r.prot)})</button></td><td class="num">${r.osai !== null ? r.osai.toFixed(3) : 'NA'}</td><td class="num">${r.am !== null ? r.am.toFixed(3) : 'NA'}</td><td class="num">${r.ddg !== null ? r.ddg.toFixed(2) : 'NA'}${r.zn_lig ? ' Zn' : ''}</td></tr>`).join('')}</tbody>
            </table>
          </div>`;
        for (const b of Array.from(cdsBox.querySelectorAll<HTMLButtonElement>('[data-v4-preset]'))) {
          b.addEventListener('click', () => {
            if (input) input.value = b.dataset.v4Preset ?? '';
            void runLookup(b.dataset.v4Preset ?? '');
          });
        }
      });
    }
  }

  if (route === 'deletions') {
    populateDeletionsTable();
    const tbl = document.getElementById('deletionsTable') as HTMLTableElement | null;
    if (tbl) enhanceSortableTable(tbl);
    const searchEl = document.getElementById('delSearchInput') as HTMLInputElement | null;
    const selEl = document.getElementById('delCohortSelect') as HTMLSelectElement | null;
    const expBtn = document.getElementById('exportDelCsvBtn');
    searchEl?.addEventListener('input', () => {
      delFilterSearch = searchEl.value;
      populateDeletionsTable();
    });
    selEl?.addEventListener('change', () => {
      delFilterCohort = selEl.value;
      populateDeletionsTable();
    });
    expBtn?.addEventListener('click', () => {
      const rows = getFilteredDeletions();
      downloadCsv(
        'DMD_Deletions_Filtered_v4_16.csv',
        ['deletion_id', 'fusion', 'deleted_aa', 'derived_len_class', 'qc_primary', 'qc_relaxed', 'delta_sasa_primary', 'delta_sasa_relaxed', 'dmd_count', 'classified_n', 'gherardi_wb_pct'],
        rows.map((d) => [d.id, d.fusion, d.deletedAA, d.derivedLenClass, String(d.qcStrictV323), String(d.qcSensBV324), d.deltaSasaStrict, d.deltaSasaSensB, d.dmdCount, d.classifiedN, d.gherardiWB])
      );
    });
  }

  if (route === 'missense') {
    populateMissenseTable();
    const tbl = document.getElementById('missenseTable') as HTMLTableElement | null;
    if (tbl) enhanceSortableTable(tbl);
    const xSel = document.getElementById('msXAxisSelect') as HTMLSelectElement | null;
    xSel?.addEventListener('change', () => {
      msXAxis = xSel.value as 'thermompnn' | 'alphamissense';
      const box = document.getElementById('msQuadBox');
      if (box) box.innerHTML = renderMissenseQuadrantSvg(DATA.missense, msXAxis);
    });
    const searchEl = document.getElementById('msSearchInput') as HTMLInputElement | null;
    const grpEl = document.getElementById('msGroupSelect') as HTMLSelectElement | null;
    const expBtn = document.getElementById('exportMsCsvBtn');
    searchEl?.addEventListener('input', () => {
      msFilterSearch = searchEl.value;
      populateMissenseTable();
    });
    grpEl?.addEventListener('change', () => {
      msFilterGroup = grpEl.value;
      populateMissenseTable();
    });
    expBtn?.addEventListener('click', () => {
      const rows = getFilteredMissense();
      downloadCsv(
        'DMD_Missense_Filtered_v4_16.csv',
        ['blinded_id', 'vcv', 'group', 'exon', 'cdna', 'protein', 'grch38_variant', 'openspliceai_maxdelta', 'thermompnn_ddg', 'alphamissense'],
        rows.map((m) => [m.blindedId, m.vcv, m.group, m.exon, m.cdna, m.protein, m.grch38Variant, m.openSpliceAI, m.thermoMPNN, m.alphaMissense])
      );
    });
  }

  if (route === 'structures') {
    const stage = document.getElementById('molstarStage');
    const active = STRUCTURE_PRESETS.find((p) => p.id === selectedPresetId) ?? STRUCTURE_PRESETS[0];
    if (stage) mountMolstarPreset(stage, active);
    for (const btn of Array.from(mainEl.querySelectorAll<HTMLButtonElement>('[data-preset-id]'))) {
      btn.addEventListener('click', () => {
        selectedPresetId = btn.dataset.presetId!;
        renderRoute('structures');
      });
    }
  }

  if (route === 'ucsc') {
    const inp = document.getElementById('hubUrlInput') as HTMLInputElement | null;
    const link = document.getElementById('launchUcscHubBtn') as HTMLAnchorElement | null;
    inp?.addEventListener('input', () => {
      if (!link) return;
      const u = inp.value.trim();
      if (u.startsWith('https://')) {
        link.href = `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chrX:31097677-33339609&hubUrl=${encodeURIComponent(u)}`;
        link.textContent = 'Open Track Hub in UCSC Genome Browser';
      } else {
        link.href = 'https://genome.ucsc.edu/cgi-bin/hgCustom?db=hg38';
        link.textContent = 'Open UCSC Custom Tracks (Set HTTPS URL above for Hub)';
      }
    });
  }

  if (route === 'submit') {
    wireSubmitView();
    if (pendingSubmitVariant) {
      const inp = document.getElementById('subVariantInput') as HTMLInputElement | null;
      if (inp) {
        inp.value = pendingSubmitVariant;
        document.getElementById('subLookupAtlasBtn')?.click();
      }
      pendingSubmitVariant = '';
    }
  }
}

// Delegated click handlers for modal details & submit prefill (works across SVG points & table rows)
mainEl.addEventListener('click', (ev) => {
  const target = ev.target as HTMLElement | null;
  if (!target) return;
  const subTrigger = target.closest<HTMLElement>('[data-submit-variant]');
  if (subTrigger?.dataset.submitVariant) {
    pendingSubmitVariant = subTrigger.dataset.submitVariant;
    if (window.location.hash === '#submit') {
      void renderRoute('submit');
    } else {
      window.location.hash = '#submit';
    }
    return;
  }
  const delTrigger = target.closest<HTMLElement>('[data-open-del]');
  if (delTrigger?.dataset.openDel) {
    openDeletionModal(delTrigger.dataset.openDel);
    return;
  }
  const msTrigger = target.closest<HTMLElement>('[data-open-ms]');
  if (msTrigger?.dataset.openMs) {
    openMissenseModal(msTrigger.dataset.openMs);
  }
});

window.addEventListener('hashchange', () => {
  renderRoute(getCurrentRoute());
});

renderRoute(getCurrentRoute());
