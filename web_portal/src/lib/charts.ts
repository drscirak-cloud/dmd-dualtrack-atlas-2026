import type { DeletionRecord, ExonItem, Inv2SummaryRow, MissenseRecord, PdbModuleItem } from './types';
import { escHtml } from './uiHelpers';

export function renderBrierForestSvg(rows: Inv2SummaryRow[]): string {
  const filtered = rows.filter((r) => r.DeltaBrier_B_minus_C1 !== null);
  const labelMap: Record<string, string> = {
    primary_v3_2_3_10of20_equal_junction_LOJO: 'Primary QC LOJO (n=10, eq)',
    primary_v3_2_3_10of20_patient_weighted_LOJO: 'Primary QC LOJO (n=10, pat)',
    sensitivityB_v3_2_4_14of20_equal_junction_LOJO: 'Relaxed-Flank LOJO (n=14, eq)',
    sensitivityB_v3_2_4_14of20_patient_weighted_LOJO: 'Relaxed-Flank LOJO (n=14, pat)',
    sensitivityB_v3_2_4_14of20_equal_junction_GroupKFold10: 'Relaxed-Flank 10-fold GKF (n=14)',
    same10_junctions_under_sensitivityB_qc_equal_junction_LOJO: 'Same 10 Junctions Relaxed QC',
    lim2020_cndr_primary_equal_junction_LOJO: 'Lim 2020 CNDR Primary (n=10)',
    lim2020_cndr_sensitivityB_equal_junction_LOJO: 'Lim 2020 CNDR Relaxed (n=13)',
    edystrophin_annotated_primary_LOJO: 'eDystrophin Primary (n=6; CI omitted)',
    edystrophin_annotated_sensitivityB_LOJO: 'eDystrophin Relaxed (n=9)',
  };

  const W = 740;
  const rowH = 32;
  const padL = 245;
  const padR = 145;
  const padT = 30;
  const padB = 40;
  const H = padT + filtered.length * rowH + padB;
  const minX = -0.30;
  const maxX = 0.08;
  const scaleX = (v: number) => padL + ((v - minX) / (maxX - minX)) * (W - padL - padR);
  const x0 = scaleX(0);

  const ticks = [-0.25, -0.2, -0.15, -0.1, -0.05, 0, 0.05];
  const grid = ticks
    .map((t) => {
      const x = scaleX(t);
      return `<line x1="${x.toFixed(1)}" y1="${padT - 8}" x2="${x.toFixed(1)}" y2="${H - padB}" stroke="var(--border)" stroke-dasharray="${t === 0 ? '' : '3 3'}" stroke-width="${t === 0 ? 1.6 : 1}"/>` +
        `<text x="${x.toFixed(1)}" y="${H - padB + 16}" text-anchor="middle" fill="var(--ink-muted)" font-size="10.5">${t >= 0 ? '+' : ''}${t.toFixed(2)}</text>`;
    })
    .join('');

  const items = filtered
    .map((r, i) => {
      const y = padT + i * rowH + rowH / 2;
      const val = Number(r.DeltaBrier_B_minus_C1);
      const showCi = r.n_junctions > 6 && Boolean(r.CI95_B_minus_C1);
      const m = showCi ? String(r.CI95_B_minus_C1).match(/\[([^,]+),\s*([^\]]+)\]/) : null;
      const lo = m ? Number(m[1]) : val;
      const hi = m ? Number(m[2]) : val;
      const cx = scaleX(Math.max(minX, Math.min(maxX, val)));
      const xLo = scaleX(Math.max(minX, Math.min(maxX, lo)));
      const xHi = scaleX(Math.max(minX, Math.min(maxX, hi)));
      const isMain = r.analysis.startsWith('primary_v3_2_3_10of20_equal') || r.analysis.startsWith('sensitivityB_v3_2_4_14of20_equal_junction_LOJO');
      const col = val >= 0 ? 'var(--accent)' : 'var(--crimson)';
      const lbl = labelMap[r.analysis] ?? r.analysis;
      const ciLines = m
        ? `<line x1="${xLo.toFixed(1)}" y1="${y}" x2="${xHi.toFixed(1)}" y2="${y}" stroke="${col}" stroke-width="2.2"/>
           <line x1="${xLo.toFixed(1)}" y1="${y - 4}" x2="${xLo.toFixed(1)}" y2="${y + 4}" stroke="${col}" stroke-width="1.6"/>
           <line x1="${xHi.toFixed(1)}" y1="${y - 4}" x2="${xHi.toFixed(1)}" y2="${y + 4}" stroke="${col}" stroke-width="1.6"/>`
        : '';
      return `
        <g>
          ${isMain ? `<rect x="4" y="${y - 13}" width="${W - 8}" height="26" rx="4" fill="var(--surface-alt)"/>` : ''}
          <text x="${padL - 10}" y="${y + 4}" text-anchor="end" fill="var(--ink)" font-size="11.2" font-weight="${isMain ? 700 : 500}">${escHtml(lbl)}</text>
          ${ciLines}
          <circle cx="${cx.toFixed(1)}" cy="${y}" r="${isMain ? 5 : 4}" fill="${col}"/>
          <text x="${W - padR + 10}" y="${y + 4}" fill="var(--ink-muted)" font-size="10.5" font-family="var(--font-mono)">${val >= 0 ? '+' : ''}${val.toFixed(5)} (p=${Number(r.p_perm_B_minus_C1).toFixed(3)})</text>
        </g>`;
    })
    .join('');

  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Compact v4.16 paired DeltaBrier forest plot comparing Model B versus Model C1">
    ${grid}
    <line x1="${x0.toFixed(1)}" y1="${padT - 8}" x2="${x0.toFixed(1)}" y2="${H - padB}" stroke="var(--ink-muted)" stroke-width="1.4"/>
    <text x="${x0 - 8}" y="${padT - 13}" text-anchor="end" fill="var(--crimson)" font-size="10" font-weight="600">Favors Model B (1D)</text>
    <text x="${x0 + 8}" y="${padT - 13}" text-anchor="start" fill="var(--accent)" font-size="10" font-weight="600">Favors C1 (+3D)</text>
    ${items}
    <text x="${(padL + (W - padR)) / 2}" y="${H - 6}" text-anchor="middle" fill="var(--ink-muted)" font-size="10.5">Paired DeltaBrier (Brier_B minus Brier_C1; 95% cluster bootstrap CI for n &gt; 6; omitted at n &lt;= 6)</text>
  </svg>`;
}

export function renderGherardiScatterSvg(deletions: DeletionRecord[]): string {
  const gh = deletions.filter((d) => d.inGherardi8);
  const W = 580;
  const H = 310;
  const padL = 56;
  const padR = 76;
  const padT = 26;
  const padB = 44;

  const points = gh.map((d) => {
    const rawMean = d.seeds.length
      ? d.seeds.reduce((acc, s) => acc + (s.delta_sasa_A2 ?? 0), 0) / d.seeds.length
      : 0;
    const x = d.qcStrictV323 && d.deltaSasaStrict !== null
      ? d.deltaSasaStrict
      : d.qcSensBV324 && d.deltaSasaSensB !== null
        ? d.deltaSasaSensB
        : rawMean;
    const status = d.qcStrictV323 ? 'strict' : d.qcSensBV324 ? 'sensb' : 'fail';
    return { d, x, y: d.gherardiWB ?? 0, status };
  });

  const minX = -90;
  const maxX = 480;
  const sx = (v: number) => padL + ((v - minX) / (maxX - minX)) * (W - padL - padR);
  const sy = (v: number) => H - padB - (v / 85) * (H - padT - padB);

  const gridY = [0, 20, 40, 60, 80]
    .map((t) => `<line x1="${padL}" y1="${sy(t).toFixed(1)}" x2="${W - padR}" y2="${sy(t).toFixed(1)}" stroke="var(--border)" stroke-dasharray="3 3"/>` +
      `<text x="${padL - 8}" y="${(sy(t) + 4).toFixed(1)}" text-anchor="end" fill="var(--ink-muted)" font-size="10.5">${t}%</text>`)
    .join('');

  const gridX = [-50, 0, 100, 200, 300, 400]
    .map((t) => `<line x1="${sx(t).toFixed(1)}" y1="${padT}" x2="${sx(t).toFixed(1)}" y2="${H - padB}" stroke="var(--border)" stroke-dasharray="${t === 0 ? '' : '3 3'}"/>` +
      `<text x="${sx(t).toFixed(1)}" y="${H - padB + 16}" text-anchor="middle" fill="var(--ink-muted)" font-size="10.5">${t}</text>`)
    .join('');

  // Fiorillo 2015 delEx45-47 spread bar (8% to 63% at fixed genotype)
  const fx = W - padR + 28;
  const fiorilloBar = `
    <line x1="${fx}" y1="${sy(63).toFixed(1)}" x2="${fx}" y2="${sy(8).toFixed(1)}" stroke="var(--amber)" stroke-width="5" stroke-linecap="round" opacity="0.8"/>
    <text x="${fx}" y="${sy(67).toFixed(1)}" text-anchor="middle" fill="var(--amber)" font-size="9.5" font-weight="700">Fiorillo</text>
    <text x="${fx}" y="${sy(67) + 11}" text-anchor="middle" fill="var(--ink-muted)" font-size="8.5">8-63%</text>
    <text x="${fx}" y="${sy(2).toFixed(1)}" text-anchor="middle" fill="var(--ink-muted)" font-size="8.5">n=10</text>
  `;

  const dots = points
    .map((p) => {
      const cx = sx(p.x);
      const cy = sy(p.y);
      const col = p.status === 'strict' ? 'var(--accent)' : p.status === 'sensb' ? 'var(--indigo)' : 'var(--ink-faint)';
      const dash = p.status === 'fail' ? 'stroke-dasharray="2 2"' : '';
      const flipLeft = cx > W - padR - 55;
      return `
        <g class="svg-clickable" data-open-del="${escHtml(p.d.id)}" style="cursor:pointer">
          <circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="6.2" fill="${p.status === 'fail' ? 'none' : col}" stroke="${col}" stroke-width="2" ${dash}>
            <title>${escHtml(p.d.id)}: WB ${p.y.toFixed(1)}%, DeltaSASA ${p.x.toFixed(2)} A^2 (${p.status})</title>
          </circle>
          <text x="${(flipLeft ? cx - 8 : cx + 8).toFixed(1)}" y="${(cy + 3).toFixed(1)}" text-anchor="${flipLeft ? 'end' : 'start'}" fill="var(--ink)" font-size="9.5" font-family="var(--font-mono)">${escHtml(p.d.id.replace('delEx', 'Δ'))}</text>
        </g>`;
    })
    .join('');

  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Gherardi 2017 Western blot dystrophin versus local 3D DeltaSASA scatter plot">
    ${gridY}${gridX}${fiorilloBar}${dots}
    <text x="${(padL + W - padR) / 2}" y="${H - 6}" text-anchor="middle" fill="var(--ink-muted)" font-size="11">Local 3D hydrophobic DeltaSASA (A^2; open circles = chimera pLDDT &lt; 70 raw 5-seed mean)</text>
    <text x="15" y="${(padT + H - padB) / 2}" transform="rotate(-90 15 ${(padT + H - padB) / 2})" text-anchor="middle" fill="var(--ink-muted)" font-size="11">Muscle Dys2 WB (%)</text>
  </svg>`;
}

export function renderMissenseQuadrantSvg(
  missense: MissenseRecord[],
  xMode: 'thermompnn' | 'alphamissense'
): string {
  const W = 680;
  const H = 360;
  const padL = 56;
  const padR = 26;
  const padT = 26;
  const padB = 46;

  const pts = missense.filter((m) => {
    if (xMode === 'thermompnn') return m.thermoMPNN !== null;
    return m.alphaMissense !== null;
  });

  const minX = xMode === 'thermompnn' ? -1.0 : 0.0;
  const maxX = xMode === 'thermompnn' ? 4.0 : 1.0;
  const sx = (v: number) => padL + ((v - minX) / (maxX - minX)) * (W - padL - padR);
  const sy = (v: number) => H - padB - Math.max(0, Math.min(1, v)) * (H - padT - padB);

  const xTicks = xMode === 'thermompnn' ? [-1, 0, 1, 2, 3, 4] : [0, 0.2, 0.4, 0.6, 0.8, 1.0];
  const yTicks = [0, 0.25, 0.5, 0.75, 1.0];

  const grid =
    xTicks
      .map((t) => `<line x1="${sx(t).toFixed(1)}" y1="${padT}" x2="${sx(t).toFixed(1)}" y2="${H - padB}" stroke="var(--border)" stroke-dasharray="3 3"/>` +
        `<text x="${sx(t).toFixed(1)}" y="${H - padB + 16}" text-anchor="middle" fill="var(--ink-muted)" font-size="10.5">${t}</text>`)
      .join('') +
    yTicks
      .map((t) => `<line x1="${padL}" y1="${sy(t).toFixed(1)}" x2="${W - padR}" y2="${sy(t).toFixed(1)}" stroke="${t === 0.5 ? 'var(--magenta)' : 'var(--border)'}" stroke-dasharray="${t === 0.5 ? '5 3' : '3 3'}"/>` +
        `<text x="${padL - 8}" y="${(sy(t) + 4).toFixed(1)}" text-anchor="end" fill="var(--ink-muted)" font-size="10.5">${t.toFixed(2)}</text>`)
      .join('');

  const keyLabels = new Set(['p.Ala437Gly', 'p.Asp451Tyr', 'p.Asp3187Gly', 'p.Cys3313Phe', 'p.His3350Tyr', 'p.Tyr3354Cys', 'p.Ala171Pro', 'p.Arg2205Met', 'p.Gly2097Val']);

  const dots = pts
    .map((m) => {
      const xv = xMode === 'thermompnn' ? (m.thermoMPNN as number) : (m.alphaMissense as number);
      const yv = m.openSpliceAI;
      const cx = sx(xv);
      const cy = sy(yv);
      const isZnLoss = m.znLigandsPresent !== null && m.znLigandsPresent < 4;
      const col = m.mechTag === 'PLP_HighSplice' ? 'var(--magenta)' : m.group === 'P/LP' ? 'var(--crimson)' : 'var(--blue)';
      const r = m.group === 'P/LP' ? 6 : 4.2;
      const labelHtml = keyLabels.has(m.protein)
        ? `<text x="${(cx + (cx > W - 120 ? -8 : 8)).toFixed(1)}" y="${(cy + (yv > 0.9 ? 13 : -7)).toFixed(1)}" text-anchor="${cx > W - 120 ? 'end' : 'start'}" fill="var(--ink)" font-size="9.5" font-weight="600">${escHtml(m.protein)}${isZnLoss ? ' [Zn2+]' : ''}</text>`
        : '';
      return `
        <g data-open-ms="${escHtml(m.blindedId)}" style="cursor:pointer">
          ${isZnLoss ? `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="10" fill="none" stroke="var(--amber)" stroke-width="2"/>` : ''}
          <circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${r}" fill="${col}" opacity="${m.group === 'P/LP' ? 0.95 : 0.68}" stroke="var(--surface)" stroke-width="1">
            <title>${escHtml(m.protein)} (${escHtml(m.cdna)}, ${escHtml(m.group)}) | OpenSpliceAI=${yv.toFixed(4)} | X=${xv.toFixed(3)}</title>
          </circle>
          ${labelHtml}
        </g>`;
    })
    .join('');

  const xLabel =
    xMode === 'thermompnn'
      ? 'Track 1 ThermoMPNN ddG (kcal/mol; n=51 experimental PDB anchors; amber ring = 8YT8 Zn2+ ligand loss)'
      : 'Track 2 Canonical ENST00000357033 AlphaMissense Score (n=77)';

  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Two-dimensional scatter plot of OpenSpliceAI versus protein pathogenicity predictor">
    ${grid}
    <text x="${W - padR - 4}" y="${sy(0.5) - 6}" text-anchor="end" fill="var(--magenta)" font-size="10" font-weight="600">OpenSpliceAI >= 0.50 (5/5 P/LP, 0/64 B/LB)</text>
    ${dots}
    <text x="${(padL + W - padR) / 2}" y="${H - 8}" text-anchor="middle" fill="var(--ink-muted)" font-size="11">${escHtml(xLabel)}</text>
    <text x="16" y="${(padT + H - padB) / 2}" transform="rotate(-90 16 ${(padT + H - padB) / 2})" text-anchor="middle" fill="var(--ink-muted)" font-size="11">OpenSpliceAI MANE 10kb maxDelta</text>
  </svg>`;
}

export function renderDmdLocusIdeogramSvg(
  exons: ExonItem[],
  pdbModules: PdbModuleItem[],
  missense: MissenseRecord[]
): string {
  const W = 960;
  const H = 190;
  const padL = 44;
  const padR = 24;
  const gMin = 31097677;
  const gMax = 33339609;
  // Display left-to-right in transcript 5'->3' order (Exon 1 at left = higher chrX coord, Exon 79 at right = lower chrX coord!)
  const sx = (pos: number) => padL + ((gMax - pos) / (gMax - gMin)) * (W - padL - padR);

  const exonBars = exons
    .map((ex) => {
      const x1 = sx(ex.end);
      const x2 = sx(ex.start);
      const w = Math.max(2.2, x2 - x1);
      return `<rect x="${x1.toFixed(1)}" y="74" width="${w.toFixed(1)}" height="22" fill="var(--ink-muted)" opacity="0.72"><title>Exon ${ex.exon} (${ex.ensembl_exon_id}): chrX:${ex.start.toLocaleString()}-${ex.end.toLocaleString()} (AA ${ex.aa_start}-${ex.aa_end})</title></rect>`;
    })
    .join('');

  const modBars = pdbModules
    .map((m, idx) => {
      const x1 = sx(m.grch38End);
      const x2 = sx(m.grch38Start);
      const w = Math.max(8, x2 - x1);
      const col = m.id.includes('Exon44') ? 'var(--amber)' : m.id.includes('AF2') ? 'var(--ink-faint)' : 'var(--accent)';
      const y = m.id.includes('Exon44') ? 108 : 34;
      return `
        <g>
          <rect x="${x1.toFixed(1)}" y="${y}" width="${w.toFixed(1)}" height="16" rx="3" fill="${col}" opacity="0.85">
            <title>${escHtml(m.id)} (${escHtml(m.pdbIds)}, ${escHtml(m.exonSpan)}): ${escHtml(m.finding)}</title>
          </rect>
          <text x="${(x1 + w / 2).toFixed(1)}" y="${y === 34 ? 26 - (idx % 2) * 11 : 138}" text-anchor="middle" fill="var(--ink)" font-size="9.5" font-weight="600">${escHtml(m.id.replace('_9D58_1DXX', '').replace('_1EG4_8YT8', '').replace('_WTFlank_QC_Hotspot', ' QC'))}</text>
        </g>`;
    })
    .join('');

  const pins = missense
    .filter((m) => m.group === 'P/LP')
    .map((m) => {
      const x = sx(m.grch38Pos);
      const col = m.mechTag === 'PLP_HighSplice' ? 'var(--magenta)' : 'var(--crimson)';
      return `<circle cx="${x.toFixed(1)}" cy="156" r="4.8" fill="${col}" data-open-ms="${escHtml(m.blindedId)}" style="cursor:pointer"><title>${escHtml(m.protein)} (${escHtml(m.cdna)}, Exon ${m.exon})</title></circle>`;
    })
    .join('');

  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="DMD GRCh38 79-exon genomic locus map with PDB anchor modules and pathogenic missense positions">
    <line x1="${padL}" y1="85" x2="${W - padR}" y2="85" stroke="var(--border-strong)" stroke-width="2"/>
    ${modBars}
    ${exonBars}
    <line x1="${padL}" y1="156" x2="${W - padR}" y2="156" stroke="var(--border)" stroke-dasharray="2 3"/>
    ${pins}
    <text x="${padL}" y="182" fill="var(--ink-muted)" font-size="10" font-family="var(--font-mono)">5' Exon 1 (chrX:33,211,549)</text>
    <text x="${W / 2}" y="182" text-anchor="middle" fill="var(--ink-muted)" font-size="10">DMD minus-strand orientation (2.24 Mb · 79 exons · NM_004006.3 · clickable P/LP pins)</text>
    <text x="${W - padR}" y="182" text-anchor="end" fill="var(--ink-muted)" font-size="10" font-family="var(--font-mono)">3' Exon 79 (chrX:31,119,222)</text>
  </svg>`;
}
