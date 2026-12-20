/**
 * Structured Community Variant & Experimental Evidence Submission Module (v4.16).
 *
 * Implements modern-web-guidance patterns plus strict allele disambiguation:
 * - Ambiguous protein-only queries (all 2,523 multi-SNV missense labels, including 23
 *   threshold-crossing proteins) present clickable nucleotide allele buttons and withhold
 *   splice scores and form submission until an explicit nucleotide allele is chosen.
 * - GRCh38 REF mismatches and REF == ALT identity inputs halt evaluation and block submission.
 * - ClinVar and gnomAD annotations match strictly by allele (including curated Table S6/S9
 *   non-coding ClinVar IDs) and never present missing gnomAD overlays as a measured zero.
 */

import {
  DMD_LOCUS_END,
  DMD_LOCUS_START,
  formatClinVarAlleleV4,
  formatGnomadAlleleV4,
  resolveAndValidateQueryV4,
  type V4AltPrediction,
  type V4BaseLookup,
} from './atlasV4';
import { escHtml } from './uiHelpers';

export const SUBMISSION_CONFIG = {
  contactEmail: 'sebahattin.cirak@uni-ulm.de',
  githubRepoUrl: 'https://github.com/drscirak-cloud/dmd-dualtrack-atlas-2026',
  license: 'CC-BY-NC-4.0',
  atlasVersion: 'v4.16',
};

export interface VariantSubmissionPayload {
  schema_version: string;
  submitted_utc: string;
  gene: string;
  transcript: string;
  genome_build: string;
  variant_input: string;
  grch38_pos: number | null;
  grch38_ref: string | null;
  grch38_alt: string | null;
  variant_class: string;
  evidence_type: string;
  assay_outcome: string;
  phenotype_category: string;
  dystrophin_wb_pct: string;
  pmid_or_doi: string;
  submitter_name: string;
  submitter_orcid: string;
  submitter_affiliation: string;
  notes: string;
  atlas_auto_join: {
    resolved_position: number | null;
    openspliceai_maxdelta: number | null;
    alphamissense: number | null;
    esm1b_llr: number | null;
    thermompnn_ddg: number | null;
    clinvar_2026_11: string;
    gnomad_v4_1_af: number | null;
    gnomad_v4_1_xy: number | null;
    gnomad_v4_1_status: string;
  } | null;
}

/** Accessible :user-invalid <-> aria-invalid synchronization utility (modern-web-guidance). */
export function wireAccessibleFormValidation(form: HTMLFormElement): void {
  let announcer = document.getElementById('formErrorAnnouncer');
  if (!announcer) {
    announcer = document.createElement('div');
    announcer.id = 'formErrorAnnouncer';
    announcer.setAttribute('aria-live', 'polite');
    announcer.className = 'visually-hidden';
    document.body.append(announcer);
  }
  let announceTimer: number | undefined;
  let announcedField: HTMLElement | null = null;
  const flagged = new WeakSet<HTMLElement>();
  const announced = new WeakSet<HTMLElement>();
  const supportsUserInvalid = typeof CSS !== 'undefined' && CSS.supports?.('selector(:user-invalid)');
  const dirtyFallback = new WeakMap<HTMLElement, { edited: boolean; blurred: boolean }>();

  const linkError = (el: HTMLElement, shown: boolean) => {
    const errorId = el.dataset.error;
    if (!errorId) return;
    const ids = (el.getAttribute('aria-describedby') || '')
      .split(/\s+/)
      .filter((id) => id && id !== errorId);
    if (shown) ids.push(errorId);
    if (ids.length) el.setAttribute('aria-describedby', ids.join(' '));
    else el.removeAttribute('aria-describedby');
  };

  const announceError = (el: HTMLInputElement | HTMLSelectElement | HTMLTextAreaElement) => {
    const errId = el.dataset.error;
    if (!errId || !announcer) return;
    const errEl = document.getElementById(errId);
    if (!errEl) return;
    const labelTxt = el.labels?.[0]?.textContent?.replace(/\s+/g, ' ').trim() ?? '';
    const msgTxt = errEl.textContent?.replace(/\s+/g, ' ').trim() ?? '';
    window.clearTimeout(announceTimer);
    announcer.textContent = '';
    announcedField = el;
    announceTimer = window.setTimeout(() => {
      if (announcer) announcer.textContent = `${labelTxt ? `${labelTxt}: ` : ''}${msgTxt}`;
    }, 500);
  };

  const syncAria = (rawTarget: EventTarget | null, announce = false) => {
    if (!(rawTarget instanceof HTMLElement)) return;
    if (!rawTarget.matches('input, select, textarea')) return;
    const el = rawTarget as HTMLInputElement | HTMLSelectElement | HTMLTextAreaElement;
    if (el.type === 'radio' || el.type === 'checkbox') return;

    let invalid = false;
    if (supportsUserInvalid) {
      invalid = el.matches(':user-invalid');
    } else {
      const st = dirtyFallback.get(el);
      invalid = Boolean(st?.blurred && !el.validity.valid);
      el.classList.toggle('user-invalid-fallback', invalid);
      el.classList.toggle('user-valid-fallback', Boolean(st?.blurred && el.validity.valid));
    }

    if (invalid) {
      if (announce && !announced.has(el)) {
        announceError(el);
        announced.add(el);
      }
      el.setAttribute('aria-invalid', 'true');
      linkError(el, true);
      flagged.add(el);
    } else if (flagged.has(el) || el.getAttribute('aria-invalid') !== 'true') {
      el.setAttribute('aria-invalid', 'false');
      linkError(el, false);
      flagged.delete(el);
      announced.delete(el);
      if (announcedField === el && announcer) {
        window.clearTimeout(announceTimer);
        announcer.textContent = '';
      }
    }
  };

  form.querySelectorAll<HTMLElement>('input:not([type="radio"]):not([type="checkbox"]), select, textarea').forEach((el) => {
    el.setAttribute('aria-invalid', 'false');
  });

  form.addEventListener(
    'blur',
    (e) => {
      const t = e.target as HTMLElement | null;
      if (!supportsUserInvalid && t) {
        const st = dirtyFallback.get(t) ?? { edited: false, blurred: false };
        st.blurred = true;
        dirtyFallback.set(t, st);
      }
      syncAria(t, true);
    },
    true
  );

  form.addEventListener('input', (e) => {
    const t = e.target as HTMLInputElement | HTMLTextAreaElement | null;
    if (!t) return;
    t.setCustomValidity?.('');
    if (!supportsUserInvalid) {
      const st = dirtyFallback.get(t) ?? { edited: false, blurred: false };
      st.edited = true;
      dirtyFallback.set(t, st);
    }
    if (t.hasAttribute('aria-invalid')) syncAria(t, false);
  });

  form.addEventListener(
    'change',
    (e) => {
      syncAria(e.target, true);
    },
    true
  );

  form.addEventListener(
    'invalid',
    (e) => {
      const t = e.target as HTMLElement | null;
      if (t) {
        announced.add(t);
        if (!supportsUserInvalid) {
          dirtyFallback.set(t, { edited: true, blurred: true });
        }
        syncAria(t, false);
      }
    },
    true
  );

  form.addEventListener('reset', () => {
    window.setTimeout(() => {
      form.querySelectorAll<HTMLElement>('input, select, textarea').forEach((el) => {
        dirtyFallback.delete(el);
        el.classList.remove('user-invalid-fallback', 'user-valid-fallback');
        flagged.delete(el);
        announced.delete(el);
        if (!el.matches('[type="radio"],[type="checkbox"]')) {
          el.setAttribute('aria-invalid', 'false');
          linkError(el, false);
        }
      });
    });
  });
}

export function renderSubmitView(): string {
  return `
    <section class="page-hero">
      <div class="hero-eyebrow">
        <span class="badge badge-teal">Zero-Login Open Submission</span>
        <span class="badge badge-indigo">Auto-Joins 6.73M Atlas v4.16</span>
        <span class="badge badge-slate">GRCh38 · NM_004006.3 (Dp427m)</span>
      </div>
      <h1>Submit a <em>DMD</em> Variant or Experimental RNA / Biopsy Record</h1>
      <p class="lead">
        Submit published or de-identified <em>DMD</em> variants, RT-PCR / minigene splicing findings, or quantitative muscle Western-blot records
        for curated inclusion in future atlas releases and the public UCSC Track Hub. No account login is required: your entry is validated client-side
        with strict GRCh38 reference-base checking and nucleotide-allele disambiguation, enriched against the live 6.73M-SNV atlas,
        and exported as a structured JSON/TSV record plus one-click GitHub Issue and email dispatch.
      </p>
      <div class="callout callout-amber">
        <strong>De-identification Notice:</strong> Submit only published literature records or fully de-identified variant/assay summaries
        (never enter patient names, birth dates, hospital IDs, or protected health information).
      </div>
    </section>

    <div class="grid-2" style="align-items:start;">
      <section class="card">
        <h2 id="submitFormHeading">Structured Variant Submission Form</h2>
        <form id="communitySubmitForm" aria-labelledby="submitFormHeading" method="POST" action="#submit" novalidate>
          <fieldset class="form-fieldset">
            <legend>1. Variant Identifier (GRCh38 / NM_004006.3)</legend>

            <div class="form-group">
              <label for="subVariantInput">GRCh38 Coordinate, Explicit HGVS cDNA, or Deletion Pattern <span aria-hidden="true">*</span></label>
              <span id="subVariantHint" class="form-hint">
                Examples: <code>chrX:32644153 G&gt;C</code>, <code>c.1310C&gt;G</code>, <code>c.782C&gt;G</code>, <code>p.Cys3313Phe</code>, or <code>delEx45-48</code>
                (locus <code>chrX:${DMD_LOCUS_START.toLocaleString()}-${DMD_LOCUS_END.toLocaleString()}</code>). Degenerate protein labels (e.g. <code>p.Thr261Ser</code>) prompt nucleotide allele selection before scoring.
              </span>
              <input
                type="text"
                id="subVariantInput"
                name="variant_input"
                required
                minlength="4"
                maxlength="120"
                autocorrect="off"
                autocapitalize="none"
                spellcheck="false"
                enterkeyhint="next"
                aria-describedby="subVariantHint"
                data-error="subVariantError"
                placeholder="chrX:32644153 G>C or c.1310C>G or delEx45-48"
              />
              <div id="subVariantError" class="error-msg">
                <span role="img" aria-label="Error">!</span> Enter a valid, unambiguous GRCh38 chrX:pos:ref:alt coordinate (31,097,677-33,339,609), explicit NM_004006.3 cDNA HGVS string, or exon deletion ID.
              </div>
              <div style="margin-block-start:0.45rem;">
                <button type="button" id="subLookupAtlasBtn" class="btn btn-secondary btn-sm">Check in Live 6.73M Atlas</button>
              </div>
            </div>

            <div class="form-group">
              <span class="form-group-label" id="subClassLabel">Variant Class <span aria-hidden="true">*</span></span>
              <div class="radio-group" role="radiogroup" aria-labelledby="subClassLabel">
                <label class="radio-option"><input type="radio" name="variant_class" value="missense_snv" checked /> Missense SNV</label>
                <label class="radio-option"><input type="radio" name="variant_class" value="deep_intronic_snv" /> Deep-intronic SNV (&gt;100 bp)</label>
                <label class="radio-option"><input type="radio" name="variant_class" value="synonymous_or_splice_flank_snv" /> Synonymous / Splice-flank SNV</label>
                <label class="radio-option"><input type="radio" name="variant_class" value="inframe_deletion" /> In-frame exon deletion</label>
                <label class="radio-option"><input type="radio" name="variant_class" value="other_dmd_variant" /> Other / complex</label>
              </div>
            </div>
          </fieldset>

          <fieldset class="form-fieldset">
            <legend>2. Experimental or Clinical Evidence</legend>

            <div class="form-group">
              <label for="subEvidenceSelect">Primary Evidence / Assay Type <span aria-hidden="true">*</span></label>
              <span id="subEvidenceHint" class="form-hint">Choose the primary experimental or clinical source supporting this variant.</span>
              <select id="subEvidenceSelect" name="evidence_type" required aria-describedby="subEvidenceHint" data-error="subEvidenceError">
                <option value="">Select an evidence type...</option>
                <option value="patient_muscle_rtpcr_rnaseq">Patient skeletal-muscle RT-PCR / RNA-seq</option>
                <option value="minigene_splicing_assay">Minigene splicing assay (e.g., HEK293T)</option>
                <option value="muscle_western_blot_ihc">Quantitative muscle Western blot / IHC</option>
                <option value="protein_stability_dsf_cd">Recombinant protein stability (DSF / CD / aggregation)</option>
                <option value="clinical_registry_dmd_bmd">Clinical DMD / IMD / BMD / XL-DCM cohort</option>
                <option value="clinvar_reclassification">ClinVar / LOVD curation update</option>
                <option value="ucsc_annotation_feedback">UCSC Track Hub / annotation feedback</option>
              </select>
              <div id="subEvidenceError" class="error-msg">
                <span role="img" aria-label="Error">!</span> Please choose an evidence or assay type.
              </div>
            </div>

            <div class="form-group">
              <span class="form-group-label" id="subOutcomeLabel">Observed Splicing / Functional Effect</span>
              <div class="radio-group" role="radiogroup" aria-labelledby="subOutcomeLabel">
                <label class="radio-option"><input type="radio" name="assay_outcome" value="aberrant_splicing_or_pseudoexon" checked /> Aberrant splicing / pseudoexon</label>
                <label class="radio-option"><input type="radio" name="assay_outcome" value="normal_splicing_negative" /> Normal splicing (negative)</label>
                <label class="radio-option"><input type="radio" name="assay_outcome" value="protein_instability_or_loss" /> Protein instability / loss</label>
                <label class="radio-option"><input type="radio" name="assay_outcome" value="clinical_only_no_assay" /> Clinical phenotype only</label>
              </div>
            </div>

            <div class="grid-2" style="gap:0.75rem;margin-block-end:0;">
              <div class="form-group">
                <label for="subPhenotypeSelect">Clinical Phenotype Category</label>
                <select id="subPhenotypeSelect" name="phenotype_category">
                  <option value="Not_reported">Not reported / assay-only</option>
                  <option value="DMD">Duchenne muscular dystrophy (DMD)</option>
                  <option value="IMD">Intermediate muscular dystrophy (IMD)</option>
                  <option value="BMD">Becker muscular dystrophy (BMD)</option>
                  <option value="XL_DCM">X-linked dilated cardiomyopathy</option>
                  <option value="Asymptomatic_or_Control">Asymptomatic carrier / control</option>
                </select>
              </div>
              <div class="form-group">
                <label for="subWbInput">Muscle Dystrophin (% normal, optional)</label>
                <span id="subWbHint" class="form-hint">Numeric 0 to 100 (e.g. 42.5)</span>
                <input
                  type="text"
                  inputmode="decimal"
                  id="subWbInput"
                  name="dystrophin_wb_pct"
                  pattern="^(?:100(?:\\.0+)?|\\d{1,2}(?:\\.\\d+)?)$"
                  aria-describedby="subWbHint"
                  data-error="subWbError"
                  placeholder="Optional"
                />
                <div id="subWbError" class="error-msg">
                  <span role="img" aria-label="Error">!</span> Enter a percentage between 0 and 100 (for example, 35.5).
                </div>
              </div>
            </div>

            <div class="form-group">
              <label for="subPmidInput">Reference PMID, DOI, or ClinVar VCV (optional)</label>
              <span id="subPmidHint" class="form-hint">Examples: <code>PMID:35165973</code>, <code>10.1002/humu.24355</code>, or <code>VCV000447251</code>.</span>
              <input
                type="text"
                id="subPmidInput"
                name="pmid_or_doi"
                maxlength="120"
                autocorrect="off"
                autocapitalize="none"
                spellcheck="false"
                aria-describedby="subPmidHint"
                placeholder="PMID / DOI / VCV accession"
              />
            </div>

            <div class="form-group">
              <label for="subNotesInput">Assay Details, Pseudoexon Borders, or Interpretation Notes <span aria-hidden="true">*</span></label>
              <span id="subNotesHint" class="form-hint">Include observed cryptic acceptor/donor positions, pseudoexon length (nt), transcript fraction, or exon boundaries.</span>
              <textarea
                id="subNotesInput"
                name="notes"
                rows="4"
                required
                minlength="10"
                maxlength="2000"
                aria-describedby="subNotesHint"
                data-error="subNotesError"
                placeholder="Describe observed splicing shift, pseudoexon borders, Western-blot antibody epitope, or clinical summary..."
              ></textarea>
              <div id="subNotesError" class="error-msg">
                <span role="img" aria-label="Error">!</span> Provide at least 10 characters describing the variant evidence or feedback.
              </div>
            </div>
          </fieldset>

          <fieldset class="form-fieldset">
            <legend>3. Submitter Attribution (Optional)</legend>
            <div class="grid-2" style="gap:0.75rem;margin-block-end:0;">
              <div class="form-group">
                <label for="subNameInput">Full Name</label>
                <input type="text" id="subNameInput" name="submitter_name" autocomplete="name" maxlength="100" placeholder="Optional" />
              </div>
              <div class="form-group">
                <label for="subOrcidInput">ORCID iD</label>
                <span id="subOrcidHint" class="form-hint">Format: 0000-0000-0000-0000</span>
                <input
                  type="text"
                  id="subOrcidInput"
                  name="submitter_orcid"
                  pattern="^\\d{4}-\\d{4}-\\d{4}-\\d{3}[\\dX]$"
                  autocorrect="off"
                  autocapitalize="none"
                  spellcheck="false"
                  aria-describedby="subOrcidHint"
                  data-error="subOrcidError"
                  placeholder="0009-0001-1011-2618"
                />
                <div id="subOrcidError" class="error-msg">
                  <span role="img" aria-label="Error">!</span> Enter a 16-digit ORCID in format 0000-0000-0000-0000 (last character may be X).
                </div>
              </div>
            </div>
            <div class="form-group">
              <label for="subAffilInput">Institution / Laboratory</label>
              <input type="text" id="subAffilInput" name="submitter_affiliation" autocomplete="organization" maxlength="180" placeholder="Optional" />
            </div>
          </fieldset>

          <div style="display:flex;gap:0.6rem;flex-wrap:wrap;margin-block-start:0.9rem;">
            <button type="submit" class="btn btn-primary">Validate &amp; Build Submission Package</button>
            <button type="reset" class="btn btn-ghost">Reset Form</button>
          </div>
        </form>
      </section>

      <aside style="display:flex;flex-direction:column;gap:1rem;">
        <section class="card">
          <h2>Live Atlas Cross-Check</h2>
          <p class="kpi-sub">Click <strong>Check in Live 6.73M Atlas</strong> or submit the form to auto-join existing GRCh38 OpenSpliceAI, AlphaMissense, ESM1b LLR, ThermoMPNN, CC0 gnomAD v4.1, and allele-matched ClinVar scores.</p>
          <div id="subAtlasPreview">
            <p class="kpi-sub">No variant checked yet.</p>
          </div>
        </section>

        <section class="card">
          <h2>Generated Submission Record &amp; Dispatch</h2>
          <div id="subDispatchOutput" role="status" aria-live="polite">
            <p class="kpi-sub">Complete and validate the form to generate a structured JSON/TSV submission package, prefilled GitHub Issue link, and structured email to <code>${escHtml(SUBMISSION_CONFIG.contactEmail)}</code>.</p>
          </div>
        </section>
      </aside>
    </div>
  `;
}

type SubmitJoinState =
  | { status: 'ok'; lookup: V4BaseLookup; chosen: V4AltPrediction }
  | { status: 'deletion' }
  | { status: 'custom_unresolved' }
  | { status: 'blocked'; reason: string };

export function wireSubmitView(): void {
  const form = document.getElementById('communitySubmitForm') as HTMLFormElement | null;
  const varInput = document.getElementById('subVariantInput') as HTMLInputElement | null;
  const lookupBtn = document.getElementById('subLookupAtlasBtn') as HTMLButtonElement | null;
  const previewBox = document.getElementById('subAtlasPreview');
  const dispatchBox = document.getElementById('subDispatchOutput');
  if (!form || !varInput || !previewBox || !dispatchBox) return;

  wireAccessibleFormValidation(form);

  const isDeletionPattern = (s: string) => /^del(?:Ex)?\d+(?:[-_]\d+)?$/i.test(s.trim());

  const wireAllelePickButtons = (container: HTMLElement) => {
    for (const btn of Array.from(container.querySelectorAll<HTMLButtonElement>('[data-pick-sub-allele]'))) {
      btn.addEventListener('click', () => {
        const picked = btn.dataset.pickSubAllele ?? '';
        if (picked) {
          varInput.value = picked;
          varInput.setCustomValidity('');
          void runAtlasPreview(picked);
        }
      });
    }
  };

  const runAtlasPreview = async (raw: string): Promise<SubmitJoinState> => {
    const q = raw.trim();
    if (!q) {
      previewBox.innerHTML = '<p class="kpi-sub">Enter a variant coordinate or HGVS identifier first.</p>';
      return { status: 'blocked', reason: 'Enter a variant identifier first.' };
    }
    if (isDeletionPattern(q)) {
      previewBox.innerHTML = `<div class="callout">Recognized in-frame exon deletion identifier <code>${escHtml(q)}</code>. Exon-level deletions are curated directly against the 246-pattern Track 1/2 deletion catalog.</div>`;
      return { status: 'deletion' };
    }
    previewBox.innerHTML = '<p class="kpi-sub">Validating GRCh38 reference and querying 51.2 kb binary shard...</p>';
    try {
      const checked = await resolveAndValidateQueryV4(q);

      if (checked.kind === 'error') {
        if (checked.code === 'REF_MISMATCH' || checked.code === 'REF_EQUALS_ALT' || checked.code === 'OUT_OF_LOCUS') {
          previewBox.innerHTML = `<div class="callout callout-crimson"><strong>Evaluation Halted (${escHtml(checked.code)}):</strong> ${escHtml(checked.message)}</div>`;
          return { status: 'blocked', reason: checked.message };
        }
        previewBox.innerHTML = `<div class="callout callout-amber">Could not resolve <code>${escHtml(q)}</code> inside <code>GRCh38 chrX:${DMD_LOCUS_START.toLocaleString()}-${DMD_LOCUS_END.toLocaleString()}</code> or <code>NM_004006.3</code> CDS. You may still submit it as a custom / complex variant record.</div>`;
        return { status: 'custom_unresolved' };
      }

      if (checked.kind === 'ambiguous_protein') {
        const btns = checked.candidates
          .map(
            (cand) =>
              `<button type="button" class="btn btn-secondary btn-sm mono" data-pick-sub-allele="${escHtml(cand.cdna)}">${escHtml(cand.cdna)} (chrX:${cand.pos.toLocaleString()} ${escHtml(cand.ref)}&gt;${escHtml(cand.alt)})</button>`
          )
          .join(' ');
        previewBox.innerHTML = `
          <div class="callout callout-amber">
            <strong>Ambiguous protein-only input (<code>${escHtml(checked.proteinLabel)}</code>):</strong>
            ${checked.candidates.length} distinct <code>NM_004006.3</code> nucleotide alleles encode this substitution and may differ substantially in splicing impact.
            Select the exact nucleotide allele below before inspecting splicing scores or building a submission package:
            <div style="display:flex;gap:0.45rem;flex-wrap:wrap;margin-block-start:0.55rem;">${btns}</div>
          </div>`;
        wireAllelePickButtons(previewBox);
        return {
          status: 'blocked',
          reason: `Ambiguous protein input ${checked.proteinLabel}: select one explicit nucleotide allele (${checked.candidates.map((c) => c.cdna).join(', ')}) before submitting.`,
        };
      }

      const rec = checked.lookup;
      if (!checked.explicitAllele || !checked.highlightAlt) {
        const btns = rec.alts
          .map(
            (a) =>
              `<button type="button" class="btn btn-secondary btn-sm mono" data-pick-sub-allele="chrX:${rec.pos}:${rec.ref}:${a.alt}">chrX:${rec.pos.toLocaleString()} ${rec.ref}&gt;${a.alt}${a.coding?.cdna ? ` (${escHtml(a.coding.cdna)})` : ''}</button>`
          )
          .join(' ');
        previewBox.innerHTML = `
          <div class="callout callout-amber">
            <strong>Select an explicit alternate allele at GRCh38 chrX:${rec.pos.toLocaleString()} (Ref: ${rec.ref}):</strong>
            <div style="display:flex;gap:0.45rem;flex-wrap:wrap;margin-block-start:0.55rem;">${btns}</div>
          </div>`;
        wireAllelePickButtons(previewBox);
        return {
          status: 'blocked',
          reason: `Select an explicit alternate allele at chrX:${rec.pos} before submitting.`,
        };
      }

      const chosen = rec.alts.find((a) => a.alt === checked.highlightAlt);
      if (!chosen) {
        const msg = `Invalid alternate allele ${checked.highlightAlt} for GRCh38 ref ${rec.ref} at chrX:${rec.pos}. Evaluation halted.`;
        previewBox.innerHTML = `<div class="callout callout-crimson"><strong>Evaluation Halted:</strong> ${escHtml(msg)}</div>`;
        return { status: 'blocked', reason: msg };
      }

      const c = chosen.coding;
      const hi = chosen.highSplice;
      const cur = chosen.curated;
      const cln = formatClinVarAlleleV4(chosen, rec.hasClinvar);
      const gn = formatGnomadAlleleV4(chosen, rec.isCds, rec.hasGnomad);
      const hgvsCdna = c?.cdna || hi?.cdna || cur?.cdna || 'Non-coding / intronic';

      previewBox.innerHTML = `
        <div class="callout">
          <strong>Matched GRCh38 chrX:${rec.pos.toLocaleString()} (${rec.ref}&gt;${chosen.alt})</strong><br/>
          HGVS: <code>${escHtml(hgvsCdna)}</code> ${c?.prot ? `· <code>${escHtml(c.prot)}</code>` : ''}<br/>
          OpenSpliceAI maxΔ: <strong>${chosen.max_delta.toFixed(4)}</strong> ·
          AlphaMissense: <strong>${c?.am !== null && c?.am !== undefined ? c.am.toFixed(4) : 'NA'}</strong> ·
          ESM1b LLR: <strong>${c?.esm1b_llr !== null && c?.esm1b_llr !== undefined ? c.esm1b_llr.toFixed(3) : 'NA'}</strong> ·
          ThermoMPNN ΔΔG: <strong>${c?.ddg !== null && c?.ddg !== undefined ? `${c.ddg > 0 ? '+' : ''}${c.ddg.toFixed(2)} kcal/mol` : 'NA'}</strong><br/>
          ClinVar (2026-11-22, allele-matched): <code>${escHtml(cln.text)}</code><br/>
          gnomAD v4.1: <code>${escHtml(gn.detailText)}</code>
        </div>`;
      return { status: 'ok', lookup: rec, chosen };
    } catch (err: any) {
      const msg = String(err?.message ?? err);
      previewBox.innerHTML = `<div class="callout callout-crimson">Atlas lookup failed: ${escHtml(msg)}</div>`;
      return { status: 'blocked', reason: msg };
    }
  };

  lookupBtn?.addEventListener('click', () => {
    void runAtlasPreview(varInput.value);
  });

  form.addEventListener('submit', async (ev) => {
    ev.preventDefault();
    const vRaw = varInput.value.trim();
    const mNum = vRaw.replace(/,/g, '').match(/^(?:(?:chr)?x(?::g\.|[:\-\s]+))?(\d{7,9})/i);
    if (mNum) {
      const p = Number(mNum[1]);
      if (p < DMD_LOCUS_START || p > DMD_LOCUS_END) {
        varInput.setCustomValidity(`Coordinate chrX:${p.toLocaleString()} lies outside DMD (chrX:${DMD_LOCUS_START.toLocaleString()}-${DMD_LOCUS_END.toLocaleString()}).`);
      } else {
        varInput.setCustomValidity('');
      }
    }

    if (!form.checkValidity()) {
      const firstBad = form.querySelector<HTMLElement>(':invalid');
      form.querySelectorAll<HTMLInputElement | HTMLSelectElement | HTMLTextAreaElement>('input, select, textarea').forEach((el) => {
        if (!el.validity.valid) el.dispatchEvent(new Event('invalid'));
      });
      firstBad?.focus();
      return;
    }

    const joined = await runAtlasPreview(vRaw);
    if (joined.status === 'blocked') {
      varInput.setCustomValidity(joined.reason);
      varInput.dispatchEvent(new Event('invalid'));
      dispatchBox.innerHTML = `<div class="callout callout-crimson"><strong>Submission blocked:</strong> ${escHtml(joined.reason)}</div>`;
      varInput.focus();
      return;
    }

    const fd = new FormData(form);
    const chosenAlt = joined.status === 'ok' ? joined.chosen : null;
    const lookup = joined.status === 'ok' ? joined.lookup : null;
    const cln = lookup && chosenAlt ? formatClinVarAlleleV4(chosenAlt, lookup.hasClinvar) : null;
    const gn = lookup && chosenAlt ? formatGnomadAlleleV4(chosenAlt, lookup.isCds, lookup.hasGnomad) : null;

    const payload: VariantSubmissionPayload = {
      schema_version: 'dmd_dualtrack_community_submission_v1',
      submitted_utc: new Date().toISOString(),
      gene: 'DMD (ENSG00000198947.19)',
      transcript: 'NM_004006.3 / ENST00000357033.9 (Dp427m)',
      genome_build: 'GRCh38 / hg38',
      variant_input: vRaw,
      grch38_pos: lookup ? lookup.pos : null,
      grch38_ref: lookup ? lookup.ref : null,
      grch38_alt: chosenAlt ? chosenAlt.alt : null,
      variant_class: String(fd.get('variant_class') ?? ''),
      evidence_type: String(fd.get('evidence_type') ?? ''),
      assay_outcome: String(fd.get('assay_outcome') ?? ''),
      phenotype_category: String(fd.get('phenotype_category') ?? ''),
      dystrophin_wb_pct: String(fd.get('dystrophin_wb_pct') ?? '').trim(),
      pmid_or_doi: String(fd.get('pmid_or_doi') ?? '').trim(),
      submitter_name: String(fd.get('submitter_name') ?? '').trim(),
      submitter_orcid: String(fd.get('submitter_orcid') ?? '').trim(),
      submitter_affiliation: String(fd.get('submitter_affiliation') ?? '').trim(),
      notes: String(fd.get('notes') ?? '').trim(),
      atlas_auto_join: lookup && chosenAlt && cln && gn
        ? {
            resolved_position: lookup.pos,
            openspliceai_maxdelta: Number(chosenAlt.max_delta.toFixed(4)),
            alphamissense: chosenAlt.coding?.am ?? null,
            esm1b_llr: chosenAlt.coding?.esm1b_llr ?? null,
            thermompnn_ddg: chosenAlt.coding?.ddg ?? null,
            clinvar_2026_11: cln.text,
            gnomad_v4_1_af: gn.af,
            gnomad_v4_1_xy: gn.hemi,
            gnomad_v4_1_status: gn.detailText,
          }
        : null,
    };

    const jsonStr = JSON.stringify(payload, null, 2);
    const issueTitle = `[DMD Submission] ${payload.variant_input} (${payload.evidence_type})`;
    const issueBody = [
      '### DMD Variant / Experimental Evidence Submission',
      `- **Variant:** \`${payload.variant_input}\``,
      `- **GRCh38 Resolved:** ${payload.grch38_pos ? `chrX:${payload.grch38_pos} ${payload.grch38_ref}>${payload.grch38_alt}` : 'Custom / Deletion'}`,
      `- **Class:** ${payload.variant_class}`,
      `- **Evidence Type:** ${payload.evidence_type}`,
      `- **Assay Outcome:** ${payload.assay_outcome}`,
      `- **Phenotype:** ${payload.phenotype_category}${payload.dystrophin_wb_pct ? ` (WB ${payload.dystrophin_wb_pct}%)` : ''}`,
      `- **Reference (PMID/DOI/VCV):** ${payload.pmid_or_doi || 'None provided'}`,
      `- **Submitter:** ${payload.submitter_name || 'Anonymous'}${payload.submitter_orcid ? ` (ORCID: ${payload.submitter_orcid})` : ''}${payload.submitter_affiliation ? `, ${payload.submitter_affiliation}` : ''}`,
      '',
      '### Evidence Summary',
      payload.notes,
      '',
      '### Structured JSON Payload',
      '```json',
      jsonStr,
      '```',
    ].join('\n');

    const ghUrl = `${SUBMISSION_CONFIG.githubRepoUrl}/issues/new?labels=variant-submission&title=${encodeURIComponent(issueTitle)}&body=${encodeURIComponent(issueBody)}`;
    const mailUrl = `mailto:${SUBMISSION_CONFIG.contactEmail}?subject=${encodeURIComponent(issueTitle)}&body=${encodeURIComponent(issueBody.slice(0, 1800))}`;

    dispatchBox.innerHTML = `
      <div class="callout">
        <strong>Submission package validated and ready.</strong> Choose any channel below (download local JSON/TSV, open a prefilled GitHub Issue, or dispatch via email):
      </div>
      <div style="display:flex;gap:0.5rem;flex-wrap:wrap;margin-block:0.75rem;">
        <button type="button" id="dlSubJsonBtn" class="btn btn-primary btn-sm">Download JSON Record</button>
        <button type="button" id="dlSubTsvBtn" class="btn btn-secondary btn-sm">Download TSV Row</button>
        <a class="btn btn-secondary btn-sm" href="${escHtml(ghUrl)}" target="_blank" rel="noopener noreferrer">Open Prefilled GitHub Issue</a>
        <a class="btn btn-ghost btn-sm" href="${escHtml(mailUrl)}">Email to Curator</a>
      </div>
      <pre class="code-block" style="max-block-size:280px;overflow:auto;">${escHtml(jsonStr)}</pre>
    `;

    document.getElementById('dlSubJsonBtn')?.addEventListener('click', () => {
      const blob = new Blob([jsonStr], { type: 'application/json;charset=utf-8' });
      const u = URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = u;
      a.download = `DMD_Submission_${vRaw.replace(/[^a-zA-Z0-9_-]+/g, '_')}.json`;
      document.body.appendChild(a);
      a.click();
      a.remove();
      URL.revokeObjectURL(u);
    });

    document.getElementById('dlSubTsvBtn')?.addEventListener('click', () => {
      const cols = ['submitted_utc', 'variant_input', 'grch38_pos', 'grch38_ref', 'grch38_alt', 'variant_class', 'evidence_type', 'assay_outcome', 'phenotype_category', 'dystrophin_wb_pct', 'pmid_or_doi', 'submitter_name', 'submitter_orcid', 'notes'];
      const vals = cols.map((k) => String((payload as any)[k] ?? '').replace(/[\t\r\n]+/g, ' '));
      const tsv = `${cols.join('\t')}\n${vals.join('\t')}\n`;
      const blob = new Blob([tsv], { type: 'text/tab-separated-values;charset=utf-8' });
      const u = URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = u;
      a.download = `DMD_Submission_${vRaw.replace(/[^a-zA-Z0-9_-]+/g, '_')}.tsv`;
      document.body.appendChild(a);
      a.click();
      a.remove();
      URL.revokeObjectURL(u);
    });
  });
}
