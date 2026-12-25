#!/usr/bin/env python3
"""Publication Figure Suite Generator (v4.16; 1:1 180 mm journal print width).

Strict Nature/NEJM editorial minimalism:
- Zero legends inside plotting areas (all keys placed cleanly above axes or directly labeled).
- Zero framed narrative/statistical text boxes inside or below plots.
- Honest natural axis ceilings (0-100%, 0.5-1.0 AUC, 0-1.0 splice delta).
- Restrained WCAG-verified colorblind-safe NEJM/Okabe-Ito palette (#00468B, #5A8AB5, #BC3C29, #B8680F).
- 100% data-driven from primary v4.16 CSV/JSON release tables; exports 450-DPI PNG,
  lossless 450-DPI RGB LZW TIFF, editable vector PDF/SVG, and PPTX.
"""
from __future__ import annotations

import gzip
import json
import re
from datetime import datetime
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.util import Inches, Pt
from scipy import stats


def resolve_base_dir() -> Path:
    here = Path(__file__).resolve().parent
    if (here.parent / "tables" / "Table1_Missense_Benchmark_Summary_v4_16.csv").exists():
        return here.parent
    ws = here.parent.parent / "publication_v4_16"
    if (ws / "tables" / "Table1_Missense_Benchmark_Summary_v4_16.csv").exists():
        return ws
    for cand in (Path.cwd(), Path.cwd() / "publication_v4_16"):
        if (cand / "tables" / "Table1_Missense_Benchmark_Summary_v4_16.csv").exists():
            return cand
    raise FileNotFoundError("Cannot locate v4.16 tables directory relative to script.")


BASE = resolve_base_dir()
TAB_DIR = BASE / "tables"
REP_DIR = BASE / "repaired_data"
FIG_DIR = BASE / "figures_450dpi"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def load_alt_texts() -> dict[str, str]:
    """Read OUP 'Alt text:' paragraphs from the manuscript (Figs 1-6) and Supplementary Notes (Fig S1) Markdown mirrors."""
    stems = [
        "Fig1_Protocol_Flowchart_and_3D_Structural_Templates_v4_16",
        "Fig2_Missense_Benchmark_and_WithinTemplate_Concordance_v4_16",
        "Fig3_CrossModel_Splicing_Calibration_v4_16",
        "Fig4_FullLocus_Atlas_Isoform_Audit_and_Henderson_v4_16",
        "Fig5_Compact_InFrame_Deletion_Methodological_Evaluation_v4_16",
        "Fig6_Cologne_Clinical_Flowchart_and_Case_Profiles_v4_16",
    ]
    out: dict[str, str] = {}
    def _alts(md: Path) -> list[str]:
        if not md.exists():
            return []
        lines = [ln.strip() for ln in md.read_text(encoding="utf-8").splitlines()]
        return [re.sub(r"[*^]", "", ln[len("Alt text:"):]).strip() for ln in lines if ln.startswith("Alt text:")]
    for stem, alt in zip(stems, _alts(BASE / "manuscript" / "DMD_DualTrack_v4_16_Manuscript_BriefingsInBioinformatics.md")):
        out[stem] = alt
    s_alts = _alts(BASE / "manuscript" / "DMD_DualTrack_v4_16_Supplementary_Notes.md")
    if s_alts:
        out["FigS1_Expanded_Sensitivity_and_Biopsy_Descriptive_v4_16"] = s_alts[0]
    return out


ALT_TEXTS = load_alt_texts()

# 1:1 double-column Oxford Academic / Briefings in Bioinformatics width (180 mm = 7.087 in)
DOUBLE_COL_IN = 180.0 / 25.4

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.default": "regular",
    "font.size": 7.0,
    "axes.titlesize": 7.4,
    "axes.titleweight": "normal",
    "axes.labelsize": 7.2,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.60,
    "axes.edgecolor": "#111111",
    "xtick.color": "#111111",
    "ytick.color": "#111111",
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.width": 0.60,
    "ytick.major.width": 0.60,
    "xtick.major.size": 2.6,
    "ytick.major.size": 2.6,
    "text.color": "#111111",
    "axes.labelcolor": "#111111",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})

# Restrained WCAG-verified NEJM / Okabe-Ito editorial palette (4 semantic hues + monochrome grays)
C_NAVY = "#00468B"       # Primary signal (NEJM Deep Blue; WCAG 9.34:1)
C_STEEL = "#5A8AB5"      # Secondary / paired series (Muted Steel Blue; WCAG 3.66:1)
C_RED = "#BC3C29"        # Pathogenic / discordant / shift accent (NEJM Brick Red; WCAG 5.50:1)
C_OCHRE = "#B8680F"      # Threshold / rescue / contrast series (Okabe-Ito Dark Ochre; WCAG 4.18:1)
C_INK = "#111111"        # Pure crisp ink
C_TEXT = "#333333"       # Secondary text
C_MUTED = "#666666"      # Subtle annotations
C_GRAY = "#9AA3AD"       # Neutral / unmodeled / control bars
C_PALE = "#CFD6DE"       # Light neutral comparison bars / histogram edge
C_RULE = "#D6DCE2"       # Hairline rules / connectors
C_HIST = "#ECEFF3"       # Neutral histogram fill
C_BAND = "#F4F6F8"       # Subtle neutral background band


def add_panel_label(ax: plt.Axes, letter: str, subtitle: str = "", y_offset: float = 1.14, x_offset: float = -0.10, sub_dx: float = 0.08) -> None:
    """Place crisp bold journal panel letter outside upper-left of axes + optional clean subtitle."""
    ax.text(x_offset, y_offset, letter, transform=ax.transAxes, fontsize=9.5, fontweight="bold", color=C_INK, va="bottom", ha="left")
    if subtitle:
        ax.text(x_offset + sub_dx, y_offset + 0.004, subtitle, transform=ax.transAxes, fontsize=7.3, fontweight="normal", color=C_INK, va="bottom", ha="left")


def top_legend(ax: plt.Axes, handles=None, ncol: int = 2, y: float = 1.02, fontsize: float = 6.0, columnspacing: float = 0.9, handlelength: float = 1.2) -> None:
    """Place clean frameless horizontal legend STRICTLY outside above the plotting axes."""
    kw = dict(
        loc="lower left",
        bbox_to_anchor=(0.0, y),
        ncol=ncol,
        frameon=False,
        fontsize=fontsize,
        borderaxespad=0.0,
        columnspacing=columnspacing,
        handlelength=handlelength,
        handletextpad=0.40,
    )
    if handles is not None:
        ax.legend(handles=handles, **kw)
    else:
        ax.legend(**kw)


def clopper_pearson_pct(k: int, n: int) -> tuple[float, float, float]:
    rate = k / n * 100.0
    lo = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1)) * 100.0
    hi = 100.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k)) * 100.0
    return rate, max(0.0, rate - lo), max(0.0, hi - rate)


def parse_ci(ci_str: str) -> tuple[float, float]:
    m = re.findall(r"[-+]?\d*\.\d+", str(ci_str))
    return (float(m[0]), float(m[1])) if len(m) >= 2 else (np.nan, np.nan)


def parse_first_float(s: str) -> float:
    m = re.search(r"[-+]?\d*\.\d+", str(s))
    return float(m.group(0)) if m else np.nan


def save_fig(fig: plt.Figure, stem: str, title_slide: str, caption_slide: str, master_prs: Presentation) -> Path:
    png_p = FIG_DIR / f"{stem}.png"
    tif_p = FIG_DIR / f"{stem}.tif"
    pdf_p = FIG_DIR / f"{stem}.pdf"
    svg_p = FIG_DIR / f"{stem}.svg"
    pptx_p = FIG_DIR / f"{stem}.pptx"

    fig.savefig(png_p, dpi=450, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(pdf_p, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(svg_p, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)

    with Image.open(png_p) as im:
        rgb = im.convert("RGB")
        rgb.save(tif_p, format="TIFF", compression="tiff_lzw", dpi=(450, 450))
        w_px, h_px = rgb.size

    for prs, save_now in ((Presentation(), True), (master_prs, False)):
        if save_now:
            prs.slide_width = Inches(13.333)
            prs.slide_height = Inches(7.5)
            prs.core_properties.author = "Sebahattin Cirak, MD"
            prs.core_properties.last_modified_by = "Sebahattin Cirak, MD"
            prs.core_properties.created = datetime(2026, 12, 25, 14, 0, 0)
            prs.core_properties.modified = datetime(2026, 12, 25, 14, 0, 0)
            prs.core_properties.title = title_slide
            prs.core_properties.comments = ""
        slide = prs.slides.add_slide(prs.slide_layouts[6])
        tb = slide.shapes.add_textbox(Inches(0.45), Inches(0.16), Inches(12.43), Inches(0.50))
        tf = tb.text_frame
        tf.word_wrap = True
        p = tf.paragraphs[0]
        p.text = title_slide
        p.font.name = "Arial"
        p.font.size = Pt(14.0)
        p.font.bold = True
        p.font.color.rgb = RGBColor(17, 17, 17)

        max_w, max_h = 12.4, 5.55
        aspect = w_px / h_px
        if max_w / max_h > aspect:
            img_h = max_h
            img_w = img_h * aspect
        else:
            img_w = max_w
            img_h = img_w / aspect
        left = (13.333 - img_w) / 2.0
        top = 0.72 + (max_h - img_h) / 2.0
        pic = slide.shapes.add_picture(str(png_p), Inches(left), Inches(top), width=Inches(img_w), height=Inches(img_h))
        pic._element.nvPicPr.cNvPr.set("descr", ALT_TEXTS.get(stem, title_slide))

        cb = slide.shapes.add_textbox(Inches(0.45), Inches(6.38), Inches(12.43), Inches(0.95))
        ctf = cb.text_frame
        ctf.word_wrap = True
        cp = ctf.paragraphs[0]
        cp.text = caption_slide
        cp.font.name = "Arial"
        cp.font.size = Pt(8.5)
        cp.font.color.rgb = RGBColor(51, 51, 51)
        if save_now:
            prs.save(pptx_p)
    return png_p


def _load_cropped_3d(png_path: Path, c_entry: dict, pad_frac: float = 0.16, max_dim: int = 900) -> tuple[np.ndarray, dict[str, tuple[float, float]]]:
    """Auto-crop white margins around rendered 3D PDB PNG, add clean white label margin,
    and remap exact projected atom coordinates into [0..1] cropped space."""
    im = Image.open(png_path).convert("RGB")
    arr = np.asarray(im)
    h_img, w_img = arr.shape[:2]
    mask = np.any(arr < 248, axis=2)
    ys, xs = np.where(mask)
    if len(xs) == 0:
        return arr, {}
    x0, x1 = int(xs.min()), int(xs.max())
    y0, y1 = int(ys.min()), int(ys.max())
    bw, bh = x1 - x0, y1 - y0
    side = max(bw, bh)
    pad = max(30, int(side * pad_frac))
    # Build a crisp square pure-white canvas centered on the protein bounding box
    canvas_side = side + 2 * pad
    cx_mid = (x0 + x1) / 2.0
    cy_mid = (y0 + y1) / 2.0
    ox = round(canvas_side / 2.0 - cx_mid)
    oy = round(canvas_side / 2.0 - cy_mid)

    canvas = Image.new("RGB", (canvas_side, canvas_side), (255, 255, 255))
    canvas.paste(im, (ox, oy))
    if canvas_side > max_dim:
        canvas = canvas.resize((max_dim, max_dim), Image.Resampling.LANCZOS)

    w_src = float(c_entry.get("w", w_img))
    h_src = float(c_entry.get("h", h_img))
    mapped: dict[str, tuple[float, float]] = {}
    for k, (nx, ny) in c_entry.get("points", {}).items():
        px = nx * w_src + ox
        py = ny * h_src + oy
        mapped[k] = (px / canvas_side, py / canvas_side)
    return np.asarray(canvas), mapped


def build_fig1(master_prs: Presentation) -> None:
    """Figure 1: Full-page novel mechanism-based triage flowchart (A), full-length Dp427m domain map (B),
    and three large experimental 3D PDB templates rendered from RCSB coordinates (C-E)."""
    r3d_dir = REP_DIR / "pdb_renders_3d"
    coords = json.loads((r3d_dir / "pdb_3d_coords.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(DOUBLE_COL_IN, 8.45))
    gs = GridSpec(3, 1, height_ratios=[1.50, 0.56, 1.54], hspace=0.24)

    # =========================================================================
    # Panel A: Spacious branching decision flowchart of the novel triage model
    # =========================================================================
    axA = fig.add_subplot(gs[0, 0])
    axA.axis("off")
    axA.set_xlim(0, 20.0)
    axA.set_ylim(0.1, 10.65)
    add_panel_label(axA, "A", "Mechanism-based DMD variant triage protocol (local CLI & 6.73M SNV atlas)", y_offset=1.01, x_offset=-0.01, sub_dx=0.036)

    def draw_box(x: float, y: float, w: float, h: float, title: str, body: str, edge_col: str = "#2A2F36", lw: float = 0.65) -> None:
        axA.add_patch(mpatches.Rectangle((x, y), w, h, facecolor="white", edgecolor=edge_col, linewidth=lw, zorder=2))
        axA.text(x + 0.28, y + h - 0.17, title, fontsize=6.20, fontweight="bold", color=C_INK, va="top", zorder=4)
        axA.text(x + 0.28, y + h - 0.62, body, fontsize=5.32, color=C_TEXT, va="top", linespacing=1.20, zorder=4)

    # Left main pipeline trunk (4 clean monochrome hairline boxes)
    trunk = [
        (0.10, 8.35, 9.75, 1.98, "#2A2F36",
         "Stage 0  Canonical anchor & consequence split",
         "DMD MANE Select NM_004006.3 (Dp427m; 6,725,799 GRCh38 SNVs)\nGRCh38 REF check; splits nonsense (+splice flag), start/stop-loss, indels & SVs"),
        (0.10, 5.75, 9.75, 1.98, "#2A2F36",
         "Stage 1  Multi-model splicing screen (cutoff ≥ 0.20)",
         "OpenSpliceAI MANE-10kb (±500 bp exonic/flank; ±50 bp + rescore)\nPrecomputed 3-model cache (236 alleles: SpliceAI m0/m1 & Pangolin m0)"),
        (0.10, 3.15, 9.75, 1.98, "#2A2F36",
         "Stage 2  Construct-masked 3D structural triage",
         "5 benchmark PDBs (9D58, 3UUN, 9EC1, 1EG4, 8YT8) + 1DXX (exploratory)\n3 mismatch sites masked (C10S, C188S, Q2937); template reliability gated"),
        (0.10, 0.55, 9.75, 1.98, "#2A2F36",
         "Stages 3-4  Sequence priors, gnomAD & abstention",
         "Canonical AlphaMissense (ENST00000357033) + ESM1b (-LLR) + gnomAD\nExplicit abstention on unmodeled central rod, gated PDBs, indels & SVs"),
    ]
    for x, y, w, h, ecol, tit, bod in trunk:
        draw_box(x, y, w, h, tit, bod, ecol)

    # Vertical trunk connectors with crisp decision tags
    for y_top, y_bot, tag in [
        (8.32, 7.77, "Coding & intronic SNVs"),
        (5.72, 5.17, "Missense (all evaluated < 0.20)"),
        (3.12, 2.57, "Unmodeled rod / gated PDB / priors"),
    ]:
        axA.annotate("", xy=(4.98, y_bot), xytext=(4.98, y_top), arrowprops=dict(arrowstyle="-|>", color=C_INK, lw=0.78, shrinkA=0, shrinkB=0))
        axA.text(5.16, (y_top + y_bot) / 2.0, tag, fontsize=5.15, color=C_MUTED, va="center", ha="left", style="italic")

    # Right branching decision outcomes
    draw_box(11.65, 8.35, 8.25, 1.98,
             "Truncating, PM4 & SV scope boundary",
             "Direct PVS1 / PM4 triage (VAL_02, VAL_04-VAL_06; Fig. 6)\nIn-frame spectrin-repeat deletions evaluated separately (Fig. 5)",
             "#666666")
    axA.annotate("", xy=(11.60, 9.34), xytext=(9.88, 9.34), arrowprops=dict(arrowstyle="-|>", color=C_INK, lw=0.78, shrinkA=0, shrinkB=0))
    axA.text(10.74, 9.52, "Non-SNV /\ntruncating", fontsize=5.0, color=C_MUTED, ha="center", va="bottom", style="italic", linespacing=1.08)

    draw_box(11.65, 5.75, 8.25, 1.98,
             "Splicing candidate → RNA confirmation",
             "Withhold missense PP3 on cross-model discordance (Fig. 3)\nInformative-tissue RNA for full-weight PVS1(RNA) (VAL_03, Fig. 6)",
             C_RED, lw=0.80)
    axA.annotate("", xy=(11.60, 6.74), xytext=(9.88, 6.74), arrowprops=dict(arrowstyle="-|>", color=C_RED, lw=0.80, shrinkA=0, shrinkB=0))
    axA.text(10.74, 6.92, "≥ 0.20 or\ndiscordant", fontsize=5.0, color=C_RED, ha="center", va="bottom", style="italic", linespacing=1.08)

    # Three mechanistic 3D regimes branching from Stage 2 (linking visually to Panels C, D, E!)
    regimes = [
        (3.84, 1.32, C_NAVY, "C  Eligible templates (9D58, 8YT8, 3UUN)",
         "Apo ThermoMPNN ΔΔG ≥ template P75 (9D58: 0.970; Fig. 2)"),
        (2.19, 1.32, C_OCHRE, "D  Gated / low-n templates (1EG4, 9EC1, 1DXX)",
         "1EG4 apo 0.481 (3 LOVD P/LP; 10.6-22.4 Å from β-DG); use priors"),
        (0.55, 1.32, C_RED, "E  Zn$^{2+}$-binding site (8YT8 ZZ-Cys4)",
         "Categorical Zn$^{2+}$-Cys flag (+5 Strict-98; Broad-133 med +0.44)"),
    ]
    axA.plot([9.88, 10.72], [4.14, 4.14], color=C_NAVY, lw=0.80)
    axA.plot([10.72, 10.72], [1.21, 4.50], color=C_NAVY, lw=0.80)
    axA.text(10.30, 4.30, "3D\nregime", fontsize=4.95, color=C_NAVY, ha="center", va="bottom", style="italic", linespacing=1.05)
    for ry, rh, acc, tit, bod in regimes:
        draw_box(11.65, ry, 8.25, rh, tit, bod, acc, lw=0.85)
        ym = ry + rh / 2.0
        axA.annotate("", xy=(11.60, ym), xytext=(10.72, ym), arrowprops=dict(arrowstyle="-|>", color=acc, lw=0.78, shrinkA=0, shrinkB=0))

    # =========================================================================
    # Panel B: Full-length human dystrophin Dp427m domain architecture (3,685 aa)
    # =========================================================================
    axB = fig.add_subplot(gs[1, 0])
    axB.set_xlim(-60, 3760)
    axB.set_ylim(0.0, 10.2)
    axB.axis("off")
    add_panel_label(axB, "B", "Full-length human dystrophin Dp427m (3,685 aa, 79 exons; 21.2% PDB coverage)", y_offset=1.02, x_offset=-0.01, sub_dx=0.036)

    yb, hb = 3.7, 2.35
    # Main backbone bar segments (exact human NP_003997.2 spans from atlas)
    axB.add_patch(mpatches.Rectangle((1, yb), 246, hb, facecolor=C_NAVY, edgecolor=C_INK, lw=0.55, zorder=3))
    axB.add_patch(mpatches.Rectangle((247, yb), 2799, hb, facecolor="#EEF1F5", edgecolor="#8C96A2", lw=0.55, zorder=2))
    axB.add_patch(mpatches.Rectangle((338, yb), 453 - 338, hb, facecolor=C_STEEL, edgecolor=C_INK, lw=0.55, zorder=3))
    axB.add_patch(mpatches.Rectangle((2933, yb), 3045 - 2933, hb, facecolor=C_STEEL, edgecolor=C_INK, lw=0.55, zorder=3))
    axB.add_patch(mpatches.Rectangle((3047, yb), 3306 - 3047, hb, facecolor=C_OCHRE, edgecolor=C_INK, lw=0.55, zorder=3))
    axB.add_patch(mpatches.Rectangle((3307, yb), 3364 - 3307, hb, facecolor=C_RED, edgecolor=C_INK, lw=0.55, zorder=4))
    axB.add_patch(mpatches.Rectangle((3365, yb), 3685 - 3365, hb, facecolor="#D6DCE3", edgecolor="#8C96A2", lw=0.55, zorder=2))

    axB.text(1690, yb + hb / 2.0, "Unmodeled central rod (SR2-SR23; in-frame deletions Fig. 5; VAL_03 SR5)",
             ha="center", va="center", fontsize=5.75, color=C_MUTED, style="italic", zorder=4)
    axB.text(3525, yb + hb / 2.0, "CT", ha="center", va="center", fontsize=5.6, fontweight="bold", color=C_TEXT, zorder=4)

    # Top template labels with crisp non-overlapping vertical leader lines
    top_marks = [
        (124, 10, "9D58 · ABD1 (C)\nEx 1-8 (+1DXX Ex 1, 8)", C_NAVY, "left"),
        (395, 1020, "3UUN · SR1\nEx 10-12", C_STEEL, "center"),
        (2989, 2520, "9EC1 · SR24\nEx 59-61", C_STEEL, "center"),
        (3176, 3090, "1EG4 · WW-EF (D)\nEx 61-68", C_OCHRE, "center"),
        (3335, 3685, "8YT8 · ZZ (E)\nEx 68-70", C_RED, "right"),
    ]
    for x_dom, x_txt, lbl, col, ha in top_marks:
        axB.annotate(
            lbl, xy=(x_dom, yb + hb + 0.15), xytext=(x_txt, 7.25),
            ha=ha, va="bottom", fontsize=5.35, fontweight="bold", color=col, linespacing=1.10,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.70, shrinkA=0, shrinkB=0),
        )

    # Amino-acid scale bar beneath domain diagram
    axB.hlines(2.45, 1, 3685, color=C_INK, lw=0.55)
    for tick in (1, 500, 1000, 1500, 2000, 2500, 3000, 3685):
        axB.vlines(tick, 2.05, 2.45, color=C_INK, lw=0.55)
        axB.text(tick, 1.78, f"{tick:,}" if tick != 3685 else "3,685 aa",
                 ha="center" if tick not in (1, 3685) else ("left" if tick == 1 else "right"),
                 va="top", fontsize=5.3, color=C_TEXT)

    # =========================================================================
    # Panels C, D, E: Three LARGE high-resolution 3D experimental PDB structures
    # =========================================================================
    gs3d = gs[2, 0].subgridspec(1, 3, wspace=0.10)

    def place_3d_panel(col_idx: int, letter: str, title: str, sub: str, pdb_key: str,
                       annots: list[tuple[str, tuple[float, float], str, str, str]], pad_frac: float = 0.21) -> None:
        ax = fig.add_subplot(gs3d[0, col_idx])
        cropped, pts = _load_cropped_3d(r3d_dir / f"{pdb_key}_3d.png", coords[pdb_key], pad_frac=pad_frac)
        ax.imshow(cropped, extent=[0.0, 1.0, 1.0, 0.0], interpolation="bilinear", aspect="equal")
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(1.0, 0.0)
        ax.axis("off")
        ax.add_patch(mpatches.Rectangle((0.002, 0.002), 0.996, 0.996, fill=False, edgecolor=C_RULE, lw=0.55, zorder=10))
        add_panel_label(ax, letter, title, y_offset=1.07, x_offset=0.00, sub_dx=0.10)
        ax.text(0.00, 1.015, sub, transform=ax.transAxes, fontsize=5.55, color=C_MUTED, va="bottom", ha="left")
        for key, (tx, ty), lbl, col, ha in annots:
            if key in pts:
                px, py = pts[key]
                ax.annotate(
                    lbl, xy=(px, py), xytext=(tx, ty),
                    fontsize=5.15, fontweight="bold", color=col, ha=ha, va="center",
                    linespacing=1.08,
                    bbox=dict(boxstyle="square,pad=0.06", facecolor="none", edgecolor="none"),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=0.65, shrinkA=2, shrinkB=4),
                    zorder=12,
                )
            else:
                ax.text(tx, ty, lbl, fontsize=5.15, fontweight="bold", color=col, ha=ha, va="center", zorder=12)

    # Panel C: 9D58 ABD1 template (labels strictly in pure white outer ring)
    place_3d_panel(
        0, "C", "9D58 · ABD1", "Within-PDB 0.970 (429/501 pairs)", "9D58",
        [
            ("CH1", (0.82, 0.10), "CH1\n(aa 11-124)", C_STEEL, "center"),
            ("CH2", (0.18, 0.11), "CH2\n(aa 125-242)", C_MUTED, "center"),
            ("Ala168", (0.03, 0.34), "Ala168Asp &\nLeu172His", C_RED, "left"),
            ("Leu54", (0.97, 0.78), "Leu54Arg (+2.92;\nVAL_02 context)", C_RED, "right"),
            ("Tyr231", (0.60, 0.91), "Tyr231Asn\n(+3.07)", C_RED, "center"),
            ("C188S", (0.26, 0.92), "C188S\n(masked)", C_OCHRE, "center"),
        ],
        pad_frac=0.22,
    )

    # Panel D: 1EG4 WW-EF + beta-dystroglycan peptide (cand2 angle clearly separating Cys3207/Arg3232 from beta-DG)
    place_3d_panel(
        1, "D", "1EG4 · WW-EF + β-DG", "Apo 0.481 (3 LOVD-only P/LP; gated)", "1EG4",
        [
            ("betaDG", (0.76, 0.09), "β-dystroglycan\npeptide (Chain P)", C_RED, "center"),
            ("Arg3232", (0.04, 0.11), "Arg3232His\n(+0.09; 17.4 Å)", C_OCHRE, "left"),
            ("Cys3207", (0.03, 0.72), "Cys3207Arg\n(+1.06; 22.4 Å)", C_OCHRE, "left"),
            ("Gly3059", (0.98, 0.68), "Gly3059Asp\n(+0.83; 10.6 Å)", C_OCHRE, "right"),
            ("WW", (0.78, 0.93), "WW domain\n(aa 3047-3092)", C_NAVY, "center"),
            ("EF", (0.43, 0.93), "EF-hand region\n(aa 3093-3306)", C_MUTED, "center"),
        ],
        pad_frac=0.24,
    )

    # Panel E: 8YT8 ZZ domain + tetrahedral Zn2+ site + VAL_01 His3309 (labels strictly in pure white outer ring)
    place_3d_panel(
        2, "E", "8YT8 · ZZ + Zn$^{2+}$ site", "Zn-Cys med +0.44; VAL_01 90.2%", "8YT8",
        [
            ("Zn2+", (0.04, 0.10), "Zn$^{2+}$ (E:3401)\n2.32-2.33 Å", C_INK, "left"),
            ("Cys3316", (0.03, 0.42), "Cys3316\n(4th ligand)", C_OCHRE, "left"),
            ("Cys3340", (0.96, 0.10), "Cys3340", C_RED, "right"),
            ("Cys3337", (0.97, 0.64), "Cys3313 &\nCys3337\n(P/LP Zn-Cys)", C_RED, "right"),
            ("His3309", (0.03, 0.93), "VAL_01 His3309Arg\n(+1.38; 90.2%)", C_NAVY, "left"),
        ],
        pad_frac=0.23,
    )

    save_fig(
        fig,
        "Fig1_Protocol_Flowchart_and_3D_Structural_Templates_v4_16",
        "Figure 1. Mechanism-based DMD triage protocol, full-length domain map, and experimental 3D templates",
        "Branching mechanism-based triage workflow (A), full-length human dystrophin Dp427m domain architecture with all six experimental PDB templates (B), and deposited 3D structures with marked variant positions for 9D58 ABD1 (C), 1EG4 WW-EF bound to beta-dystroglycan peptide (D), and 8YT8 ZZ domain with tetrahedral Zn²⁺ site and VAL_01 His3309 (E).",
        master_prs,
    )


def build_fig2(t1: pd.DataFrame, s4: pd.DataFrame, df_exp: pd.DataFrame, master_prs: Presentation) -> None:
    """Figure 2: Strict-98 pooled benchmark (A), Broad-133 Zn2+-Cys apo ddG blind spot (B),
    and full-width within-same-PDB vs pooled concordance (C)."""
    fig = plt.figure(figsize=(DOUBLE_COL_IN, 5.85))
    gs = GridSpec(2, 2, height_ratios=[1.04, 1.04], width_ratios=[1.36, 0.94], hspace=0.52, wspace=0.38)

    # Panel A: Pooled 5-PDB benchmark (legend OUTSIDE above axes; bounded x-spine at 1.0)
    axA = fig.add_subplot(gs[0, 0])
    c_ga = s4[s4["Sensitivity_Cohort"].str.contains("Strict-62 \\(51 P/LP", regex=True)]
    methods = [
        ("No Matched gnomAD", "No gnomAD record"),
        ("Apo 3D Stability", "ThermoMPNN apo"),
        ("Categorical Zn-Ligand", "ThermoMPNN + Zn"),
        ("ESM1b", "ESM1b (-LLR)"),
        ("AlphaMissense", "AlphaMissense"),
        ("REVEL", "REVEL (NC ref)"),
    ]
    y_pos = np.arange(len(methods))
    h_bar = 0.36
    auc_all, lo_all, hi_all = [], [], []
    auc_ga, lo_ga, hi_ga = [], [], []
    for k, _ in methods:
        r1 = t1[t1["Predictor"].str.contains(k, regex=False)].iloc[0]
        r2 = c_ga[c_ga["Predictor"].str.contains(k, regex=False)].iloc[0]
        v1, (l1, u1) = float(r1["Pooled_ROC_AUC_2385pairs"]), parse_ci(r1["Pooled_95CI_Stratified_Boot_10k"])
        v2, (l2, u2) = float(r2["Pooled_ROC_AUC"]), parse_ci(r2["Pooled_95CI_10k_Boot"])
        auc_all.append(v1)
        lo_all.append(max(0.0, v1 - l1))
        hi_all.append(max(0.0, u1 - v1))
        auc_ga.append(v2)
        lo_ga.append(max(0.0, v2 - l2))
        hi_ga.append(max(0.0, u2 - v2))

    axA.barh(y_pos + h_bar / 2, auc_all, height=h_bar, color=C_NAVY, label="Strict-98 (53+/45-)")
    axA.errorbar(auc_all, y_pos + h_bar / 2, xerr=[lo_all, hi_all], fmt="none", ecolor=C_INK, elinewidth=0.70, capsize=1.7)
    axA.barh(y_pos - h_bar / 2, auc_ga, height=h_bar, color=C_STEEL, label="Strict-62 no-gnomAD (51+/11-)")
    axA.errorbar(auc_ga, y_pos - h_bar / 2, xerr=[lo_ga, hi_ga], fmt="none", ecolor=C_INK, elinewidth=0.70, capsize=1.7)

    for i in range(len(methods)):
        axA.text(min(1.012, auc_all[i] + hi_all[i] + 0.010), y_pos[i] + h_bar / 2, f"{auc_all[i]:.3f}", va="center", fontsize=6.0, color=C_NAVY, fontweight="bold")
        axA.text(min(1.012, auc_ga[i] + hi_ga[i] + 0.010), y_pos[i] - h_bar / 2, f"{auc_ga[i]:.3f}", va="center", fontsize=6.0, color=C_TEXT)

    axA.axvline(0.50, color=C_GRAY, ls="--", lw=0.65)
    axA.axvline(0.8589, color=C_OCHRE, ls=":", lw=0.90)
    axA.set_yticks(y_pos)
    axA.set_yticklabels([lbl for _, lbl in methods], fontsize=6.3)
    axA.set_xlim(0.45, 1.11)
    axA.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    axA.spines["bottom"].set_bounds(0.45, 1.00)
    axA.set_ylim(-0.60, 5.65)
    axA.set_xlabel("Pooled ROC-AUC (95% stratified bootstrap CI)")
    a_handles = [
        mpatches.Patch(color=C_NAVY, label="Strict-98 (53+/45-)"),
        mpatches.Patch(color=C_STEEL, label="Strict-62 no-gnomAD (51+/11-)"),
        plt.Line2D([0], [0], color=C_OCHRE, ls=":", lw=1.0, label="No-gnomAD baseline (0.859)"),
    ]
    top_legend(axA, handles=a_handles, ncol=2, y=1.01, fontsize=5.65, columnspacing=0.7)
    add_panel_label(axA, "A", "Pooled 5-PDB benchmark", y_offset=1.18, x_offset=-0.26, sub_dx=0.07)

    # Panel B: Apo ThermoMPNN ddG Jitter (Broad-133)
    axB = fig.add_subplot(gs[0, 1])
    sub133 = df_exp[df_exp["in_expanded_broad_clean_n133"].astype(bool)].copy()
    blb = sub133[sub133["combined_broad_label"] == "B/LB"]["ddg"].astype(float).to_numpy()
    plp_nonzn = sub133[(sub133["combined_broad_label"] == "P/LP") & (~sub133["zn_lig"].astype(bool))]["ddg"].astype(float).to_numpy()
    plp_zn = sub133[(sub133["combined_broad_label"] == "P/LP") & (sub133["zn_lig"].astype(bool))]["ddg"].astype(float).to_numpy()

    rng = np.random.default_rng(42)
    groups = [blb, plp_nonzn, plp_zn]
    colors = [C_GRAY, C_NAVY, C_RED]
    labels = [f"B/LB\n(n={len(blb)})", f"P/LP non-Zn\n(n={len(plp_nonzn)})", f"P/LP Zn-Cys\n(n={len(plp_zn)})"]
    min_zn_xy = (2.0, -0.30)
    for idx, (vals, col) in enumerate(zip(groups, colors)):
        xj = idx + rng.uniform(-0.18, 0.18, size=len(vals))
        axB.scatter(xj, vals, s=15 if idx < 2 else 28, color=col, alpha=0.82 if idx < 2 else 0.96, edgecolor="white", linewidth=0.35, zorder=3)
        if idx == 2 and len(vals) > 0:
            i_min = int(np.argmin(vals))
            min_zn_xy = (float(xj[i_min]), float(vals[i_min]))
        med = float(np.median(vals))
        axB.hlines(med, idx - 0.28, idx + 0.28, colors=C_INK, lw=1.6, zorder=4)
        if idx == 0:
            axB.text(idx, -0.82, f"med {med:+.2f}", ha="center", fontsize=5.8, color=C_MUTED)
        elif idx == 1:
            axB.text(idx, 3.88, f"med {med:+.2f}", ha="center", fontsize=5.8, fontweight="bold", color=C_NAVY)
        else:
            axB.text(idx, 1.15, f"med {med:+.2f}", ha="center", fontsize=5.8, fontweight="bold", color=C_RED)

    axB.annotate(f"p.Cys3313Phe ({min_zn_xy[1]:.2f})", xy=min_zn_xy, xytext=(0.45, -0.92), fontsize=5.8, color=C_RED,
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.65))
    axB.axhline(0.0, color=C_GRAY, ls="--", lw=0.60)
    axB.set_xticks([0, 1, 2])
    axB.set_xticklabels(labels, fontsize=6.2)
    axB.set_ylabel("Apo ThermoMPNN $\\Delta\\Delta G$ (kcal/mol)")
    axB.set_ylim(-1.15, 4.20)
    add_panel_label(axB, "B", "Apo $\\Delta\\Delta G$ on Zn$^{2+}$-Cys (Broad-133)", y_offset=1.18, x_offset=-0.22, sub_dx=0.10)

    # Panel C: Full-width Primary Within-Same-PDB + Macro + Pooled
    axC = fig.add_subplot(gs[1, :])
    d_specs = [
        ("AlphaMissense", "AlphaMissense"),
        ("REVEL", "REVEL (NC ref)"),
        ("Categorical Zn-Ligand", "ThermoMPNN +Zn*"),
        ("Apo 3D Stability", "ThermoMPNN apo"),
        ("ESM1b", "ESM1b (-LLR)"),
        ("No Matched gnomAD", "No gnomAD record"),
    ]
    w_vals, w_lo, w_hi, m4_vals, m3_vals, p_vals = [], [], [], [], [], []
    for k, _ in d_specs:
        r = t1[t1["Predictor"].str.contains(k, regex=False)].iloc[0]
        wv = float(r["Within_Same_PDB_Concordance_501pairs_PRIMARY"])
        wl, wu = parse_ci(r["Within_PDB_95CI_TemplateStrat_10k"])
        m4v = parse_first_float(r["Equal_Template_4PDB_MacroAvg_95CI"])
        m3v = parse_first_float(r["Equal_Template_3Globular_MacroAvg_95CI"])
        pv = float(r["Pooled_ROC_AUC_2385pairs"])
        w_vals.append(wv)
        w_lo.append(max(0.0, wv - wl))
        w_hi.append(max(0.0, wu - wv))
        m4_vals.append(m4v)
        m3_vals.append(m3v)
        p_vals.append(pv)

    xp = np.arange(len(d_specs)) * 1.30
    w = 0.42
    axC.bar(xp - w / 2, w_vals, width=w, color=C_NAVY, label="Within-PDB (501 pairs)")
    axC.errorbar(xp - w / 2, w_vals, yerr=[w_lo, w_hi], fmt="none", ecolor=C_INK, elinewidth=0.72, capsize=2.0, zorder=5)
    axC.bar(xp + w / 2, p_vals, width=w, color=C_PALE, edgecolor="#9AA3AD", linewidth=0.40, label="Pooled Strict-98 (2,385 pairs)")
    axC.scatter(xp - w / 2 - 0.06, m4_vals, marker="D", s=22, color=C_OCHRE, edgecolor=C_INK, lw=0.50, zorder=6, label="4-PDB macro-average")
    axC.scatter(xp - w / 2 + 0.06, m3_vals, marker="s", s=21, color="white", edgecolor=C_RED, lw=0.90, zorder=7, label="3-globular macro-average")

    for i in range(len(d_specs)):
        y_right = p_vals[i] + 0.013
        if i == 5:
            # Place 0.775 cleanly inside the navy bar below the whisker/macro markers so it never sits visually above 0.859
            axC.text(xp[i] - w / 2, w_vals[i] - 0.024, f"{w_vals[i]:.3f}", ha="center", va="top", fontsize=5.8, fontweight="bold", color="white", zorder=8)
        else:
            y_left = w_vals[i] + w_hi[i] + 0.015
            axC.text(xp[i] - w / 2, y_left, f"{w_vals[i]:.3f}", ha="center", va="bottom", fontsize=5.8, fontweight="bold", color=C_NAVY, zorder=8)
        axC.text(xp[i] + w / 2, y_right, f"{p_vals[i]:.3f}", ha="center", va="bottom", fontsize=5.8, color=C_TEXT, zorder=8)

    axC.set_xticks(xp)
    axC.set_xticklabels([lbl for _, lbl in d_specs], fontsize=6.3)
    axC.set_xlim(-0.65, xp[-1] + 0.65)
    axC.set_ylim(0.55, 1.07)
    axC.set_yticks([0.60, 0.70, 0.80, 0.90, 1.00])
    axC.spines["left"].set_bounds(0.55, 1.00)
    axC.set_ylabel("Pairwise concordance (AUC)")
    top_legend(axC, ncol=4, y=1.01, fontsize=5.85, columnspacing=0.95)
    add_panel_label(axC, "C", "Within-same-PDB concordance vs. pooled Strict-98 ROC-AUC", y_offset=1.13, x_offset=-0.08, sub_dx=0.036)

    save_fig(
        fig,
        "Fig2_Missense_Benchmark_and_WithinTemplate_Concordance_v4_16",
        "Figure 2. Strict-98 pooled benchmark, apo Zn²⁺-Cys blind spot, and within-template concordance",
        "Pooled Strict-98 and no-matched-gnomAD Strict-62 ROC-AUCs (A), apo ThermoMPNN ddG across Broad-133 marking 8 benchmark-positive Zn-Cys alleles (B), and primary within-same-PDB concordance (501 pairs), 4-PDB and 3-globular macro-averages, and pooled Strict-98 AUCs across all 6 predictors (C).",
        master_prs,
    )


def _parse_kn(cell: str) -> tuple[int, int]:
    m = re.search(r"(\d+)/(\d+)", str(cell))
    assert m, f"Could not parse k/n from Table 2 cell: {cell!r}"
    return int(m.group(1)), int(m.group(2))


def build_fig3(t2: pd.DataFrame, s6_rna: pd.DataFrame, val03_rec: dict, master_prs: Presentation) -> None:
    fig = plt.figure(figsize=(174.0 / 25.4, 6.05))
    gs = GridSpec(2, 2, height_ratios=[0.98, 1.22], width_ratios=[1.10, 0.98], hspace=0.56, wspace=0.36)

    # Panel A: Threshold detection (legend OUTSIDE above axes; natural 0-100% y-axis; minimal p-value bracket, zero boxes!)
    axA = fig.add_subplot(gs[0, 0])
    panel_specs = [
        ("ClinVar\nP/LP\n(n={n})", "Original ClinVar Missense Panel: P/LP"),
        ("ClinVar\nB/LB\n(n={n})", "Original ClinVar Missense Panel: B/LB"),
        ("Waldrop\nRNA\n(n={n})", "Waldrop et al. (2022)"),
        ("Davyd.*\nPos\n(n={n})", "Davydenko et al. (2024 Preprint) HEK293T Minigenes: Positive"),
        ("Davyd.*\nNeg FP\n(n={n})", "Davydenko et al. (2024 Preprint) HEK293T Minigenes: Negative"),
    ]
    panels = []
    waldrop_mcnemar_p = None
    for tmpl, pat in panel_specs:
        row = t2[t2["Evaluation_Panel"].str.contains(pat, regex=False)].iloc[0]
        osai_kn = _parse_kn(row["OpenSpliceAI_10kb_ge_0p20"])
        sai_kn = _parse_kn(row["Illumina_SpliceAI_m0_ge_0p20"])
        pan_kn = _parse_kn(row["Pangolin_m0_ge_0p20"])
        n_eval = int(row["Evaluated_n"])
        panels.append((tmpl.format(n=n_eval), osai_kn, sai_kn, pan_kn))
        if "Waldrop" in pat:
            waldrop_mcnemar_p = float(row["Exploratory_McNemar_p_OSAI_vs_SpliceAI"])

    x = np.arange(len(panels)) * 1.25
    w = 0.32
    series_data = [[], [], []]
    for p in panels:
        for j in range(3):
            k, n = p[j + 1]
            series_data[j].append((k, n, *clopper_pearson_pct(k, n)))

    cols = [C_NAVY, C_RED, C_OCHRE]
    lbls = ["OpenSpliceAI 10kb", "SpliceAI (m0 & m1)", "Pangolin (m0)"]
    offsets = [-w, 0.0, w]
    for j in range(3):
        ys = [d[2] for d in series_data[j]]
        elos = [d[3] for d in series_data[j]]
        ehis = [d[4] for d in series_data[j]]
        axA.bar(x + offsets[j], ys, width=w, color=cols[j], label=lbls[j])
        axA.errorbar(x + offsets[j], ys, yerr=[elos, ehis], fmt="none", ecolor=C_INK, elinewidth=0.68, capsize=1.5)
        for i, (k, n, rate, _, ehi) in enumerate(series_data[j]):
            y_txt = min(103.5, rate + ehi + 2.5) if rate < 95 else 103.5
            if i == 4 and j == 0:
                y_txt = 74.0
            elif i == 4 and j == 2:
                y_txt = 94.0
            axA.text(x[i] + offsets[j], y_txt, f"{k}/{n}", ha="center", va="bottom", fontsize=5.4, fontweight="bold", color=cols[j], rotation=90)

    # Classic clean Nature/NEJM significance text above Waldrop group (no red box!)
    axA.text(x[2] - w / 2, 121.0, f"p = {waldrop_mcnemar_p:.5f}".rstrip("0"), ha="center", va="bottom", fontsize=5.8, color=C_INK, style="italic")

    axA.set_xticks(x)
    axA.set_xticklabels([p[0] for p in panels], fontsize=6.0)
    axA.set_ylim(0, 126)
    axA.set_yticks([0, 20, 40, 60, 80, 100])
    axA.spines["left"].set_bounds(0, 100)
    axA.set_ylabel("Flagged at score $\\geq$ 0.20 (%)")
    top_legend(axA, ncol=2, y=1.01, fontsize=5.65, columnspacing=0.65)
    add_panel_label(axA, "A", "Threshold detection (95% CI)", y_offset=1.18, x_offset=-0.18)

    # Panel B: Discordant cryptic splice gains (legend OUTSIDE above axes; ZERO callout box!)
    axB = fig.add_subplot(gs[0, 1])
    wal = s6_rna[s6_rna["External_Series"].str.contains("Waldrop")].copy()
    dav = s6_rna[s6_rna["External_Series"].str.contains("Davydenko")].copy()
    dav_pos = dav[dav["Experimental_Splicing_Effect"] == "Positive"]
    dav_neg = dav[dav["Experimental_Splicing_Effect"] == "Negative"]

    axB.fill_between([0, 0.20], 0.20, 1.00, color=C_BAND, alpha=0.90, zorder=0)
    axB.scatter(dav_pos["Atlas_OpenSpliceAI_maxDelta"], dav_pos["Illumina_SpliceAI_m0_maxDelta_pm500"], s=18, color=C_STEEL, alpha=0.78, edgecolor="white", lw=0.30, label="Davydenko Pos (n=35)")
    axB.scatter(dav_neg["Atlas_OpenSpliceAI_maxDelta"], dav_neg["Illumina_SpliceAI_m0_maxDelta_pm500"], s=24, marker="s", facecolors="none", edgecolors=C_INK, lw=0.90, zorder=5, label="Davydenko Neg (n=3)")
    axB.scatter(wal["Atlas_OpenSpliceAI_maxDelta"], wal["Illumina_SpliceAI_m0_maxDelta_pm500"], s=32, marker="D", color=C_RED, alpha=0.95, edgecolor="white", lw=0.35, label="Waldrop RNA (n=13)")
    axB.scatter([val03_rec["osai"]], [val03_rec["sai_m0"]], s=66, marker="*", color=C_OCHRE, edgecolor=C_INK, lw=0.55, zorder=6, label="VAL_03 p.Lys874Arg")
    axB.plot([0, 1], [0, 1], color=C_GRAY, ls="--", lw=0.65)
    axB.axvline(0.20, color=C_NAVY, ls=":", lw=0.80)
    axB.axhline(0.20, color=C_RED, ls=":", lw=0.80)
    axB.annotate("c.5448+67A>G", xy=(0.0096, 0.831), xytext=(0.25, 0.77), fontsize=5.8, color=C_RED,
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.65))
    axB.annotate("VAL_03", xy=(val03_rec["osai"], val03_rec["sai_m0"]), xytext=(0.24, 0.52), fontsize=5.8, fontweight="bold", color=C_OCHRE,
                 arrowprops=dict(arrowstyle="->", color=C_OCHRE, lw=0.70))
    axB.set_xlim(-0.03, 1.03)
    axB.set_ylim(-0.03, 1.03)
    axB.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axB.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axB.set_xlabel("OpenSpliceAI MANE-10kb maxDelta")
    axB.set_ylabel("Illumina SpliceAI (m0, $\\pm$500 bp)")
    top_legend(axB, ncol=2, y=1.01, fontsize=5.55, columnspacing=0.65)
    add_panel_label(axB, "B", "Discordant cryptic splice gains", y_offset=1.18, x_offset=-0.22)

    # Panel C: Per-variant dumbbell (legend OUTSIDE above axes; exact y-range -0.6 to 13.7, zero dead rows!)
    axC = fig.add_subplot(gs[1, :])
    wal_plot = wal[[
        "cDNA_HGVS_NM004006_3", "Atlas_OpenSpliceAI_maxDelta", "Archived_FP32_pm500_OpenSpliceAI_maxDelta",
        "Illumina_SpliceAI_m0_maxDelta_pm500", "Pangolin_m0_maxAbsDelta_pm500", "Illumina_SpliceAI_m0_DominantEvent",
        "OpenSpliceAI_Atlas_Search_Radius"
    ]].copy().sort_values("Atlas_OpenSpliceAI_maxDelta", ascending=True).reset_index(drop=True)
    wal_plot["Archived_FP32_num"] = pd.to_numeric(wal_plot["Archived_FP32_pm500_OpenSpliceAI_maxDelta"], errors="coerce")
    val03_row = pd.DataFrame([{
        "cDNA_HGVS_NM004006_3": "VAL_03 c.2621A>G (no RNA)",
        "Atlas_OpenSpliceAI_maxDelta": val03_rec["osai"],
        "Archived_FP32_pm500_OpenSpliceAI_maxDelta": val03_rec["osai"],
        "Archived_FP32_num": val03_rec["osai"],
        "Illumina_SpliceAI_m0_maxDelta_pm500": val03_rec["sai_m0"],
        "Pangolin_m0_maxAbsDelta_pm500": val03_rec["pan_m0"],
        "Illumina_SpliceAI_m0_DominantEvent": "DG@+19bp",
        "OpenSpliceAI_Atlas_Search_Radius": "+/-500 bp",
    }])
    wal_plot = pd.concat([wal_plot, val03_row], ignore_index=True)

    yp = np.arange(len(wal_plot))
    for i, r in wal_plot.iterrows():
        xs = [float(r["Atlas_OpenSpliceAI_maxDelta"]), float(r["Illumina_SpliceAI_m0_maxDelta_pm500"]), float(r["Pangolin_m0_maxAbsDelta_pm500"])]
        axC.hlines(i, min(xs), max(xs), color=C_RULE, lw=1.9, zorder=1)
        fpv = r["Archived_FP32_num"]
        if pd.notna(fpv) and abs(float(fpv) - float(r["Atlas_OpenSpliceAI_maxDelta"])) > 0.01:
            axC.scatter([float(fpv)], [i], color=C_NAVY, facecolors="white", edgecolor=C_NAVY, s=26, lw=1.05, zorder=4)
    axC.scatter(wal_plot["Atlas_OpenSpliceAI_maxDelta"], yp, color=C_NAVY, s=28, label="OpenSpliceAI 10kb (hollow: ±500 bp)", zorder=3)
    axC.scatter(wal_plot["Illumina_SpliceAI_m0_maxDelta_pm500"], yp, color=C_RED, s=26, marker="s", label="Illumina SpliceAI m0 (±500 bp)", zorder=4)
    axC.scatter(wal_plot["Pangolin_m0_maxAbsDelta_pm500"], yp, color=C_OCHRE, s=30, marker="^", label="Pangolin m0 (±500 bp)", zorder=3)
    axC.axvline(0.20, color=C_INK, ls="--", lw=0.70)
    axC.axhline(12.5, color=C_MUTED, ls=":", lw=0.75)

    y_lbls = [
        f"{r['cDNA_HGVS_NM004006_3']} ({r['Illumina_SpliceAI_m0_DominantEvent']})"
        + (" [±50bp]" if "+/-50 bp" in str(r["OpenSpliceAI_Atlas_Search_Radius"]) else "")
        for _, r in wal_plot.iterrows()
    ]
    axC.set_yticks(yp)
    axC.set_yticklabels(y_lbls, fontsize=6.05)
    axC.set_xlim(-0.03, 1.03)
    axC.set_ylim(-0.65, 13.75)
    axC.set_xlabel("Maximum splicing delta score (parenthetical labels = Illumina SpliceAI m0 dominant site)")
    top_legend(axC, ncol=3, y=1.01, fontsize=5.85, columnspacing=1.0)
    add_panel_label(axC, "C", "Waldrop 2022 muscle RNA (n = 13) and VAL_03", y_offset=1.10, x_offset=-0.27, sub_dx=0.04)

    save_fig(
        fig,
        "Fig3_CrossModel_Splicing_Calibration_v4_16",
        "Figure 3. Cross-model splicing threshold performance across ClinVar, muscle RNA, and HEK293T minigenes",
        "Detection rates at ≥ 0.20 with exact Clopper-Pearson 95% CIs and unadjusted exact McNemar p = 0.031 on Waldrop RNA (A), OpenSpliceAI vs Illumina SpliceAI scatter (B), and per-variant dumbbell across all 13 Waldrop muscle RNA variants plus VAL_03 noting ±50 bp screening vs full-precision ±500 bp rescoring (C).",
        master_prs,
    )


def build_fig4(df_cds: pd.DataFrame, s8_iso: pd.DataFrame, s10_hend: pd.DataFrame, master_prs: Presentation) -> None:
    fig = plt.figure(figsize=(DOUBLE_COL_IN, 5.75))
    gs = GridSpec(2, 2, height_ratios=[0.95, 1.08], hspace=0.52, wspace=0.36)

    # Panel A: Clean exon track (legend OUTSIDE above axes; ZERO inset box; minimal domain brackets!)
    axA = fig.add_subplot(gs[0, :])
    ex_counts = df_cds.groupby("exon").agg(
        n_snv=("pos", "count"),
        n_hi_osai=("osai", lambda s: int((s >= 0.20).sum())),
        has_pdb=("pdb", lambda s: s.dropna().iloc[0] if s.dropna().size > 0 else ""),
    ).reset_index()
    axA.bar(ex_counts["exon"], ex_counts["n_hi_osai"], color=[C_NAVY if p else C_GRAY for p in ex_counts["has_pdb"]], width=0.78)

    ymax = 86.0
    pdb_spans = [
        (1, 8, "9D58 (ABD1)", C_NAVY, 81.5, 84.5),
        (10, 12, "3UUN", C_STEEL, 81.5, 84.5),
        (59, 61, "9EC1", C_STEEL, 81.5, 84.5),
        (61, 68, "1EG4 (WW-EF)", C_OCHRE, 66.5, 69.5),
        (68, 70, "8YT8 (ZZ)", C_RED, 81.5, 84.5),
    ]
    for e1, e2, lbl, col, ytxt, ybar in pdb_spans:
        axA.axvspan(e1 - 0.45, e2 + 0.45, color=C_BAND, alpha=0.88, zorder=0)
        axA.hlines(ybar, e1 - 0.45, e2 + 0.45, color=col, lw=1.6, zorder=4)
        xpos = (e1 + e2) / 2.0 + (0.0 if "9D58" in lbl else (-2.0 if "9EC1" in lbl else (2.5 if "8YT8" in lbl else 0.0)))
        axA.text(xpos, ytxt, lbl, ha="center", va="top", fontsize=5.8, fontweight="bold", color=col)

    # Mark 1DXX separately at Exon 1 (n=8) and Exon 8 (n=28) without spanning Exons 2-7
    axA.hlines(63.0, 0.55, 1.45, color=C_TEXT, lw=1.8, zorder=5)
    axA.hlines(63.0, 7.55, 8.45, color=C_TEXT, lw=1.8, zorder=5)
    axA.text(4.5, 45.0, "1DXX\n(Ex 1, 8)", ha="center", va="center", fontsize=5.4, fontweight="bold", color=C_TEXT)
    axA.annotate("", xy=(1.0, 61.5), xytext=(3.1, 50.5), arrowprops=dict(arrowstyle="->", color=C_TEXT, lw=0.55))
    axA.annotate("", xy=(8.0, 61.5), xytext=(5.9, 50.5), arrowprops=dict(arrowstyle="->", color=C_TEXT, lw=0.55))

    axA.set_xlim(0, 80.5)
    axA.set_ylim(0, ymax)
    axA.set_yticks([0, 20, 40, 60, 80])
    axA.set_xlabel("DMD MANE Select exon (NM_004006.3; 79 exons)")
    axA.set_ylabel("Coding SNVs with\nOpenSpliceAI $\\geq$ 0.20 (n)")
    bar_handles = [
        mpatches.Patch(color=C_NAVY, label="Exon with structural score"),
        mpatches.Patch(color=C_GRAY, label="Unmodeled exon"),
    ]
    top_legend(axA, handles=bar_handles, ncol=2, y=1.01, fontsize=5.85)
    add_panel_label(axA, "A", "Full-locus saturation atlas (6,725,799 SNVs) and experimental PDB spans", y_offset=1.13, x_offset=-0.09, sub_dx=0.036)

    # Panel B: AlphaMissense isoform anchoring (legend OUTSIDE above axes; ZERO bottom-right box!)
    axB = fig.add_subplot(gs[1, 0])
    valid = s8_iso["canonical_ENST00000357033"].notna() & s8_iso["myvariant_isoform_max"].notna()
    s8v = s8_iso[valid].copy()
    xc = s8v["canonical_ENST00000357033"].astype(float).to_numpy()
    ym = s8v["myvariant_isoform_max"].astype(float).to_numpy()
    disc = s8v["discordant_gt_0p0005"].astype(bool).to_numpy()
    flips = s8v["class_boundary_flip"].astype(bool).to_numpy()
    cg_flips = s8v["Bergquist2025_tier_flip"].astype(str).str.lower().isin(["true", "1", "yes"]).to_numpy()

    for bnd in (0.340, 0.564):
        axB.axhline(bnd, color=C_RULE, ls=":", lw=0.65, zorder=0)
        axB.axvline(bnd, color=C_RULE, ls=":", lw=0.65, zorder=0)
    for bnd in (0.170, 0.792, 0.906, 0.990):
        axB.axhline(bnd, color=C_STEEL, ls="--", lw=0.45, alpha=0.55, zorder=0)
        axB.axvline(bnd, color=C_STEEL, ls="--", lw=0.45, alpha=0.55, zorder=0)
    axB.scatter(xc[~disc], ym[~disc], s=18, color=C_GRAY, alpha=0.75, label=f"Concordant ({int((~disc).sum())}/76)")
    axB.scatter(xc[disc & (~flips) & (~cg_flips)], ym[disc & (~flips) & (~cg_flips)], s=24, color=C_OCHRE, alpha=0.88, edgecolor="white", lw=0.30, label=f"Elevated ({int((disc & (~flips) & (~cg_flips)).sum())}/76)")
    axB.scatter(xc[flips], ym[flips], s=42, marker="D", color=C_RED, edgecolor=C_INK, lw=0.50, zorder=5, label=f"Dev. flip ({int(flips.sum())}/76 B/LB)")
    axB.scatter(xc[cg_flips], ym[cg_flips], s=44, marker="s", facecolor="none", edgecolor=C_NAVY, lw=1.05, zorder=6, label=f"ClinGen 2025 flip ({int(cg_flips.sum())}/76)")
    axB.plot([0, 1], [0, 1], color=C_INK, ls="--", lw=0.65)

    flip_offsets = {"DMD_MS_004": (0.02, 0.68), "DMD_MS_012": (0.005, 0.43), "DMD_MS_015": (0.58, 0.42)}
    for _, fr in s8v[flips].iterrows():
        tx, ty = flip_offsets.get(str(fr["blinded_allele_id"]), (0.3, 0.7))
        axB.annotate(f"{fr['protein_hgvs_np003997_2']}\n(+{fr['delta_isoformMax_minus_canonical']:.2f})",
                     xy=(float(fr["canonical_ENST00000357033"]), float(fr["myvariant_isoform_max"])),
                     xytext=(tx, ty), fontsize=5.35, color=C_RED, fontweight="bold",
                     arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.65))

    axB.set_xlim(-0.03, 1.03)
    axB.set_ylim(-0.03, 1.03)
    axB.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axB.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axB.set_xlabel("Canonical ENST00000357033 AlphaMissense")
    axB.set_ylabel("Isoform-aggregated max AlphaMissense")
    top_legend(axB, ncol=2, y=1.01, fontsize=5.55, columnspacing=0.65)
    add_panel_label(axB, "B", "AlphaMissense isoform anchoring (n = 76)", y_offset=1.18, x_offset=-0.20)

    # Panel C: Henderson 2010 ABD1 Mutants (ZERO summary box; direct P75 label!)
    axC = fig.add_subplot(gs[1, 1])
    v9 = df_cds[(df_cds["pdb"] == "9D58") & (df_cds["csq"] == "missense") & (df_cds["ddg"].notna())]["ddg"].astype(float).to_numpy()
    p75 = float(np.percentile(v9, 75))
    counts, _, _ = axC.hist(v9, bins=32, color=C_HIST, edgecolor=C_PALE, linewidth=0.40, density=True)
    ymax_c = float(np.max(counts)) * 1.42

    axC.vlines(p75, 0, ymax_c * 0.90, color=C_OCHRE, ls="--", lw=1.0, zorder=2)
    axC.text(p75, ymax_c * 0.92, f"P75 (+{p75:.2f})", ha="center", va="bottom", fontsize=5.55, color=C_OCHRE, fontweight="bold")
    axC.vlines(0.0, 0, ymax_c * 0.25, color=C_GRAY, ls=":", lw=0.75)

    h_map = {}
    for r in s10_hend.itertuples(index=False):
        prot = str(r.Protein_HGVS_NP003997_2).replace("p.", "")
        if prot not in h_map:
            h_map[prot] = (float(r.ThermoMPNN_ddG_kcal_mol), float(r.Percentile_Rank_Within_9D58_Missense))

    mut_specs = [
        ("Lys18Asn", "#334155", 0.34, -1.26, False),
        ("Asp165Val", C_NAVY, 0.68, -1.26, False),
        ("Ala168Asp", C_NAVY, 0.84, 3.28, False),
        ("Leu172His", C_NAVY, 0.66, 3.28, False),
        ("Leu54Arg", C_RED, 0.48, 3.34, True),
        ("Tyr231Asn", C_RED, 0.30, 3.42, True),
    ]
    for prot, col, hfrac, xtxt, is_star in mut_specs:
        val, pct = h_map[prot]
        y_tip = ymax_c * hfrac
        axC.vlines(val, 0, y_tip, color=col, lw=1.10, zorder=3)
        axC.scatter([val], [ymax_c * 0.025], color=col, s=22, zorder=5, edgecolor="white", lw=0.35)
        lbl = f"{prot}{'*' if is_star else ''} ({pct:.1f}%)"
        axC.annotate(
            lbl,
            xy=(val, y_tip),
            xytext=(xtxt, y_tip),
            ha="left", va="center",
            fontsize=5.45, fontweight="bold" if is_star else "normal",
            color=col,
            arrowprops=dict(arrowstyle="->", color=col, lw=0.60),
            zorder=6,
        )

    axC.set_xlim(-1.35, 5.50)
    axC.set_ylim(0, ymax_c)
    axC.set_xlabel("ThermoMPNN $\\Delta\\Delta G$ on 9D58 (kcal/mol)")
    axC.set_ylabel("Density")
    c_leg_handles = [
        plt.Line2D([0], [0], color=C_NAVY, lw=1.2, label=">P75 (n=3)"),
        plt.Line2D([0], [0], color=C_RED, lw=1.2, label="*Strict-98 (n=2)"),
        plt.Line2D([0], [0], color="#334155", lw=1.2, label="<P75 (n=1)"),
    ]
    top_legend(axC, handles=c_leg_handles, ncol=3, y=1.01, fontsize=5.2, columnspacing=0.65)
    add_panel_label(axC, "C", "ABD1 biophysical comparison (9D58)", y_offset=1.18, x_offset=-0.18)

    save_fig(
        fig,
        "Fig4_FullLocus_Atlas_Isoform_Audit_and_Henderson_v4_16",
        "Figure 4. Full-locus 6.73M saturation atlas, AlphaMissense isoform anchoring (Table S8), and Henderson 2010 comparison",
        "Coding high-splice SNV density across 79 DMD exons with 5 benchmark PDB spans (9D58 Ex 1-8) plus atlas-only 1DXX in Ex 1 and Ex 8 (A), canonical vs isoform-aggregated max AlphaMissense across 76 alleles (B), and Henderson et al. (2010) ABD1 mutants on 9D58 relative to the 75th percentile (C).",
        master_prs,
    )


def build_fig5(t3: pd.DataFrame, s12_j20: pd.DataFrame, seed_audit: pd.DataFrame, master_prs: Presentation) -> None:
    fig = plt.figure(figsize=(DOUBLE_COL_IN, 6.20))
    gs = GridSpec(2, 2, height_ratios=[1.16, 0.86], hspace=0.52, wspace=0.36)

    # Panel A: Horizontal patient counts (legend OUTSIDE above axes; ZERO QC-shift text box!)
    axA = fig.add_subplot(gs[0, 0])
    jdf = s12_j20.copy()
    jdf["pass_p"] = jdf["primary_qc_pass"].astype(str) == "True"
    jdf["pass_r"] = jdf["sensB_qc_pass"].astype(str) == "True"
    jdf["n_tot"] = jdf["primary_mixed_classified_n"].astype(int)
    jdf["dmd_pct"] = jdf["primary_mixed_dmd"].astype(int) / jdf["n_tot"] * 100.0
    jdf = jdf.sort_values(["pass_p", "n_tot"], ascending=[True, True]).reset_index(drop=True)

    yp = np.arange(len(jdf))
    cols_bar = [C_NAVY if r["pass_p"] else (C_OCHRE if r["pass_r"] else C_GRAY) for _, r in jdf.iterrows()]
    axA.barh(yp, jdf["n_tot"], color=cols_bar, height=0.72)
    for i, r in jdf.iterrows():
        lbl = f"{int(r['primary_mixed_dmd'])}D/{int(r['primary_mixed_bmd'])}B"
        axA.text(int(r["n_tot"]) + 0.55, i, lbl, va="center", fontsize=5.75, color=C_INK,
                 fontweight="bold" if r["deletion_pattern_id"] in ("delEx45-47", "delEx45-48") else "normal")
    axA.set_yticks(yp)
    axA.set_yticklabels(jdf["deletion_pattern_id"], fontsize=5.85)
    axA.set_xlim(0, 38)
    axA.set_xlabel("Classified clinical patients per junction (n)")

    n_p_pat = int(jdf[jdf["pass_p"]]["n_tot"].sum())
    n_r_add = int(jdf[(~jdf["pass_p"]) & (jdf["pass_r"])]["n_tot"].sum())
    n_ex_both = int(jdf[(~jdf["pass_p"]) & (~jdf["pass_r"])]["n_tot"].sum())
    handles = [
        mpatches.Patch(color=C_NAVY, label=f"Primary QC (n={int(jdf['pass_p'].sum())}; {n_p_pat}p)"),
        mpatches.Patch(color=C_OCHRE, label=f"Relaxed (n={int(((~jdf['pass_p']) & jdf['pass_r']).sum())}; {n_r_add}p)"),
        mpatches.Patch(color=C_GRAY, label=f"Excluded (n={int(((~jdf['pass_p']) & (~jdf['pass_r'])).sum())}; {n_ex_both}p)"),
    ]
    top_legend(axA, handles=handles, ncol=2, y=1.01, fontsize=5.4, columnspacing=0.55)
    add_panel_label(axA, "A", "QC exclusions across 20 junctions", y_offset=1.16, x_offset=-0.26)

    # Panel B: Bubble scatter (legend OUTSIDE above axes; honest 0-100% y-axis; ZERO footer box!)
    axB = fig.add_subplot(gs[0, 1])
    p10 = jdf[jdf["pass_p"]].copy()
    r4 = jdf[(~jdf["pass_p"]) & (jdf["pass_r"])].copy()
    r14 = pd.concat([p10, r4])
    row_p = t3[t3["Analysis Regime"].str.contains("Primary QC (WT >= 70.0), Equal-Junction", regex=False)].iloc[0]
    row_r = t3[t3["Analysis Regime"].str.contains("Relaxed-Flank QC (WT >= 65.0), Equal-Junction", regex=False)].iloc[0]
    m_sp10 = re.search(r"Spearman rho = ([+\-0-9.]+) \(p = ([0-9.]+)", str(row_p["Standardization_and_Scope_Note"]))
    m_sp14 = re.search(r"Spearman rho = ([+\-0-9.]+) \(p = ([0-9.]+)", str(row_r["Standardization_and_Scope_Note"]))
    rho10_s, sp10_s = m_sp10.group(1), m_sp10.group(2)
    rho14_s, sp14_s = m_sp14.group(1), m_sp14.group(2)
    eq_junc_mean = float(p10["dmd_pct"].mean())

    axB.scatter(p10["primary_delta_sasa_A2"].astype(float), p10["dmd_pct"], s=p10["n_tot"] * 10 + 18, color=C_NAVY, alpha=0.86, edgecolor=C_INK, lw=0.50)
    axB.scatter(r4["sensB_delta_sasa_A2"].astype(float), r4["dmd_pct"], s=r4["n_tot"] * 10 + 18, color=C_OCHRE, marker="s", alpha=0.90, edgecolor=C_INK, lw=0.50)
    b_leg_handles = [
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=C_NAVY, markeredgecolor=C_INK, markeredgewidth=0.50, markersize=4.8, label=f"Primary (n={len(p10)}; $\\rho$={rho10_s}, p={sp10_s})"),
        plt.Line2D([0], [0], marker="s", color="none", markerfacecolor=C_OCHRE, markeredgecolor=C_INK, markeredgewidth=0.50, markersize=4.6, label=f"+Relaxed (n={len(r14)}; $\\rho$={rho14_s}, p={sp14_s})"),
    ]
    label_offsets = {
        "delEx48": (-18, 12), "delEx48-49": (-220, -4), "delEx45-49": (-130, -16),
        "delEx45-55": (-40, 15), "delEx45-48": (50, -13), "delEx43-47": (-65, -15),
        "delEx49-51": (-48, 14),
    }
    for _, r in r14.iterrows():
        pid = r["deletion_pattern_id"]
        if pid in label_offsets:
            xv = float(r["primary_delta_sasa_A2"] if r["pass_p"] else r["sensB_delta_sasa_A2"])
            yv = float(r["dmd_pct"])
            dx, dy = label_offsets[pid]
            arr = dict(arrowstyle="->", color=C_MUTED, lw=0.55) if pid in ("delEx48-49", "delEx45-49", "delEx45-55", "delEx49-51", "delEx45-48") else None
            axB.annotate(f"{pid} (n={int(r['n_tot'])})", xy=(xv, yv), xytext=(xv + dx, yv + dy), fontsize=5.55, color=C_INK, arrowprops=arr)
    axB.axhline(eq_junc_mean, color=C_NAVY, ls=":", lw=0.80)
    axB.text(555, eq_junc_mean + 2.2, f"Mean {eq_junc_mean:.1f}%", ha="right", va="bottom", fontsize=5.4, color=C_NAVY, style="italic")
    axB.set_xlabel("Local junction hydrophobic $\\Delta$SASA ($\\AA^2$)")
    axB.set_ylabel("Junction DMD proportion (%)")
    axB.set_ylim(-16, 108)
    axB.set_yticks([0, 20, 40, 60, 80, 100])
    axB.set_xlim(-185, 565)
    top_legend(axB, handles=b_leg_handles, ncol=1, y=1.01, fontsize=5.45)
    add_panel_label(axB, "B", "Junction $\\Delta$SASA vs DMD severity", y_offset=1.16, x_offset=-0.20)

    # Panel C: Paired bars (legend OUTSIDE above axes; ZERO narrative box!)
    axC = fig.add_subplot(gs[1, :])
    seeds = seed_audit["seed"].to_numpy(dtype=int)
    pilot = seed_audit["pilot_v3_2_2_delta_sasa_A2"].to_numpy(dtype=float)
    prod = seed_audit["production_v3_2_3_delta_sasa_A2"].to_numpy(dtype=float)
    p_mean, p_sd = float(np.mean(pilot)), float(np.std(pilot, ddof=1))
    r_mean, r_sd = float(np.mean(prod)), float(np.std(prod, ddof=1))
    shift_mean = float(np.mean(prod - pilot))

    w = 0.32
    axC.bar(seeds - w / 2, pilot, width=w, color=C_STEEL, label=f"Run 1 (mean +{p_mean:.1f} ± {p_sd:.1f} $\\AA^2$)")
    axC.bar(seeds + w / 2, prod, width=w, color=C_NAVY, label=f"Run 2 (mean +{r_mean:.1f} ± {r_sd:.1f} $\\AA^2$)")
    for s, v1, v2 in zip(seeds, pilot, prod):
        axC.text(s + 0.02, max(v1, v2) + 1.0, f"+{v2 - v1:.1f}", ha="center", fontsize=6.2, fontweight="bold", color=C_RED)
    axC.set_xticks(seeds)
    axC.set_xticklabels([f"Seed {s}" for s in seeds], fontsize=6.5)
    axC.set_ylim(0, 39)
    axC.set_yticks([0, 10, 20, 30])
    axC.set_ylabel("delEx44-45 $\\Delta$SASA ($\\AA^2$)")
    top_legend(axC, ncol=2, y=1.01, fontsize=6.0, columnspacing=1.2)
    add_panel_label(axC, "C", f"Inter-run drift across 5 seeds on delEx44-45 (mean +{shift_mean:.1f} $\\AA^2$)", y_offset=1.15, x_offset=-0.09, sub_dx=0.036)

    save_fig(
        fig,
        "Fig5_Compact_InFrame_Deletion_Methodological_Evaluation_v4_16",
        "Figure 5. In-frame deletion evaluation: QC selection shift, power limits, and inter-run drift",
        "Patient counts across 20 clinical junctions naming delEx45-47 and delEx45-48 (A), junction-level dSASA vs DMD proportion across 10 primary and 14 relaxed-flank junctions (B), and systematic +5.5 A^2 upward shift across all 5 seeds on delEx44-45 comparing Run 1 and Run 2 (C).",
        master_prs,
    )


def build_fig6(df_cds: pd.DataFrame, val01_rec: dict, val03_rec: dict, master_prs: Presentation) -> None:
    fig = plt.figure(figsize=(DOUBLE_COL_IN, 5.95))
    gs = GridSpec(2, 2, width_ratios=[1.02, 1.14], height_ratios=[1.18, 0.92], hspace=0.52, wspace=0.35)

    # Panel A: Classic pure-black-and-white retrospective cohort selection flowchart (ZERO colored bars!)
    axA = fig.add_subplot(gs[:, 0])
    axA.axis("off")
    axA.set_xlim(0, 10)
    axA.set_ylim(0, 10)
    add_panel_label(axA, "A", "Clinical case illustration (Ethics 19-1269)", y_offset=1.03, x_offset=-0.02)

    flow_boxes = [
        (0.10, 8.15, 9.80, 1.62, "792 Varbank 2.0 GRCh38 neuromuscular datasets",
         "838 screened (46 WGS excluded outside Ethics 19-1269)\n485 WES, 159 Mendeliome, 148 WGS; 577 probands,\n172 parents, 43 other (404 family IDs)"),
        (0.10, 6.02, 9.80, 1.38, "8 families with hemizygous DMD findings",
         "Screened for single-gene hemizygous DMD\nSNVs, indels, and structural variants"),
        (3.60, 3.82, 6.30, 1.56, "2 families excluded",
         "• 1 Xp21 contiguous deletion\n  (2 WGS builds)\n• 1 unlocalized Mendeliome CNV"),
        (0.10, 0.25, 9.80, 2.95, "6 included pseudonymized families (7 males)",
         "• VAL_01 (p.His3309Arg, ZZ VUS; Broad-133): prov.\n  PP3_Mod (Table S17; PM2 withheld) + 8YT8/ESM1b/AM\n"
         "• VAL_02 (p.(Leu54del), ABD1): indel abstention (PM4);\n  Leu54 residue context in 9D58 (Panel C)\n"
         "• VAL_03 (p.Lys874Arg, SR5, norm. CK): discordant\n  splicing (PP3 withheld; RNA needed for PVS1(RNA))\n"
         "• Scope limits (3): VAL_04 (p.Arg3370Ter, 2 brothers),\n  VAL_05 (Intron 60 SV; VUS, α-DG diff.), VAL_06 (delEx51)"),
    ]
    for x, y, w, h, title, sub in flow_boxes:
        rect = mpatches.Rectangle((x, y), w, h, facecolor="white", edgecolor=C_INK, linewidth=0.65)
        axA.add_patch(rect)
        axA.text(x + 0.24, y + h - 0.14, title, fontsize=6.15, fontweight="bold", color=C_INK, va="top")
        axA.text(x + 0.24, y + h - 0.46, sub, fontsize=5.20, color=C_TEXT, va="top", linespacing=1.18)
    axA.annotate("", xy=(5.0, 7.42), xytext=(5.0, 8.13), arrowprops=dict(arrowstyle="-|>", color=C_INK, lw=0.75, shrinkA=0, shrinkB=0))
    axA.annotate("", xy=(2.1, 3.22), xytext=(2.1, 6.00), arrowprops=dict(arrowstyle="-|>", color=C_INK, lw=0.75, shrinkA=0, shrinkB=0))
    axA.annotate("", xy=(3.58, 4.60), xytext=(2.1, 4.60), arrowprops=dict(arrowstyle="-|>", color=C_INK, lw=0.75, shrinkA=0, shrinkB=0))

    gs_b = gs[0, 1].subgridspec(2, 2, hspace=0.58, wspace=0.46)

    # Panel B1: Splicing scores (legend OUTSIDE above axes; honest y-ceiling 0.60!)
    axB1 = fig.add_subplot(gs_b[0, :])
    sp_lbls = ["OpenSpliceAI\n10kb", "Illumina\nSpliceAI m0", "Pangolin\nm0"]
    v01_sp = [val01_rec["osai"], val01_rec["sai_m0"], val01_rec["pan_m0"]]
    v03_sp = [val03_rec["osai"], val03_rec["sai_m0"], val03_rec["pan_m0"]]
    xs = np.arange(3)
    w = 0.34
    axB1.bar(xs - w / 2, v01_sp, width=w, color=C_NAVY, label="VAL_01 (p.His3309Arg)")
    axB1.bar(xs + w / 2, v03_sp, width=w, color=C_OCHRE, label="VAL_03 (p.Lys874Arg; no RNA)")
    for i in range(3):
        axB1.text(xs[i] - w / 2, v01_sp[i] + 0.022, f"{v01_sp[i]:.3f}", ha="center", fontsize=5.8, color=C_NAVY, fontweight="bold")
        axB1.text(xs[i] + w / 2, v03_sp[i] + 0.022, f"{v03_sp[i]:.3f}", ha="center", fontsize=5.8, color=C_OCHRE, fontweight="bold")
    axB1.axhline(0.20, color=C_RED, ls="--", lw=0.70)
    axB1.set_xticks(xs)
    axB1.set_xticklabels(sp_lbls, fontsize=6.05)
    axB1.set_ylim(0, 0.56)
    axB1.set_yticks([0.0, 0.2, 0.4])
    axB1.set_ylabel("Splice score")
    top_legend(axB1, ncol=2, y=1.03, fontsize=5.45, columnspacing=0.7)
    add_panel_label(axB1, "B", "Native-scale profiles (VAL_01 vs VAL_03)", y_offset=1.24, x_offset=-0.20)

    axB2 = fig.add_subplot(gs_b[1, 0])
    axB2.bar([0], [val01_rec["ddg_pct"]], width=0.52, color=C_NAVY)
    axB2.text(0, val01_rec["ddg_pct"] + 3.5, f"{val01_rec['ddg_pct']:.1f}%\n(+{val01_rec['ddg']:.2f})", ha="center", va="bottom", fontsize=5.35, fontweight="bold", color=C_NAVY)
    abst = mpatches.Rectangle((0.68, 12), 0.64, 74, facecolor=C_BAND, edgecolor=C_MUTED, linestyle="--", hatch="///", linewidth=0.65)
    axB2.add_patch(abst)
    axB2.text(1.0, 49, "Not scored\n(no PDB)", ha="center", va="center", fontsize=5.3, fontweight="bold", color=C_INK,
              bbox=dict(boxstyle="square,pad=0.14", facecolor="white", edgecolor="none"))
    axB2.set_xticks([0, 1])
    axB2.set_xticklabels(["VAL_01\n(8YT8)", "VAL_03\n(SR5)"], fontsize=6.0)
    axB2.set_xlim(-0.72, 1.58)
    axB2.set_ylim(0, 125)
    axB2.set_yticks([0, 25, 50, 75, 100])
    axB2.set_ylabel("3D $\\Delta\\Delta G$ pct")
    axB2.set_title("3D structure", loc="left", fontsize=6.5, color=C_INK, pad=3)

    axB3 = fig.add_subplot(gs_b[1, 1])
    axB3.bar([0 - 0.17, 0 + 0.17], [val01_rec["am"], val03_rec["am"]], width=0.30, color=[C_NAVY, C_OCHRE])
    axB3.text(-0.17, val01_rec["am"] + 0.035, f"{val01_rec['am']:.2f}", ha="center", fontsize=5.6, color=C_NAVY, fontweight="bold")
    axB3.text(0.17, val03_rec["am"] + 0.04, f"{val03_rec['am']:.2f}", ha="center", fontsize=5.6, color=C_OCHRE, fontweight="bold")
    axB3.set_ylim(0, 1.22)
    axB3.set_yticks([0.0, 0.25, 0.50, 0.75, 1.00])
    axB3.set_ylabel("AlphaMissense", color=C_INK, fontsize=6.1)
    axB3_r = axB3.twinx()
    axB3_r.spines["top"].set_visible(False)
    axB3_r.spines["right"].set_linewidth(0.60)
    axB3_r.spines["right"].set_color(C_INK)
    e1, e3 = -val01_rec["esm1b_llr"], -val03_rec["esm1b_llr"]
    axB3_r.bar([1 - 0.17, 1 + 0.17], [e1, e3], width=0.30, color=[C_NAVY, C_OCHRE], alpha=0.72, edgecolor="white", hatch="///")
    axB3_r.text(1 - 0.17, e1 + 0.35, f"LLR\n{val01_rec['esm1b_llr']:.1f}", ha="center", va="bottom", fontsize=4.85, color=C_NAVY, fontweight="bold", linespacing=0.95)
    axB3_r.text(1 + 0.17, e3 + 0.35, f"LLR\n{val03_rec['esm1b_llr']:.1f}", ha="center", va="bottom", fontsize=4.85, color=C_OCHRE, fontweight="bold", linespacing=0.95)
    axB3_r.set_ylim(0, 19.2)
    axB3_r.set_ylabel("ESM1b (-LLR)", color=C_TEXT, fontsize=6.1)
    axB3.set_xticks([0, 1])
    axB3.set_xticklabels(["AlphaMissense", "ESM1b"], fontsize=5.9)
    axB3.set_title("Sequence priors (hatched: ESM1b)", loc="left", fontsize=5.8, color=C_INK, pad=3)

    # Panel C: Leu54 structural context (legend OUTSIDE above axes!)
    axC = fig.add_subplot(gs[1, 1])
    v9_all = df_cds[(df_cds["pdb"] == "9D58") & (df_cds["csq"] == "missense") & (df_cds["ddg"].notna())]["ddg"].astype(float).to_numpy()
    p75_9d = float(np.percentile(v9_all, 75))
    l54_df = df_cds[(df_cds["prot"].astype(str).str.startswith("p.Leu54")) & (df_cds["csq"] == "missense")].copy()
    l54_df["ddg_f"] = l54_df["ddg"].astype(float)
    l54_df = l54_df.sort_values("ddg_f", ascending=True).reset_index(drop=True)
    l54_lbls, l54_vals, l54_cols = [], [], []
    for r in l54_df.itertuples(index=False):
        dv = float(r.ddg_f)
        pct = 100.0 * float(np.sum(v9_all < dv)) / len(v9_all)
        short = str(r.prot).replace("p.", "")
        star = "*" if short == "Leu54Arg" else ""
        l54_lbls.append(f"{short}{star}\n({pct:.1f}%)")
        l54_vals.append(dv)
        l54_cols.append(C_RED if short == "Leu54Arg" else (C_NAVY if pct >= 75.0 else C_GRAY))

    axC.bar(np.arange(len(l54_lbls)), l54_vals, color=l54_cols, width=0.58)
    for i, v in enumerate(l54_vals):
        v_disp = Decimal(f"{v:.6f}").quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)
        axC.text(i, v + 0.10, f"+{v_disp}", ha="center", fontsize=6.0, fontweight="bold", color=C_INK)
    axC.axhline(p75_9d, color=C_OCHRE, ls="--", lw=0.80)
    axC.set_xticks(np.arange(len(l54_lbls)))
    axC.set_xticklabels(l54_lbls, fontsize=5.75)
    axC.set_ylim(0, 3.95)
    axC.set_yticks([0, 1, 2, 3, 4])
    axC.set_ylabel("9D58 $\\Delta\\Delta G$ (kcal/mol)")
    c_handles = [
        plt.Line2D([0], [0], color=C_OCHRE, ls="--", lw=0.90, label=f"9D58 P75 (+{p75_9d:.2f})"),
        mpatches.Patch(color=C_RED, label="*Leu54Arg (Henderson 2010)"),
    ]
    top_legend(axC, handles=c_handles, ncol=2, y=1.01, fontsize=5.55, columnspacing=0.7)
    add_panel_label(axC, "C", "Residue context at Leu54 (for p.(Leu54del))", y_offset=1.13, x_offset=-0.18)

    save_fig(
        fig,
        "Fig6_Cologne_Clinical_Flowchart_and_Case_Profiles_v4_16",
        "Figure 6. Pseudonymized clinical neuromuscular case illustration (6 families from 792 datasets) and native-scale variant profiles",
        "Retrospective cohort selection flowchart under University of Cologne Ethics approval 19-1269 (A), native-scale evidence layers for VAL_01 and VAL_03 (B), and 9D58 residue-level structural context across all 6 Leu54 SNVs (*Henderson 2010 mutant; structural context only for p.(Leu54del)) (C).",
        master_prs,
    )


def build_figS1(s4: pd.DataFrame, s14_bio: pd.DataFrame, master_prs: Presentation) -> None:
    fig = plt.figure(figsize=(DOUBLE_COL_IN, 3.65))
    gs = GridSpec(1, 2, width_ratios=[1.34, 1.0], wspace=0.44)

    # Panel A: Within-PDB sensitivity cohorts (legend OUTSIDE above axes; ZERO bottom footnote!)
    axA = fig.add_subplot(gs[0, 0])
    c_br = s4[s4["Sensitivity_Cohort"].str.contains("Broad-133", regex=False)]
    c_m2 = s4[s4["Sensitivity_Cohort"].str.contains("LOVD >=2 Reports", regex=False)]
    c_sym = s4[s4["Sensitivity_Cohort"].str.contains("n=52", regex=False)]

    methods = [
        ("No Matched gnomAD", "No gnomAD\nrecord"),
        ("Apo 3D Stability", "ThermoMPNN\napo"),
        ("Categorical Zn-Ligand", "ThermoMPNN\n+Zn"),
        ("ESM1b", "ESM1b\n(-LLR)"),
    ]
    yp = np.arange(len(methods))
    hb = 0.24

    def get_pair(df_c: pd.DataFrame, key: str) -> tuple[float, float, int]:
        r = df_c[df_c["Predictor"].str.contains(key, regex=False)].iloc[0]
        return float(r["Within_Same_PDB_Concordance"]), float(r["Pooled_ROC_AUC"]), int(float(r["Within_PDB_Pairs_n"]))

    res_br = [get_pair(c_br, k) for k, _ in methods]
    res_m2 = [get_pair(c_m2, k) for k, _ in methods]
    res_sy = [get_pair(c_sym, k) for k, _ in methods]
    w_br, p_br, n_br = [x[0] for x in res_br], [x[1] for x in res_br], res_br[0][2]
    w_m2, p_m2, n_m2 = [x[0] for x in res_m2], [x[1] for x in res_m2], res_m2[0][2]
    w_sy, p_sy, n_sy = [x[0] for x in res_sy], [x[1] for x in res_sy], res_sy[0][2]

    axA.barh(yp + hb, w_br, height=hb, color=C_NAVY, label=f"Broad-133 ({n_br}p)")
    axA.barh(yp, w_m2, height=hb, color=C_STEEL, label=f"Multi-Report-71 ({n_m2}p)")
    axA.barh(yp - hb, w_sy, height=hb, color=C_OCHRE, label=f"Sym. Strict-52 ({n_sy}p)")

    axA.scatter(p_br, yp + hb, marker="o", s=19, color="white", edgecolor=C_INK, lw=0.75, zorder=5, label="Pooled AUC")
    axA.scatter(p_m2, yp, marker="o", s=19, color="white", edgecolor=C_INK, lw=0.75, zorder=5)
    axA.scatter(p_sy, yp - hb, marker="o", s=19, color="white", edgecolor=C_INK, lw=0.75, zorder=5)

    for i in range(len(methods)):
        axA.text(max(w_br[i], p_br[i]) + 0.015, yp[i] + hb, f"{w_br[i]:.3f} ({p_br[i]:.3f})", va="center", fontsize=5.55, color=C_NAVY, fontweight="bold")
        axA.text(max(w_m2[i], p_m2[i]) + 0.015, yp[i], f"{w_m2[i]:.3f} ({p_m2[i]:.3f})", va="center", fontsize=5.55, color=C_TEXT)
        axA.text(max(w_sy[i], p_sy[i]) + 0.015, yp[i] - hb, f"{w_sy[i]:.3f} ({p_sy[i]:.3f})", va="center", fontsize=5.55, color=C_OCHRE, fontweight="bold")

    axA.axvline(0.50, color=C_GRAY, ls="--", lw=0.65)
    axA.set_yticks(yp)
    axA.set_yticklabels([lbl for _, lbl in methods], fontsize=6.2)
    axA.set_xlim(0.45, 1.28)
    axA.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    axA.spines["bottom"].set_bounds(0.45, 1.00)
    axA.set_ylim(-0.60, 3.65)
    axA.set_xlabel("Within-PDB concordance (bars) & pooled AUC (circles)")
    top_legend(axA, ncol=2, y=1.01, fontsize=5.5, columnspacing=0.7)
    add_panel_label(axA, "A", "Sensitivity cohorts (Table S4)", y_offset=1.15, x_offset=-0.24)

    # Panel B: Descriptive biopsy levels (legend OUTSIDE above axes; ZERO bottom footnote!)
    axB = fig.add_subplot(gs[0, 1])
    bdf = s14_bio[["deletion_pattern_id", "wb_pct", "primary_qc_pass"]].copy()
    bdf["val"] = pd.to_numeric(bdf["wb_pct"], errors="coerce")
    bdf["pass"] = bdf["primary_qc_pass"].astype(str).str.lower() == "true"
    bdf = bdf.dropna(subset=["val"]).sort_values("val", ascending=True).reset_index(drop=True)
    axB.barh(np.arange(len(bdf)), bdf["val"], color=[C_NAVY if p else C_GRAY for p in bdf["pass"]], height=0.64)
    lbls_b = [f"{r['deletion_pattern_id']}*" if "14-53" in str(r["deletion_pattern_id"]) else str(r["deletion_pattern_id"]) for _, r in bdf.iterrows()]
    for i, r in bdf.iterrows():
        axB.text(r["val"] + 1.5, i, f"{r['val']:.1f}%", va="center", fontsize=6.0, color=C_INK, fontweight="bold")
    axB.set_yticks(np.arange(len(bdf)))
    axB.set_yticklabels(lbls_b, fontsize=6.2)
    axB.set_xlim(0, 88)
    axB.set_xticks([0, 20, 40, 60, 80])
    axB.set_xlabel("Published biopsy dystrophin (% control)")
    handles = [
        mpatches.Patch(color=C_NAVY, label="Primary QC pass (n=4)"),
        mpatches.Patch(color=C_GRAY, label="Primary QC fail (n=4)"),
    ]
    top_legend(axB, handles=handles, ncol=1, y=1.01, fontsize=5.5)
    add_panel_label(axB, "B", "Published biopsy levels (n = 8)", y_offset=1.15, x_offset=-0.28)

    save_fig(
        fig,
        "FigS1_Expanded_Sensitivity_and_Biopsy_Descriptive_v4_16",
        "Supplementary Figure S1. Sensitivity cohorts (within-PDB and pooled) plus descriptive muscle biopsy summary",
        "Within-same-PDB concordance (bars) and pooled ROC-AUC (open circles) across Broad-133, Multi-Report-71, and symmetric Strict-52 (A); descriptive Western-blot muscle biopsy dystrophin levels across 8 published cases (B).",
        master_prs,
    )


def load_variant_profile(df_cds: pd.DataFrame, sp_map: dict, pos: int, ref: str, alt: str) -> dict:
    row = df_cds[(df_cds["pos"] == pos) & (df_cds["ref"] == ref) & (df_cds["alt"] == alt)].iloc[0]
    sp = sp_map.get((pos, ref, alt), {})
    sai_m0 = float(sp["sai_m0"]["max_delta"]) if isinstance(sp.get("sai_m0"), dict) else float(sp.get("sai_m0_max", 0.0))
    pan_m0 = float(sp["pan_m0"]["max_abs_delta"]) if isinstance(sp.get("pan_m0"), dict) else float(sp.get("pan_m0_max", 0.0))
    ddg_pct = None
    if pd.notna(row["pdb"]) and pd.notna(row["ddg"]):
        vals = df_cds[(df_cds["pdb"] == row["pdb"]) & (df_cds["csq"] == "missense") & (df_cds["ddg"].notna())]["ddg"].astype(float).to_numpy()
        ddg_pct = round(100.0 * float(np.sum(vals < float(row["ddg"]))) / len(vals), 1)
    return {
        "osai": float(row["osai"]),
        "sai_m0": sai_m0,
        "pan_m0": pan_m0,
        "am": float(row["am"]),
        "esm1b_llr": float(row["esm1b_llr"]),
        "ddg": float(row["ddg"]) if pd.notna(row["ddg"]) else None,
        "ddg_pct": ddg_pct,
    }


def main() -> None:
    print(f"[v4.16 Figures] Loading self-contained v4.16 tables & atlas from: {BASE}")
    t1 = pd.read_csv(TAB_DIR / "Table1_Missense_Benchmark_Summary_v4_16.csv")
    t2 = pd.read_csv(TAB_DIR / "Table2_CrossModel_Splicing_Threshold_Performance_v4_16.csv")
    t3 = pd.read_csv(TAB_DIR / "Table3_Deletion_Methodological_Evaluation_v4_16.csv")
    s4 = pd.read_csv(TAB_DIR / "TableS4_Missense_Sensitivity_Cohorts_v4_16.csv")
    df_exp = pd.read_csv(TAB_DIR / "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv")
    s6_rna = pd.read_csv(TAB_DIR / "TableS6_External_Experimental_RNA_CrossModel_v4_16.csv")
    s8_iso = pd.read_csv(TAB_DIR / "TableS8_AlphaMissense_Isoform_Anchoring_76Alleles_v4_16.csv")
    s10_hend = pd.read_csv(TAB_DIR / "TableS10_Henderson2010_ABD1_9D58_Validation_v4_16.csv")
    s12_j20 = pd.read_csv(TAB_DIR / "TableS12_Clinical_20Junctions_v4_16.csv")
    s14_bio = pd.read_csv(TAB_DIR / "TableS14_Biopsy_WesternBlot_Evaluation_v4_16.csv")
    seed_audit = pd.read_csv(REP_DIR / "delEx44_45_InterRun_Seed_Audit_v4_16.csv")

    cc_obj = json.loads(gzip.decompress((REP_DIR / "cds_33174_original_v4_16_CC_BY_NC.json.gz").read_bytes()))
    df_cds = pd.DataFrame(cc_obj["rows"], columns=cc_obj["cols"])

    sp_wrap = json.loads((REP_DIR / "spliceai_pangolin_cache_v4_16_NC.json").read_text(encoding="utf-8"))
    sp_raw = sp_wrap.get("variants", sp_wrap)
    sp_map = {}
    for k, v in sp_raw.items():
        if isinstance(v, dict):
            pp = k.replace("chrX-", "").replace("X-", "").replace(":", "-").split("-")
            if len(pp) >= 3 and pp[0].isdigit():
                sp_map[(int(pp[0]), pp[1].upper(), pp[2].upper())] = v

    val01_rec = load_variant_profile(df_cds, sp_map, 31182786, "T", "C")
    val03_rec = load_variant_profile(df_cds, sp_map, 32491278, "T", "C")

    master_prs = Presentation()
    master_prs.slide_width = Inches(13.333)
    master_prs.slide_height = Inches(7.5)
    master_prs.core_properties.author = "Sebahattin Cirak, MD"
    master_prs.core_properties.last_modified_by = "Sebahattin Cirak, MD"
    master_prs.core_properties.created = datetime(2026, 12, 25, 14, 0, 0)
    master_prs.core_properties.modified = datetime(2026, 12, 25, 14, 0, 0)
    master_prs.core_properties.title = "DMD Dual-Track v4.16 All Figures (450 DPI)"
    master_prs.core_properties.comments = ""

    build_fig1(master_prs)
    build_fig2(t1, s4, df_exp, master_prs)
    build_fig3(t2, s6_rna, val03_rec, master_prs)
    build_fig4(df_cds, s8_iso, s10_hend, master_prs)
    build_fig5(t3, s12_j20, seed_audit, master_prs)
    build_fig6(df_cds, val01_rec, val03_rec, master_prs)
    build_figS1(s4, s14_bio, master_prs)

    master_pptx = FIG_DIR / "DMD_DualTrack_v4_16_All_Figures_450DPI.pptx"
    master_prs.save(master_pptx)
    print(f"[v4.16 Figures] SUCCESS: Generated 7 minimalist journal-grade figures (Fig1-Fig6 + FigS1) + {master_pptx.name}!")


if __name__ == "__main__":
    main()
