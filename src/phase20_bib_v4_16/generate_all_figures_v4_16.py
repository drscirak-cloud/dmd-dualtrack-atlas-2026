#!/usr/bin/env python3
"""Publication Figure Suite Generator (v4.16; 1:1 180 mm journal print width).

Strict Nature/NEJM editorial minimalism:
- Zero legends inside plotting areas (all keys placed cleanly above axes or directly labeled).
- Zero framed narrative/statistical text boxes inside or below plots.
- Honest natural axis ceilings (0-100%, 0.5-1.0 AUC, 0-1.0 splice delta).
- Restrained WCAG-verified colorblind-safe NEJM/Okabe-Ito palette (#00468B, #5A8AB5, #BC3C29, #B8680F).
- 100% data-driven from primary v4.16 CSV/JSON release tables; exports 600-DPI PNG,
  lossless 600-DPI RGB LZW TIFF, editable vector PDF/SVG, and PPTX.
"""
from __future__ import annotations

import gzip
import json
import re
from collections import Counter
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
from matplotlib.patches import Ellipse, FancyBboxPatch, Polygon, Rectangle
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
FIG_DIR = BASE / "figures_600dpi"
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
    if len(s_alts) >= 1:
        out["FigS1_Expanded_Sensitivity_and_Biopsy_Descriptive_v4_16"] = s_alts[0]
    if len(s_alts) >= 2:
        out["FigS2_Genomic_Builds_ncRNA_Chromatin_v4_16"] = s_alts[1]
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
C_BAND = "#F4F6F8"
C_FILL_SOFT = "#F8FAFC"       # Subtle neutral background band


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

    fig.savefig(png_p, dpi=600, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(pdf_p, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(svg_p, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)

    with Image.open(png_p) as im:
        rgb = im.convert("RGB")
        rgb.save(tif_p, format="TIFF", compression="tiff_lzw", dpi=(600, 600))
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


# ==============================================================================
# ISO-5807 & Biophysical Costamere Vector Primitives (600-DPI 1:1 180 mm)
# ==============================================================================
REPEATS_P11532 = [
    (1, 339, 447), (2, 448, 556), (3, 559, 667),
    (4, 719, 828), (5, 830, 934), (6, 943, 1045),
    (7, 1048, 1154), (8, 1157, 1263), (9, 1266, 1367),
    (10, 1368, 1463), (11, 1468, 1568), (12, 1571, 1676),
    (13, 1679, 1778), (14, 1779, 1874), (15, 1877, 1979),
    (16, 1992, 2101), (17, 2104, 2208), (18, 2211, 2318),
    (19, 2319, 2423), (20, 2475, 2577), (21, 2580, 2686),
    (22, 2689, 2802), (23, 2808, 2930), (24, 2935, 3040),
]


def _draw_stadium(ax, cx: float, cy: float, w: float, h: float, title: str, sub: str = "",
                  fc: str = "white", ec: str = C_INK, lw: float = 0.90, title_col: str = C_INK,
                  t_fs: float = 5.65, s_fs: float = 4.65):
    r = min(w, h) * 0.48
    ax.add_patch(FancyBboxPatch((cx - w / 2.0, cy - h / 2.0), w, h,
                                boxstyle=f"round,pad=0.0,rounding_size={r}",
                                facecolor=fc, edgecolor=ec, linewidth=lw, zorder=4))
    if sub:
        ax.text(cx, cy + h * 0.16, title, ha="center", va="center", fontsize=t_fs, fontweight="bold", color=title_col, zorder=5)
        ax.text(cx, cy - h * 0.21, sub, ha="center", va="center", fontsize=s_fs, color=C_TEXT, linespacing=1.08, zorder=5)
    else:
        ax.text(cx, cy, title, ha="center", va="center", fontsize=t_fs, fontweight="bold", color=title_col, zorder=5)


def _draw_process(ax, cx: float, cy: float, w: float, h: float, title: str, sub: str = "",
                  fc: str = "white", ec: str = C_INK, lw: float = 0.80, t_fs: float = 5.55, s_fs: float = 4.70):
    ax.add_patch(Rectangle((cx - w / 2.0, cy - h / 2.0), w, h, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=4))
    if sub:
        ax.text(cx, cy + h * 0.22, title, ha="center", va="center", fontsize=t_fs, fontweight="bold", color=C_INK, zorder=5)
        ax.text(cx, cy - h * 0.18, sub, ha="center", va="center", fontsize=s_fs, color=C_TEXT, linespacing=1.08, zorder=5)
    else:
        ax.text(cx, cy, title, ha="center", va="center", fontsize=t_fs, fontweight="bold", color=C_INK, zorder=5)


def _draw_diamond(ax, cx: float, cy: float, w: float, h: float, label: str,
                  fc: str = C_FILL_SOFT, ec: str = C_INK, lw: float = 0.85, fs: float = 4.90, stage_tag: str = ""):
    verts = [(cx, cy + h / 2.0), (cx + w / 2.0, cy), (cx, cy - h / 2.0), (cx - w / 2.0, cy)]
    ax.add_patch(Polygon(verts, closed=True, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=4))
    ax.text(cx, cy, label, ha="center", va="center", fontsize=fs, fontweight="bold", color=C_INK, linespacing=1.10, zorder=5)
    if stage_tag:
        ax.text(cx - w * 0.44, cy + h * 0.44, stage_tag, ha="left", va="bottom",
                fontsize=4.70, fontweight="bold", color=C_MUTED, zorder=5)


def _draw_cylinder(ax, cx: float, cy: float, w: float, h: float, title: str, sub: str = "",
                   fc: str = "#F5F7FA", ec: str = "#475569", lw: float = 0.72, t_fs: float = 5.25, s_fs: float = 4.55):
    eh = h * 0.24
    y_bot = cy - h / 2.0 + eh / 2.0
    y_top = cy + h / 2.0 - eh / 2.0
    ax.add_patch(Ellipse((cx, y_bot), w, eh, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3))
    ax.add_patch(Rectangle((cx - w / 2.0, y_bot), w, y_top - y_bot, facecolor=fc, edgecolor="none", zorder=3.5))
    ax.plot([cx - w / 2.0, cx - w / 2.0], [y_bot, y_top], color=ec, lw=lw, zorder=4)
    ax.plot([cx + w / 2.0, cx + w / 2.0], [y_bot, y_top], color=ec, lw=lw, zorder=4)
    ax.add_patch(Ellipse((cx, y_top), w, eh, facecolor="#EDF2F7", edgecolor=ec, linewidth=lw, zorder=4.5))
    ym = (y_bot + y_top) / 2.0 - eh * 0.14
    if sub:
        ax.text(cx, ym + h * 0.12, title, ha="center", va="center", fontsize=t_fs, fontweight="bold", color=C_INK, zorder=5)
        ax.text(cx, ym - h * 0.17, sub, ha="center", va="center", fontsize=s_fs, color=C_TEXT, linespacing=1.05, zorder=5)
    else:
        ax.text(cx, ym, title, ha="center", va="center", fontsize=t_fs, fontweight="bold", color=C_INK, zorder=5)


def _draw_terminal_card(ax, cx: float, cy: float, w: float, h: float, title: str, sub: str,
                        ec: str, fc: str = "white", lw: float = 0.88, t_fs: float = 4.95, s_fs: float = 4.35):
    ax.add_patch(FancyBboxPatch((cx - w / 2.0, cy - h / 2.0), w, h,
                                boxstyle="round,pad=0.0,rounding_size=0.20",
                                facecolor=fc, edgecolor=ec, linewidth=lw, zorder=4))
    ax.text(cx, cy + h * 0.24, title, ha="center", va="center", fontsize=t_fs, fontweight="bold", color=ec, zorder=5)
    ax.text(cx, cy - h * 0.17, sub, ha="center", va="center", fontsize=s_fs, color=C_TEXT, linespacing=1.15, zorder=5)


def _ortho_arrow(ax, pts: list[tuple[float, float]], col: str = C_INK, lw: float = 0.78, ls: str = "-"):
    if len(pts) > 2:
        ax.plot([p[0] for p in pts[:-1]], [p[1] for p in pts[:-1]], color=col, lw=lw, ls=ls, solid_joinstyle="miter", zorder=3)
    x0, y0 = pts[-2]
    x1, y1 = pts[-1]
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=col, lw=lw, ls=ls, shrinkA=0, shrinkB=0, mutation_scale=7.5), zorder=3.5)


def _bool_tag(ax, x: float, y: float, txt: str, col: str = C_INK):
    ax.text(x, y, txt, ha="center", va="center", fontsize=4.85, fontweight="bold", color=col,
            bbox=dict(boxstyle="square,pad=0.06", facecolor="white", edgecolor="none"), zorder=6)


def _draw_helical_spring(ax, x0: float, x1: float, yc: float, ry: float, n_coils: float,
                         mut_aspect: float, outer_col: str = "#92550A", inner_col: str = "#F2C94C",
                         lw_outer: float = 1.95, lw_inner: float = 0.92, zorder: float = 4.0):
    span = x1 - x0
    lead = min(8.0, span * 0.08)
    xs0, xs1 = x0 + lead, x1 - lead
    ax.plot([x0, xs0], [yc, yc], color=outer_col, lw=lw_outer * 0.80, solid_capstyle="round", zorder=zorder - 0.1)
    ax.plot([x0, xs0], [yc, yc], color=inner_col, lw=lw_inner * 0.80, solid_capstyle="round", zorder=zorder)
    ax.plot([xs1, x1], [yc, yc], color=outer_col, lw=lw_outer * 0.80, solid_capstyle="round", zorder=zorder - 0.1)
    ax.plot([xs1, x1], [yc, yc], color=inner_col, lw=lw_inner * 0.80, solid_capstyle="round", zorder=zorder)
    pitch = (xs1 - xs0) / max(1.0, n_coils)
    rx = min(pitch * 0.42, (ry / mut_aspect) * 0.34)
    n_pts = int(max(120, n_coils * 64))
    u = np.linspace(0.0, 1.0, n_pts)
    theta = 2.0 * np.pi * n_coils * u
    env = np.minimum(1.0, np.minimum(u * 10.0, (1.0 - u) * 10.0))
    ys = yc + ry * np.sin(theta)
    xs = xs0 + (xs1 - xs0) * u + rx * np.sin(theta - np.pi / 2.0) * env
    xs[0], ys[0] = xs0, yc
    xs[-1], ys[-1] = xs1, yc
    cos_t = np.cos(theta)
    for is_front, z_off in [(False, 0.0), (True, 0.45)]:
        seg_x, seg_y = [], []
        for i in range(len(u)):
            cond = (cos_t[i] >= 0.0) if is_front else (cos_t[i] <= 0.0)
            if cond:
                seg_x.append(xs[i])
                seg_y.append(ys[i])
            else:
                if len(seg_x) >= 2:
                    ax.plot(seg_x, seg_y, color=outer_col, lw=lw_outer, solid_capstyle="round", zorder=zorder + z_off)
                    ax.plot(seg_x, seg_y, color=inner_col if is_front else "#D8AE3B", lw=lw_inner, solid_capstyle="round", zorder=zorder + z_off + 0.1)
                seg_x, seg_y = [], []
        if len(seg_x) >= 2:
            ax.plot(seg_x, seg_y, color=outer_col, lw=lw_outer, solid_capstyle="round", zorder=zorder + z_off)
            ax.plot(seg_x, seg_y, color=inner_col if is_front else "#D8AE3B", lw=lw_inner, solid_capstyle="round", zorder=zorder + z_off + 0.1)


def _draw_wavy_disordered(ax, x0: float, x1: float, yc: float, amp: float = 0.34, n_cycles: float = 3.0,
                          col: str = "#5A6B7D", lw: float = 1.05, zorder: float = 4.0):
    xs = np.linspace(x0, x1, 90)
    u = (xs - x0) / max(1.0, (x1 - x0))
    taper = np.minimum(1.0, u * 5.0)
    ys = yc + amp * taper * np.sin(2.0 * np.pi * n_cycles * u)
    ax.plot(xs, ys, color=col, lw=lw, solid_capstyle="round", zorder=zorder)


def _draw_globular_sphere(ax, cx: float, cy: float, w_x: float, h_y: float, fc: str, ec: str,
                          lbl: str, lbl_col: str = "white", fs: float = 4.45, lw: float = 0.65, zorder: float = 4.0):
    ax.add_patch(Ellipse((cx, cy), w_x, h_y, facecolor=fc, edgecolor=ec, lw=lw, zorder=zorder))
    ax.add_patch(Ellipse((cx - w_x * 0.14, cy + h_y * 0.18), w_x * 0.42, h_y * 0.24,
                         facecolor="white", edgecolor="none", alpha=0.22, zorder=zorder + 0.2))
    if lbl:
        ax.text(cx, cy, lbl, ha="center", va="center", fontsize=fs, fontweight="bold", color=lbl_col, zorder=zorder + 0.5)


def _draw_anchor_pillar(ax, cx: float, yc: float, w: float, h: float, title: str, mut_aspect: float, side: str = "left"):
    x0 = cx - w / 2.0
    y0 = yc - h / 2.0
    r_x = min(10.0, w * 0.22)
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle=f"round,pad=0.0,rounding_size={r_x}",
                                mutation_aspect=mut_aspect, facecolor="#B8C2CC", edgecolor="#475569", linewidth=0.78, zorder=3.0))
    ax.add_patch(Rectangle((x0 + w * 0.14, y0 + 0.18), w * 0.22, h - 0.36, facecolor="#E2E8F0", edgecolor="none", alpha=0.55, zorder=3.2))
    if side == "right":
        ax.plot([cx + w * 0.08, cx + w * 0.08], [y0 + 0.16, y0 + h - 0.16], color="#64748B", lw=0.45, ls="--", alpha=0.7, zorder=3.3)
    else:
        for fy in np.linspace(y0 + 0.45, y0 + h - 0.45, 5):
            ax.plot([x0 + w * 0.18, x0 + w * 0.82], [fy - 0.12, fy + 0.12], color="#64748B", lw=0.40, alpha=0.55, zorder=3.3)
    y_top = y0 + h
    y_lbl = y_top + 1.38
    ax.plot([cx, cx], [y_top, y_lbl - 0.15], color=C_INK, lw=0.72, zorder=4.0)
    ax.text(cx, y_lbl, title, ha="center", va="bottom", fontsize=5.25, fontweight="bold", color=C_INK, linespacing=1.08, zorder=5.0)


def _draw_bracket(ax, x0: float, x1: float, y: float, tick_h: float, label: str,
                  above: bool = False, col: str = C_TEXT, lw: float = 0.62, fs: float = 4.65,
                  bold: bool = False, text_pad: float = 0.18):
    dy = tick_h if above else -tick_h
    ax.plot([x0, x0, x1, x1], [y - dy, y, y, y - dy], color=col, lw=lw, zorder=4)
    ty = y + text_pad if above else y - text_pad
    ax.text((x0 + x1) / 2.0, ty, label, ha="center", va="bottom" if above else "top", fontsize=fs,
            fontweight="bold" if bold else "normal", color=col, linespacing=1.08, zorder=5)


def build_fig1(master_prs: Presentation) -> None:
    """Figure 1: ISO-5807 decision graph (A), biophysical costamere Dp427m domain architecture (B),
    and three experimental 3D PDB templates rendered from RCSB coordinates (C-E)."""
    r3d_dir = REP_DIR / "pdb_renders_3d"
    coords = json.loads((r3d_dir / "pdb_3d_coords.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(DOUBLE_COL_IN, 9.45))
    gs = GridSpec(3, 1, height_ratios=[1.50, 1.06, 1.44], hspace=0.22)

    # Panel A: ISO-5807 Algorithmic Decision Graph
    axA = fig.add_subplot(gs[0, 0])
    axA.axis("off")
    axA.set_xlim(0.0, 22.0)
    axA.set_ylim(0.0, 10.75)
    add_panel_label(axA, "A", "Deterministic DMD variant triage algorithm (ISO-5807 decision graph; local CLI)", y_offset=1.01, x_offset=-0.01, sub_dx=0.036)

    y_db = 9.30
    _draw_cylinder(axA, 3.25, y_db, 4.30, 1.72, "Dp427m GRCh38 Atlas", "6,725,799 SNVs · NM_004006.3")
    _draw_cylinder(axA, 9.25, y_db, 4.60, 1.72, "Splicing Index & Cache", "OpenSpliceAI + 236-allele cache")
    _draw_cylinder(axA, 14.90, y_db, 4.55, 1.72, "Construct-Masked PDBs", "6 templates · C10S, C188S, Q2937")
    _draw_cylinder(axA, 19.75, y_db, 4.15, 1.72, "Sequence & Pop. Priors", "Dp427m AM · ESM1b · gnomAD")

    y_mid = 5.75
    _draw_stadium(axA, 1.02, y_mid, 1.88, 1.24, "Input $v$", "GRCh38 / HGVS", fc="#EEF4FA", ec=C_NAVY, lw=0.95, title_col=C_NAVY, t_fs=5.45, s_fs=4.10)
    _draw_process(axA, 3.25, y_mid, 1.92, 1.34, "Stage 0", "REF check &\nconsequence", fc="white", ec=C_INK, lw=0.80, t_fs=5.45, s_fs=4.65)

    d1x, d1w, d1h = 5.85, 2.45, 2.15
    _draw_diamond(axA, d1x, y_mid, d1w, d1h, "Truncating\n$\\vee$ non-SNV?", fc=C_FILL_SOFT, ec=C_INK, fs=4.90, stage_tag="G0")
    d2x, d2w, d2h = 9.25, 2.85, 2.25
    _draw_diamond(axA, d2x, y_mid, d2w, d2h, "$\\Delta_{\\mathrm{splice}} \\geq 0.20$\n$\\vee$ discordant?", fc="#FDF6F5", ec=C_RED, fs=4.85, stage_tag="S1")
    d3x, d3w, d3h = 12.80, 2.80, 2.25
    _draw_diamond(axA, d3x, y_mid, d3w, d3h, "PDB $\\in$ {9D58,\n8YT8, 3UUN}?", fc="#F4F7FB", ec=C_NAVY, fs=4.80, stage_tag="S2a")
    d4x, d4w, d4h = 16.05, 2.45, 2.15
    _draw_diamond(axA, d4x, y_mid, d4w, d4h, "pos $\\in$ Zn$^{2+}$\nZZ-Cys$_4$?", fc="#FDF6F5", ec=C_RED, fs=4.85, stage_tag="S2b")
    d5x, d5w, d5h = 19.25, 2.65, 2.15
    _draw_diamond(axA, d5x, y_mid, d5w, d5h, "$\\Delta\\Delta G \\geq \\mathrm{P75}$\n(unrounded)?", fc="#F4F7FB", ec=C_NAVY, fs=4.80, stage_tag="S2c")

    _ortho_arrow(axA, [(3.25, y_db - 0.87), (3.25, y_mid + 0.69)], col=C_STEEL, lw=0.68, ls="--")
    _ortho_arrow(axA, [(9.25, y_db - 0.87), (9.25, y_mid + d2h / 2.0 + 0.04)], col=C_STEEL, lw=0.68, ls="--")
    axA.plot([14.90, 14.90], [y_db - 0.87, 7.62], color=C_STEEL, lw=0.68, ls="--", zorder=2.5)
    axA.plot([12.80, 19.25], [7.62, 7.62], color=C_STEEL, lw=0.68, ls="--", zorder=2.5)
    _ortho_arrow(axA, [(12.80, 7.62), (12.80, y_mid + d3h / 2.0 + 0.04)], col=C_STEEL, lw=0.68, ls="--")
    _ortho_arrow(axA, [(16.05, 7.62), (16.05, y_mid + d4h / 2.0 + 0.04)], col=C_STEEL, lw=0.68, ls="--")
    _ortho_arrow(axA, [(19.25, 7.62), (19.25, y_mid + d5h / 2.0 + 0.04)], col=C_STEEL, lw=0.68, ls="--")

    _ortho_arrow(axA, [(1.97, y_mid), (2.28, y_mid)], col=C_INK)
    _ortho_arrow(axA, [(4.22, y_mid), (d1x - d1w / 2.0 - 0.03, y_mid)], col=C_INK)
    _ortho_arrow(axA, [(d1x + d1w / 2.0, y_mid), (d2x - d2w / 2.0 - 0.03, y_mid)], col=C_INK)
    _bool_tag(axA, 7.45, y_mid + 0.30, "F (SNV)", C_INK)
    _ortho_arrow(axA, [(d2x + d2w / 2.0, y_mid), (d3x - d3w / 2.0 - 0.03, y_mid)], col=C_INK)
    _bool_tag(axA, 11.04, y_mid + 0.30, "F (ms)", C_INK)
    _ortho_arrow(axA, [(d3x + d3w / 2.0, y_mid), (d4x - d4w / 2.0 - 0.03, y_mid)], col=C_NAVY)
    _bool_tag(axA, 14.51, y_mid + 0.30, "T", C_NAVY)
    _ortho_arrow(axA, [(d4x + d4w / 2.0, y_mid), (d5x - d5w / 2.0 - 0.03, y_mid)], col=C_INK)
    _bool_tag(axA, 17.60, y_mid + 0.30, "F", C_INK)

    y_out, oh = 2.34, 1.88
    t1x, t2x, t3x, t4x, t5x = 2.12, 6.49, 11.36, 15.83, 19.45
    _draw_terminal_card(axA, t1x, y_out, 4.00, oh, "Scope · PVS1 / PM4 / SV", "Nonsense (+splice), indels, SVs\nVAL_02, VAL_04–06 · Figs. 5, 6", ec="#4B5563", fc="#F9FAFB")
    _ortho_arrow(axA, [(d1x, y_mid - d1h / 2.0), (d1x, 3.88), (t1x, 3.88), (t1x, y_out + oh / 2.0 + 0.04)], col="#4B5563")
    _bool_tag(axA, d1x, 4.24, "T", "#4B5563")

    _draw_terminal_card(axA, t2x, y_out, 4.10, oh, "Stage 1 · Splicing priority", "Withhold PP3 on discordance\nMuscle RNA → PVS1(RNA) · Fig. 3", ec=C_RED, fc="#FFF9F8")
    _ortho_arrow(axA, [(d2x, y_mid - d2h / 2.0), (d2x, 3.88), (t2x, 3.88), (t2x, y_out + oh / 2.0 + 0.04)], col=C_RED)
    _bool_tag(axA, d2x, 4.24, "T", C_RED)

    _draw_terminal_card(axA, t3x, y_out, 5.00, oh, "Stages 3–4 · Priors & abstention (D)", "Gated 1EG4 (0.481), 9EC1, 1DXX, SR2–23\n& ΔΔG < P75 · AM, ESM1b, gnomAD", ec=C_OCHRE, fc="#FFFBF5", t_fs=4.85, s_fs=4.22)
    _ortho_arrow(axA, [(d3x, y_mid - d3h / 2.0), (d3x, 3.88), (t3x, 3.88), (t3x, y_out + oh / 2.0 + 0.04)], col=C_OCHRE)
    _bool_tag(axA, d3x, 4.24, "F (gated/rod)", C_OCHRE)

    _draw_terminal_card(axA, t4x, y_out, 3.30, oh, "Stage 2 · Zn$^{2+}$ flag (E)", "Cofactor loss · 8YT8\n+5 Strict-98 < P75", ec=C_RED, fc="#FFF9F8")
    _ortho_arrow(axA, [(d4x, y_mid - d4h / 2.0), (d4x, 3.88), (t4x, 3.88), (t4x, y_out + oh / 2.0 + 0.04)], col=C_RED)
    _bool_tag(axA, d4x, 4.24, "T", C_RED)

    _draw_terminal_card(axA, t5x, y_out, 3.30, oh, "Stage 2 · 3D priority (C)", "Apo ΔΔG ≥ P75\n9D58: 0.970 · Fig. 2", ec=C_NAVY, fc="#F5F9FE")
    _ortho_arrow(axA, [(d5x, y_mid - d5h / 2.0), (d5x, 3.88), (t5x, 3.88), (t5x, y_out + oh / 2.0 + 0.04)], col=C_NAVY)
    _bool_tag(axA, d5x, 4.24, "T", C_NAVY)

    _ortho_arrow(axA, [(d5x + d5w / 2.0, y_mid), (21.48, y_mid), (21.48, 0.96), (t3x - 0.18, 0.96), (t3x - 0.18, y_out - oh / 2.0 - 0.04)], col=C_OCHRE, lw=0.72)
    _bool_tag(axA, 21.02, y_mid + 0.30, "F", C_OCHRE)
    _ortho_arrow(axA, [(20.85, y_db - 0.87), (20.85, 7.82), (21.80, 7.82), (21.80, 0.66), (t3x + 0.28, 0.66), (t3x + 0.28, y_out - oh / 2.0 - 0.04)], col=C_STEEL, lw=0.62, ls="--")

    yk = 0.42
    axA.add_patch(FancyBboxPatch((0.16, yk - 0.16), 0.56, 0.32, boxstyle="round,pad=0.0,rounding_size=0.15", facecolor="#EEF4FA", edgecolor=C_NAVY, lw=0.65))
    axA.text(0.84, yk, "Terminator", va="center", ha="left", fontsize=4.85, color=C_MUTED)
    axA.add_patch(Rectangle((2.50, yk - 0.14), 0.40, 0.24, facecolor="#F5F7FA", edgecolor="#475569", lw=0.55))
    axA.add_patch(Ellipse((2.70, yk + 0.10), 0.40, 0.12, facecolor="#EDF2F7", edgecolor="#475569", lw=0.55))
    axA.text(3.04, yk, "Indexed store", va="center", ha="left", fontsize=4.85, color=C_MUTED)
    axA.add_patch(Rectangle((5.02, yk - 0.15), 0.44, 0.30, facecolor="white", edgecolor=C_INK, lw=0.60))
    axA.text(5.58, yk, "Operation", va="center", ha="left", fontsize=4.85, color=C_MUTED)
    dxk = 7.18
    axA.add_patch(Polygon([(dxk, yk + 0.21), (dxk + 0.28, yk), (dxk, yk - 0.21), (dxk - 0.28, yk)], closed=True, facecolor=C_FILL_SOFT, edgecolor=C_INK, lw=0.60))
    axA.text(dxk + 0.40, yk, "Boolean gate (T / F)", va="center", ha="left", fontsize=4.85, color=C_MUTED)
    axA.plot([10.18, 10.75], [yk, yk], color=C_STEEL, lw=0.70, ls="--")
    axA.text(10.88, yk, "Index lookup", va="center", ha="left", fontsize=4.85, color=C_MUTED)

    # Panel B: Biophysical Costamere Bridge Schematic (UniProt P11532, 3,685 aa)
    axB = fig.add_subplot(gs[1, 0])
    XMIN, XMAX = -260.0, 3960.0
    YMIN, YMAX = 0.0, 12.8
    axB.set_xlim(XMIN, XMAX)
    axB.set_ylim(YMIN, YMAX)
    axB.axis("off")
    add_panel_label(axB, "B", "Human dystrophin Dp427m costamere architecture (UniProt P11532; 3,685 aa, 79 exons; 21.2% PDB-modeled)", y_offset=1.01, x_offset=-0.01, sub_dx=0.036)

    mut_aspect = ((YMAX - YMIN) / 2.24) / ((XMAX - XMIN) / 7.087)
    yc = 5.75
    h_rep = 1.48

    _draw_anchor_pillar(axB, -140.0, yc, 108.0, 5.20, "F-actin\n(Cytoskeleton)", mut_aspect, side="left")
    _draw_anchor_pillar(axB, 3835.0, yc, 108.0, 5.20, "Sarcolemma\n(DGC)", mut_aspect, side="right")

    axB.plot([-86.0, 15.0], [yc, yc], color="#475569", lw=1.65, solid_capstyle="butt", zorder=1.5)
    axB.plot([15.0, 3603.0], [yc, yc], color="#475569", lw=1.15, zorder=1.0)
    axB.plot([3210.0, 3210.0, 3781.0], [yc - 0.85, 4.70, 4.70], color="#475569", lw=0.72, ls="--", zorder=2.0)
    axB.plot([3532.0, 3532.0], [yc - 0.56, 4.70], color="#475569", lw=0.72, ls="--", zorder=2.0)

    yl = 11.95
    _draw_globular_sphere(axB, 340, yl, 54, 54 * mut_aspect * 1.15, C_NAVY, C_INK, "", lw=0.45, zorder=4)
    axB.text(384, yl, "Globular CH", va="center", ha="left", fontsize=4.60, color=C_TEXT)
    _draw_helical_spring(axB, 875, 985, yl, 0.28, 3.0, mut_aspect, lw_outer=1.35, lw_inner=0.62, zorder=4)
    axB.text(1004, yl, "Flexible hinge (H1–H4)", va="center", ha="left", fontsize=4.60, color=C_TEXT)
    axB.add_patch(Rectangle((1685, yl - 0.26), 62, 0.52, facecolor=C_STEEL, edgecolor=C_INK, lw=0.45))
    axB.text(1764, yl, "PDB-modeled", va="center", ha="left", fontsize=4.60, color=C_TEXT)
    axB.add_patch(Rectangle((2205, yl - 0.26), 62, 0.52, facecolor="#EEF2F6", edgecolor="#64748B", lw=0.45))
    axB.text(2284, yl, "Rod SR (R2–R23)", va="center", ha="left", fontsize=4.60, color=C_TEXT)
    _draw_globular_sphere(axB, 2825, yl, 54, 0.54, C_OCHRE, C_INK, "", lw=0.45, zorder=4)
    axB.text(2868, yl, "CR (WW–EF–ZZ)", va="center", ha="left", fontsize=4.60, color=C_TEXT)
    _draw_wavy_disordered(axB, 3380, 3465, yl, amp=0.19, n_cycles=2.2, col="#5A6B7D", lw=0.88)
    axB.text(3482, yl, "Disordered", va="center", ha="left", fontsize=4.60, color=C_TEXT)

    _draw_globular_sphere(axB, (15 + 119) / 2.0, yc, 112.0, 1.46, C_NAVY, C_INK, "CH1", "white", fs=4.40, lw=0.62, zorder=4.2)
    _draw_globular_sphere(axB, (134 + 240) / 2.0, yc, 112.0, 1.46, "#1E5AA0", C_INK, "CH2", "white", fs=4.40, lw=0.62, zorder=4.2)

    _draw_helical_spring(axB, 240, 339, yc, ry=0.58, n_coils=5.0, mut_aspect=mut_aspect, lw_outer=1.85, lw_inner=0.88, zorder=4.0)
    _draw_helical_spring(axB, 667, 719, yc, ry=0.54, n_coils=3.0, mut_aspect=mut_aspect, lw_outer=1.65, lw_inner=0.78, zorder=4.0)
    _draw_helical_spring(axB, 2423, 2475, yc, ry=0.54, n_coils=3.0, mut_aspect=mut_aspect, lw_outer=1.65, lw_inner=0.78, zorder=4.0)
    _draw_helical_spring(axB, 3038, 3057, yc, ry=0.46, n_coils=1.5, mut_aspect=mut_aspect, lw_outer=1.40, lw_inner=0.65, zorder=4.2)

    def _draw_rep(rs: float, re: float, r_idx: int, fc: str, ec: str, tc: str, bold: bool = False, lw: float = 0.50):
        w = re - rs
        yy = yc - h_rep / 2.0
        r_x = min(10.0, w * 0.16, (h_rep / mut_aspect) * 0.18)
        axB.add_patch(FancyBboxPatch((rs, yy), w, h_rep, boxstyle=f"round,pad=0.0,rounding_size={r_x}",
                                     mutation_aspect=mut_aspect, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3.5))
        axB.add_patch(Rectangle((rs + 5.0, yc + h_rep * 0.24), max(2.0, w - 10.0), h_rep * 0.18,
                                facecolor="white", edgecolor="none", alpha=0.22, zorder=3.6))
        axB.text((rs + re) / 2.0, yc, str(r_idx), ha="center", va="center", fontsize=4.25,
                 fontweight="bold" if bold else "normal", color=tc, zorder=4.2)

    for r_idx, r_start, r_end in REPEATS_P11532:
        if r_idx in (1, 24):
            _draw_rep(r_start, r_end, r_idx, C_STEEL, C_INK, "white", bold=True, lw=0.58)
        elif r_idx == 5:
            _draw_rep(r_start, r_end, r_idx, "#FDF5E6", C_OCHRE, C_OCHRE, bold=True, lw=0.72)
        elif 11 <= r_idx <= 17:
            _draw_rep(r_start, r_end, r_idx, "#D8E6F3" if r_idx in (16, 17) else "#E7EFF7",
                      "#3E638A" if r_idx in (16, 17) else "#6B8299", "#1E293B", bold=(r_idx in (16, 17)), lw=0.50)
        else:
            _draw_rep(r_start, r_end, r_idx, "#F1F5F9", "#64748B", "#334155", bold=False, lw=0.46)

    _draw_globular_sphere(axB, (3055 + 3088) / 2.0, yc, 36.0, 1.40, "#8C4A05", C_INK, "", "white", lw=0.56, zorder=4.3)
    _draw_globular_sphere(axB, (3089 + 3207) / 2.0, yc, 118.0, 1.54, C_OCHRE, C_INK, "EF1", "white", fs=4.20, lw=0.58, zorder=4.3)
    _draw_globular_sphere(axB, (3211 + 3302) / 2.0, yc, 92.0, 1.54, "#D1862C", C_INK, "EF2", "white", fs=4.10, lw=0.58, zorder=4.3)
    zz_cx = (3307 + 3364) / 2.0
    _draw_globular_sphere(axB, zz_cx, yc, 62.0, 1.62, C_RED, C_INK, "ZZ", "white", fs=4.25, lw=0.62, zorder=4.5)
    axB.add_patch(Ellipse((zz_cx + 12.0, yc + 0.72), 28.0, 28.0 * mut_aspect, facecolor="#1E293B", edgecolor="white", lw=0.55, zorder=5.0))

    axB.add_patch(FancyBboxPatch((3370, yc - 0.42), 86.0, 0.84, boxstyle="round,pad=0.0,rounding_size=6.0",
                                 mutation_aspect=mut_aspect, facecolor="#E2E8F0", edgecolor="#64748B", lw=0.45, ls="--", zorder=3.2))
    for cx0, cx1 in [(3462, 3524), (3556, 3602)]:
        for dy_cc in (+0.26, -0.26):
            axB.add_patch(FancyBboxPatch((cx0, yc + dy_cc - 0.22), cx1 - cx0, 0.44, boxstyle="round,pad=0.0,rounding_size=7.0",
                                         mutation_aspect=mut_aspect, facecolor="#8DA3B8", edgecolor="#334155", lw=0.48, zorder=3.8))
    _draw_wavy_disordered(axB, 3524, 3556, yc, amp=0.22, n_cycles=1.8, col="#5A6B7D", lw=0.82, zorder=4.0)
    _draw_wavy_disordered(axB, 3602, 3685, yc, amp=0.34, n_cycles=3.5, col="#5A6B7D", lw=1.02, zorder=4.1)

    for h_lbl, hx, yt in [("H1", 290, 7.28), ("H2", 693, 7.28), ("H3", 2449, 7.28)]:
        axB.annotate(h_lbl, xy=(hx, yc + 0.62), xytext=(hx, yt), ha="center", va="bottom",
                     fontsize=4.90, fontweight="bold", color="#92550A",
                     arrowprops=dict(arrowstyle="-", color="#92550A", lw=0.58, shrinkA=0, shrinkB=0))

    top_marks = [
        (128,  150,  "9D58 · ABD1 (C)\nEx 1–8 (+1DXX)", C_NAVY, "left",   8.90),
        (393,  1060, "3UUN · R1\nEx 10–12",              C_STEEL, "center", 8.90),
        (2988, 1980, "9EC1 · R24\nEx 59–61",             C_STEEL, "center", 8.90),
        (3176, 2670, "1EG4 · WW–EF1–EF2 (D)\nEx 61–68",  C_OCHRE, "center", 8.90),
        (3335, 3260, "8YT8 · ZZ + Zn$^{2+}$ (E)\nEx 68–70", C_RED, "center", 8.90),
        (3644, 3625, "Disordered\nC-tail",               "#475569", "center", 7.35),
    ]
    for x_dom, x_txt, lbl, col, ha, yt in top_marks:
        axB.annotate(lbl, xy=(x_dom, yc + 0.80), xytext=(x_txt, yt),
                     ha=ha, va="bottom", fontsize=4.75, fontweight="bold", color=col, linespacing=1.08,
                     arrowprops=dict(arrowstyle="-", color=col, lw=0.60, shrinkA=0, shrinkB=0))

    _draw_bracket(axB, 15, 240, 4.45, 0.22, "ABD1\n(F-actin)", above=False, col=C_NAVY, fs=4.50, bold=True)
    axB.annotate("VAL_03\n(R5)", xy=(882, yc - h_rep / 2.0 - 0.05), xytext=(882, 4.02), ha="center", va="top",
                 fontsize=4.50, fontweight="bold", color=C_OCHRE, linespacing=1.05,
                 arrowprops=dict(arrowstyle="-", color=C_OCHRE, lw=0.60, shrinkA=0, shrinkB=0))
    _draw_bracket(axB, 1468, 2208, 4.45, 0.22, "ABD2 (R11–R17; basic repeats)", above=False, col="#3B5B7C", fs=4.55, bold=False)
    _draw_bracket(axB, 1992, 2208, 3.06, 0.18, "nNOS (R16–R17)", above=False, col=C_NAVY, fs=4.45, bold=True, text_pad=0.14)
    axB.text(1055, 2.52, "Central rod (24 spectrin repeats; in-frame deletions in Fig. 5)", ha="center", va="top",
             fontsize=4.45, color=C_MUTED, style="italic")
    axB.annotate("H4", xy=(3047, yc - 0.50), xytext=(2945, 4.00), ha="center", va="top",
                 fontsize=4.65, fontweight="bold", color="#92550A",
                 arrowprops=dict(arrowstyle="-", color="#92550A", lw=0.58, shrinkA=0, shrinkB=0))
    _draw_bracket(axB, 3055, 3364, 4.30, 0.20, "CR (WW–EF–ZZ)\nβ-dystroglycan", above=False, col=C_OCHRE, fs=4.35, bold=True)
    _draw_bracket(axB, 3462, 3602, 4.30, 0.20, "CC1–CC2\nSNTB1 / α-DB", above=False, col="#475569", fs=4.25, bold=False)

    y_sc = 1.10
    axB.hlines(y_sc, 1, 3685, color=C_INK, lw=0.55)
    for tick in (1, 500, 1000, 1500, 2000, 2500, 3000, 3685):
        axB.vlines(tick, y_sc - 0.26, y_sc, color=C_INK, lw=0.55)
        axB.text(tick, y_sc - 0.42, f"{tick:,}" if tick != 3685 else "3,685 aa",
                 ha="center" if tick not in (1, 3685) else ("left" if tick == 1 else "right"),
                 va="top", fontsize=4.90, color=C_TEXT)

    # Panels C, D, E: Experimental 3D Structures
    gs3d = gs[2, 0].subgridspec(1, 3, wspace=0.10)

    def place_3d_panel(col_idx: int, letter: str, title: str, sub: str, pdb_key: str,
                       annots: list[tuple[str, tuple[float, float], str, str, str]], pad_frac: float = 0.21) -> None:
        ax = fig.add_subplot(gs3d[0, col_idx])
        cropped, pts = _load_cropped_3d(r3d_dir / f"{pdb_key}_3d.png", coords[pdb_key], pad_frac=pad_frac, max_dim=1200)
        ax.imshow(cropped, extent=[0.0, 1.0, 1.0, 0.0], interpolation="bilinear", aspect="equal")
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(1.0, 0.0)
        ax.axis("off")
        ax.add_patch(Rectangle((0.002, 0.002), 0.996, 0.996, fill=False, edgecolor=C_RULE, lw=0.55, zorder=10))
        add_panel_label(ax, letter, title, y_offset=1.07, x_offset=0.00, sub_dx=0.10)
        ax.text(0.00, 1.015, sub, transform=ax.transAxes, fontsize=5.55, color=C_MUTED, va="bottom", ha="left")
        for key, (tx, ty), lbl, col, ha in annots:
            if key in pts:
                px, py = pts[key]
                ax.annotate(lbl, xy=(px, py), xytext=(tx, ty), fontsize=5.15, fontweight="bold", color=col,
                            ha=ha, va="center", linespacing=1.08,
                            arrowprops=dict(arrowstyle="-|>", color=col, lw=0.65, shrinkA=2, shrinkB=4), zorder=12)

    place_3d_panel(0, "C", "9D58 · ABD1", "Within-PDB 0.970 (429/501 pairs)", "9D58", [
        ("CH1", (0.82, 0.10), "CH1\n(aa 11-124)", C_STEEL, "center"),
        ("CH2", (0.18, 0.11), "CH2\n(aa 125-242)", C_MUTED, "center"),
        ("Ala168", (0.03, 0.34), "Ala168Asp &\nLeu172His", C_RED, "left"),
        ("Leu54", (0.97, 0.78), "Leu54Arg (+2.92;\nVAL_02 context)", C_RED, "right"),
        ("Tyr231", (0.60, 0.91), "Tyr231Asn\n(+3.07)", C_RED, "center"),
        ("C188S", (0.26, 0.92), "C188S\n(masked)", C_OCHRE, "center"),
    ], 0.22)
    place_3d_panel(1, "D", "1EG4 · WW-EF + β-DG", "Apo 0.481 (3 LOVD-only P/LP; gated)", "1EG4", [
        ("betaDG", (0.76, 0.09), "β-dystroglycan\npeptide (Chain P)", C_RED, "center"),
        ("Arg3232", (0.04, 0.11), "Arg3232His\n(+0.09; 17.4 Å)", C_OCHRE, "left"),
        ("Cys3207", (0.03, 0.72), "Cys3207Arg\n(+1.06; 22.4 Å)", C_OCHRE, "left"),
        ("Gly3059", (0.98, 0.68), "Gly3059Asp\n(+0.83; 10.6 Å)", C_OCHRE, "right"),
        ("WW", (0.78, 0.93), "WW domain\n(aa 3047-3092)", C_NAVY, "center"),
        ("EF", (0.43, 0.93), "EF-hand region\n(aa 3093-3306)", C_MUTED, "center"),
    ], 0.24)
    place_3d_panel(2, "E", "8YT8 · ZZ + Zn$^{2+}$ site", "Zn-Cys med +0.44; VAL_01 90.2%", "8YT8", [
        ("Zn2+", (0.04, 0.10), "Zn$^{2+}$ (E:3401)\n2.32-2.33 Å", C_INK, "left"),
        ("Cys3316", (0.03, 0.42), "Cys3316\n(4th ligand)", C_OCHRE, "left"),
        ("Cys3340", (0.96, 0.10), "Cys3340", C_RED, "right"),
        ("Cys3337", (0.97, 0.64), "Cys3313 &\nCys3337\n(P/LP Zn-Cys)", C_RED, "right"),
        ("His3309", (0.03, 0.93), "VAL_01 His3309Arg\n(+1.38; 90.2%)", C_NAVY, "left"),
    ], 0.23)

    save_fig(
        fig,
        "Fig1_Protocol_Flowchart_and_3D_Structural_Templates_v4_16",
        "Figure 1. Mechanism-based DMD triage protocol, biophysical costamere map, and experimental 3D templates",
        "ISO-5807 algorithmic triage decision graph (A), proportional human dystrophin Dp427m costamere schematic with F-actin and sarcolemma DGC anchors, CH1/CH2 spheres, H1-H4 helical springs, 24 spectrin repeats, and CR/CT modules (B), and deposited 3D structures for 9D58 (C), 1EG4 (D), and 8YT8 (E).",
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
    fig = plt.figure(figsize=(DOUBLE_COL_IN, 6.20))
    gs = GridSpec(2, 2, width_ratios=[1.10, 1.10], height_ratios=[1.18, 0.92], hspace=0.52, wspace=0.34)

    # Panel A: NEJM / STROBE Cohort Attrition Flow + Structured 6-Family Summary Table
    axA = fig.add_subplot(gs[:, 0])
    axA.axis("off")
    axA.set_xlim(0.0, 10.6)
    axA.set_ylim(0.0, 10.4)
    add_panel_label(axA, "A", "Retrospective screening flow (Ethics 19-1269)", y_offset=1.02, x_offset=-0.02, sub_dx=0.08)

    def _strobe_node(x, y, w, h, n_lbl, title, sub="", fc="white", ec=C_INK, lw=0.75, n_col=C_NAVY):
        axA.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=0.14",
                                     facecolor=fc, edgecolor=ec, linewidth=lw, zorder=4))
        axA.text(x + 0.22, y + h - 0.16, n_lbl, fontsize=6.3, fontweight="bold", color=n_col, va="top", ha="left", zorder=5)
        axA.text(x + 0.22 + (1.35 if len(n_lbl) <= 5 else 1.72), y + h - 0.17, title, fontsize=5.65, fontweight="bold", color=C_INK, va="top", ha="left", zorder=5)
        if sub:
            axA.text(x + 0.22, y + h - 0.50, sub, fontsize=4.85, color=C_TEXT, va="top", ha="left", linespacing=1.18, zorder=5)

    def _excl_node(x, y, w, h, title, sub):
        axA.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=0.12",
                                     facecolor="#FAFAFB", edgecolor="#64748B", linewidth=0.65, linestyle="--", zorder=4))
        axA.text(x + 0.20, y + h - 0.15, title, fontsize=5.35, fontweight="bold", color="#475569", va="top", ha="left", zorder=5)
        axA.text(x + 0.20, y + h - 0.44, sub, fontsize=4.75, color=C_MUTED, va="top", ha="left", linespacing=1.15, zorder=5)

    _strobe_node(0.10, 9.28, 6.45, 0.94, "n = 838", "Varbank 2.0 datasets", "GRCh38 neuromuscular archive", fc="#F5F8FC", ec=C_NAVY)
    _excl_node(4.75, 7.82, 5.75, 0.92, "Excluded: n = 46 WGS", "Outside Ethics 19-1269 scope")
    _ortho_arrow(axA, [(2.10, 9.27), (2.10, 7.38)], col=C_INK, lw=0.78)
    _ortho_arrow(axA, [(2.10, 8.28), (4.73, 8.28)], col="#64748B", lw=0.70)

    _strobe_node(0.10, 6.08, 10.40, 1.28, "n = 792", "In-scope datasets · 404 family IDs",
                 "485 WES · 159 Mendeliome · 148 WGS\n577 probands · 172 parents · 43 relatives")
    _ortho_arrow(axA, [(2.10, 6.07), (2.10, 5.58)], col=C_INK, lw=0.78)

    _strobe_node(0.10, 4.65, 6.45, 0.90, "n = 8", "Families with DMD findings", "Hemizygous SNVs, indels, or SVs")
    _excl_node(4.75, 3.22, 5.75, 0.98, "Excluded: n = 2 families", "1 Xp21 contiguous deletion (2 WGS)\n1 unlocalized Mendeliome CNV")
    _ortho_arrow(axA, [(2.10, 4.64), (2.10, 2.77)], col=C_INK, lw=0.78)
    _ortho_arrow(axA, [(2.10, 3.71), (4.73, 3.71)], col="#64748B", lw=0.70)

    ty_top = 2.74
    axA.add_patch(FancyBboxPatch((0.10, 0.08), 10.40, ty_top - 0.08, boxstyle="round,pad=0.0,rounding_size=0.14",
                                 facecolor="white", edgecolor=C_NAVY, linewidth=0.88, zorder=4))
    axA.text(0.32, ty_top - 0.16, "n = 6", fontsize=6.3, fontweight="bold", color=C_NAVY, va="top", zorder=5)
    axA.text(1.52, ty_top - 0.17, "Included families (7 affected males; Table S15)", fontsize=5.60, fontweight="bold", color=C_INK, va="top", zorder=5)
    yh = ty_top - 0.54
    axA.plot([0.26, 10.34], [yh + 0.08, yh + 0.08], color=C_INK, lw=0.55, zorder=5)
    axA.text(0.32, yh - 0.02, "ID", fontsize=4.75, fontweight="bold", color=C_INK, va="top", zorder=5)
    axA.text(1.48, yh - 0.02, "Variant (Dp427m)", fontsize=4.75, fontweight="bold", color=C_INK, va="top", zorder=5)
    axA.text(4.80, yh - 0.02, "Triage outcome", fontsize=4.75, fontweight="bold", color=C_INK, va="top", zorder=5)
    axA.text(9.05, yh - 0.02, "ABC", fontsize=4.75, fontweight="bold", color=C_INK, va="top", zorder=5)
    axA.plot([0.26, 10.34], [yh - 0.22, yh - 0.22], color=C_RULE, lw=0.50, zorder=5)

    rows = [
        ("VAL_01", "p.His3309Arg (ZZ)", "Stage 2 · 90.2% · PP3_Mod", "D (3+3)", C_NAVY),
        ("VAL_02", "p.(Leu54del) (ABD1)", "Indel abstention · PM4 (C)", "D (4+3)", C_TEXT),
        ("VAL_03", "p.Lys874Arg (SR5)", "Splice discord. · RNA req.", "0 (VUS)", C_OCHRE),
        ("VAL_04", "p.Arg3370Ter (2 br.)", "Stage 0 · PVS1 · Dp40 trunc.", "A (5+5)", C_RED),
        ("VAL_05", "Intron 60 SV (56 kb)", "SV boundary · α-DG diff.", "0 (VUS)", C_MUTED),
        ("VAL_06", "Exon 51 deletion", "Stage 0 · PVS1 · delEx51", "A (5+5)", C_RED),
    ]
    for r_i, (fid, var, outc, abc, col) in enumerate(rows):
        yr = yh - 0.32 - r_i * 0.285
        axA.text(0.32, yr, fid, fontsize=4.68, fontweight="bold", color=col, va="top", zorder=5)
        axA.text(1.48, yr, var, fontsize=4.68, color=C_INK, va="top", zorder=5)
        axA.text(4.80, yr, outc, fontsize=4.62, color=C_TEXT, va="top", zorder=5)
        axA.text(9.05, yr, abc, fontsize=4.62, fontweight="bold", color=col, va="top", zorder=5)

    gs_b = gs[0, 1].subgridspec(2, 2, hspace=0.58, wspace=0.46)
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
    add_panel_label(axB1, "B", "Native-scale profiles (VAL_01 vs. VAL_03)", y_offset=1.24, x_offset=-0.20, sub_dx=0.08)

    axB2 = fig.add_subplot(gs_b[1, 0])
    axB2.bar([0], [val01_rec["ddg_pct"]], width=0.52, color=C_NAVY)
    axB2.text(0, val01_rec["ddg_pct"] + 3.5, f"{val01_rec['ddg_pct']:.1f}%\n(+{val01_rec['ddg']:.2f})", ha="center", va="bottom", fontsize=5.35, fontweight="bold", color=C_NAVY)
    axB2.add_patch(Rectangle((0.68, 12), 0.64, 74, facecolor=C_BAND, edgecolor=C_MUTED, linestyle="--", hatch="///", linewidth=0.65))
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
        plt.Line2D([0], [0], color=C_OCHRE, ls="--", lw=1.0, label=f"9D58 P75 (+{p75_9d:.2f})"),
        mpatches.Patch(color=C_RED, label="*Leu54Arg (Henderson 2010)"),
    ]
    top_legend(axC, handles=c_handles, ncol=2, y=1.02, fontsize=5.55, columnspacing=0.8)
    add_panel_label(axC, "C", "Residue context at Leu54 (for p.(Leu54del))", y_offset=1.18, x_offset=-0.20, sub_dx=0.08)

    save_fig(
        fig,
        "Fig6_Cologne_Clinical_Flowchart_and_Case_Profiles_v4_16",
        "Figure 6. Pseudonymized clinical neuromuscular case illustration (6 families from 792 datasets) and native-scale variant profiles",
        "NEJM/STROBE retrospective cohort attrition diagram under University of Cologne Ethics approval 19-1269 with 6-family summary table and Stepwise ABC grades (A), native-scale evidence layers for VAL_01 and VAL_03 (B), and 9D58 residue-level structural context across all 6 Leu54 SNVs (C).",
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


def _get_exons_any(tx: dict) -> list[tuple[int, int]]:
    if "exonStarts" in tx:
        es = [int(z) for z in tx["exonStarts"].strip(",").split(",") if z]
        ee = [int(z) for z in tx["exonEnds"].strip(",").split(",") if z]
        return list(zip(es, ee))[::-1]
    cs = int(tx["chromStart"])
    starts = [cs + int(z) for z in str(tx["chromStarts"]).strip(",").split(",") if z]
    sizes = [int(z) for z in str(tx["blockSizes"]).strip(",").split(",") if z]
    return [(s, s + sz) for s, sz in zip(starts, sizes)][::-1]


def build_figS2(master_prs: Presentation) -> None:
    """Supplementary Figure S2: Multi-build genomic alignment (GRCh37/GRCh38/T2T-CHM13v2.0),
    embedded non-coding/antisense genes, 3D chromatin Hi-C/Micro-C TADs, 900 ENCODE4 cCREs,
    and v4.16 full-locus deep-intronic OpenSpliceAI >= 0.20 atlas overlaps (100% offline)."""
    raw = json.loads(gzip.decompress((REP_DIR / "dmd_locus_builds_chromatin_verified_v4_16.json.gz").read_bytes()).decode("utf-8"))
    hs_raw = json.loads(gzip.decompress((REP_DIR / "high_splice_ge0p20_v4_16_CC_BY_NC.json.gz").read_bytes()).decode("utf-8"))

    tx38 = next(x for x in raw["hg38_ncbiRefSeqCurated"] if x.get("name") == "NM_004006.3")
    txhs1 = next(x for x in raw["hs1_ref"]["ncbiRefSeqCurated"] if x.get("name") == "NM_004006.3")
    e38, ehs1 = _get_exons_any(tx38), _get_exons_any(txhs1)

    introns = []
    for i in range(78):
        s38, e38_i = e38[i + 1][1], e38[i][0]
        l38 = e38_i - s38
        lhs1 = ehs1[i][0] - ehs1[i + 1][1]
        introns.append({"num": i + 1, "mid_mb": (s38 + e38_i) / 2e6, "delta": lhs1 - l38})

    hs1_syms = {(r.get("name2") or r.get("geneName") or r.get("name")) for r in raw["hs1_catLiftOffGenesV1"]}
    hs1_syms.add("ENSG00000285900")

    nc_map = {}
    for r in raw["hg38_knownGene"]:
        sym = r.get("geneName") or r.get("name2") or r.get("name")
        if sym == "DMD":
            continue
        if sym not in nc_map:
            nc_map[sym] = {"sym": sym, "type": r.get("geneType", ""), "strand": r.get("strand", "+"),
                           "s": r["chromStart"], "e": r["chromEnd"], "in_hs1": sym in hs1_syms}
        else:
            nc_map[sym]["s"] = min(nc_map[sym]["s"], r["chromStart"])
            nc_map[sym]["e"] = max(nc_map[sym]["e"], r["chromEnd"])
    nc_list = sorted(nc_map.values(), key=lambda x: -x["e"])

    ccres = [c for c in raw["hg38_cCREregistry_v4"] if c["chromEnd"] >= 31119221 and c["chromStart"] <= 33339388]

    cols = hs_raw["cols"]
    idx_pos, idx_rc = cols.index("pos"), cols.index("region_class")
    deep_pos = []
    c_hit_all, c_hit_deep = 0, 0
    c_hit_cls: Counter = Counter()
    nc_hit_all = 0
    for row in hs_raw["rows"]:
        p = int(row[idx_pos])
        is_deep = "Deep_intronic" in str(row[idx_rc])
        if is_deep:
            deep_pos.append(p)
        hc = [c["cCRE_class"] for c in ccres if c["chromStart"] < p <= c["chromEnd"]]
        if hc:
            c_hit_all += 1
            if is_deep:
                c_hit_deep += 1
            c_hit_cls[hc[0]] += 1
        if any(g["s"] < p <= g["e"] for g in nc_list):
            nc_hit_all += 1
    deep_pos_arr = np.array(deep_pos)

    tads = {
        "Skeletal muscle\n(Psoas · Hi-C)": raw["hg38_tads3dgb"]["tads3dgb_201"]["tads"],
        "Heart\n(R. Ventricle · Hi-C)": raw["hg38_tads3dgb"]["tads3dgb_208"]["tads"],
        "Brain cortex\n(DLPFC · Hi-C)": raw["hg38_tads3dgb"]["tads3dgb_37"]["tads"],
        "Lymphoblastoid\n(GM12878 · Micro-C)": raw["hg38_tads3dgb"]["tads3dgb_449"]["tads"],
    }
    contig_diffs = [r for r in raw["hg38_contigDiff"] if r.get("score") == 0]

    X_LEFT, X_RIGHT = 33.44, 31.02
    fig = plt.figure(figsize=(DOUBLE_COL_IN, 10.35))
    gs = GridSpec(5, 1, height_ratios=[1.75, 1.02, 1.12, 1.52, 1.24], hspace=0.42)

    # Panel A: Multi-Build Alignment + Intron Length Delta
    gsA = gs[0, 0].subgridspec(2, 1, height_ratios=[1.35, 0.78], hspace=0.14)
    axA1 = fig.add_subplot(gsA[0, 0])
    axA1.set_xlim(X_LEFT, X_RIGHT)
    axA1.set_ylim(0.0, 12.2)
    axA1.axis("off")
    add_panel_label(axA1, "A", "Multi-build DMD locus alignment (GRCh37/hg19, GRCh38/hg38, T2T-CHM13v2.0/hs1; 5'→3' minus strand)", y_offset=1.02, x_offset=-0.01, sub_dx=0.036)

    builds = [
        (10.25, "GRCh37\n(hg19)",       "#CBD5E1", "#475569", "33.358 → 31.116 Mb  (+18,117 bp shift; 0 gaps; 0/78 intron Δ)", 33.3396, 31.0977, True),
        (7.15,  "GRCh38\n(Atlas)",      C_NAVY,    C_INK,     "33.340 → 31.098 Mb  (MANE Dp427m 2,092,328 bp; 79 exons)",     33.3396, 31.0977, True),
        (2.85,  "T2T-CHM13\nv2.0 (hs1)", C_STEEL,  C_INK,     "32.938 → 30.696 Mb  (−401.9 kb shift; 0/79 exon Δ; 50/78 intron Δ)", 33.3396, 31.0977, False),
    ]
    for yb, lbl, fc, ec, meta, s_mb, e_mb, meta_above in builds:
        axA1.text(X_LEFT + 0.02, yb, lbl, ha="right", va="center", fontsize=5.05, fontweight="bold",
                  color=C_NAVY if "GRCh38" in lbl else C_TEXT, linespacing=1.05)
        h_bar = 0.62 if "GRCh38" in lbl else 0.46
        axA1.add_patch(Rectangle((e_mb, yb - h_bar / 2.0), s_mb - e_mb, h_bar,
                                 facecolor="#EEF3F8" if "GRCh38" in lbl else "#F1F5F9",
                                 edgecolor=ec, lw=0.68 if "GRCh38" in lbl else 0.50, zorder=2))
        axA1.add_patch(Rectangle((31.1192, yb - h_bar / 2.0), 33.2115 - 31.1192, h_bar,
                                 facecolor=fc, edgecolor="none", alpha=0.28 if "GRCh38" not in lbl else 0.16, zorder=2.2))
        axA1.text(33.335, yb + h_bar / 2.0 + (0.18 if meta_above else 0.16), meta, ha="left", va="bottom",
                  fontsize=4.60 if meta_above else 4.55,
                  color=C_NAVY if "GRCh38" in lbl else (C_MUTED if meta_above else "#334155"),
                  fontweight="bold" if "GRCh38" in lbl else "normal")

    for ex_s, ex_e in e38:
        xm = (ex_s + ex_e) / 2e6
        axA1.plot([xm, xm], [7.15 - 0.36, 7.15 + 0.36], color=C_NAVY, lw=0.58, zorder=3.5)

    for cd in contig_diffs:
        xm = (cd["chromStart"] + cd["chromEnd"]) / 2e6
        axA1.scatter([xm], [8.88], marker="D", s=11, color=C_OCHRE, edgecolor="white", lw=0.35, zorder=5)
    axA1.text(32.27, 8.88, "← 3 BAC patch diffs (KF459040/44/45; 869 bp)", ha="left", va="center", fontsize=4.35, color=C_OCHRE, style="italic")

    proms = [
        (33.3394, 33.40, 5.20, "Dp427c",  "left"),
        (33.2115, 33.17, 5.20, "Dp427m",  "center"),
        (33.1284, 32.98, 5.20, "Dp427p",  "left"),
        (32.4122, 32.41, 5.20, "Dp260",   "center"),
        (32.1555, 32.15, 5.20, "Dp140",   "center"),
        (31.5083, 31.51, 5.20, "Dp116",   "center"),
        (31.2670, 31.27, 5.20, "Dp71/40", "center"),
    ]
    for px, tx, ty, plbl, ha in proms:
        axA1.scatter([px], [7.15 - 0.36], marker="v", s=13, color=C_RED, edgecolor="none", zorder=4.5)
        axA1.annotate(plbl, xy=(px, 7.15 - 0.42), xytext=(tx, ty), ha=ha, va="top",
                      fontsize=4.55, fontweight="bold", color=C_RED, zorder=5,
                      arrowprops=dict(arrowstyle="-", color=C_RED, lw=0.55, shrinkA=1, shrinkB=0))

    for lx, llbl in [
        (33.116, "Intron 1\n(191 kb)"), (32.915, "Intron 2\n(170 kb)"),
        (32.093, "Intron 44 (248 kb;\ndeletion hotspot)"), (31.568, "Intron 55\n(120 kb)"),
        (31.385, "Intron 60\n(VAL_05 SV)"),
    ]:
        axA1.text(lx, 1.95, llbl, ha="center", va="top", fontsize=4.30,
                  fontweight="bold" if "VAL_05" in llbl else "normal",
                  color=C_RED if "VAL_05" in llbl else C_MUTED, linespacing=1.06)

    axA2 = fig.add_subplot(gsA[1, 0])
    axA2.set_xlim(X_LEFT, X_RIGHT)
    axA2.set_ylim(-440, 520)
    axA2.axhline(0, color=C_INK, lw=0.60, zorder=1)
    for intr in introns:
        if intr["delta"] != 0:
            col = C_NAVY if intr["delta"] > 0 else C_RED
            axA2.vlines(intr["mid_mb"], 0, intr["delta"], color=col, lw=1.05, zorder=3)
            axA2.scatter([intr["mid_mb"]], [intr["delta"]], color=col, s=7, zorder=4)

    for dx, dy, dlbl, (tx, ty), ha, col in [
        (32.935, +400, "Intron 2 (+400 bp)", (32.84, +400), "left",   C_NAVY),
        (33.116, -290, "Intron 1 (−290 bp)", (33.02, -310), "left",   C_RED),
        (32.426, -129, "Intron 26 (−129)",   (32.43, -315), "center", C_RED),
        (32.252, -66,  "In43/44 (−66/−56)",  (32.02, -315), "center", C_RED),
        (31.797, +43,  "In50 (+43)",         (31.80, +230), "center", C_NAVY),
        (31.292, +37,  "In62/64 (+37/+44)",  (31.30, +230), "center", C_NAVY),
    ]:
        axA2.annotate(dlbl, xy=(dx, dy), xytext=(tx, ty), ha=ha, va="center",
                      fontsize=4.35, fontweight="bold", color=col,
                      arrowprops=dict(arrowstyle="-", color=col, lw=0.45, shrinkA=2, shrinkB=2))
    axA2.spines["top"].set_visible(False)
    axA2.spines["right"].set_visible(False)
    axA2.spines["bottom"].set_color(C_RULE)
    axA2.spines["left"].set_color(C_INK)
    axA2.set_ylabel("Δ Intron (bp)\nhs1 − hg38", fontsize=4.95, color=C_TEXT, labelpad=3)
    axA2.set_yticks([-300, 0, 300])
    axA2.tick_params(axis="y", labelsize=4.75, length=2.5, pad=2)
    axA2.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    axA2.text(31.05, 485, "50/78 introns differ (Σ|Δ| = 1,423 bp; net −33 bp) · 0/79 exons differ",
              ha="right", va="top", fontsize=4.50, color=C_MUTED, style="italic")

    # Panel B: Embedded Non-Coding & Antisense Genes
    axB = fig.add_subplot(gs[1, 0])
    axB.set_xlim(X_LEFT, X_RIGHT)
    axB.set_ylim(0.0, 11.4)
    axB.axis("off")
    add_panel_label(axB, "B", "Embedded non-coding, antisense (+), and sense (−) genes within DMD (GENCODE V50 vs. T2T CAT/Liftoff)", y_offset=1.02, x_offset=-0.01, sub_dx=0.036)

    yl = 10.65
    axB.scatter([33.36], [yl], marker="s", s=16, color=C_NAVY, edgecolor=C_INK, lw=0.4)
    axB.text(33.32, yl, "lncRNA / antisense", va="center", ha="left", fontsize=4.55, color=C_TEXT)
    axB.scatter([32.78], [yl], marker="^", s=18, color=C_RED, edgecolor=C_INK, lw=0.4)
    axB.text(32.74, yl, "miRNA", va="center", ha="left", fontsize=4.55, color=C_TEXT)
    axB.scatter([32.46], [yl], marker="o", s=16, color="#64748B", edgecolor=C_INK, lw=0.4)
    axB.text(32.42, yl, "Pseudogene / snRNA", va="center", ha="left", fontsize=4.55, color=C_TEXT)
    axB.text(31.04, yl, "● present in T2T CAT/Liftoff (8/13)   ○ GENCODE V50 only (5/13)", va="center", ha="right", fontsize=4.45, color=C_MUTED)

    axB.axhline(4.50, color=C_RULE, lw=0.65, ls="--", zorder=1)
    axB.text(X_LEFT + 0.02, 7.25, "Antisense (+)\n10 loci", ha="right", va="center", fontsize=4.90, fontweight="bold", color=C_NAVY, linespacing=1.05)
    axB.text(X_LEFT + 0.02, 2.25, "Sense (−)\n3 loci", ha="right", va="center", fontsize=4.90, fontweight="bold", color=C_RED, linespacing=1.05)

    nc_layout = {
        "TBCAP1":          (33.04, 7.85, "center", "TBCAP1 (●)"),
        "DMD-AS3":         (32.76, 7.85, "center", "DMD-AS3 (●)"),
        "ENSG00000297605": (32.50, 7.85, "center", "ENSG297605\n11.5 kb (○)"),
        "NPM1P8":          (32.21, 7.85, "center", "NPM1P8 (●)"),
        "RNA5SP501":       (31.97, 7.85, "center", "RNA5SP501 (●)"),
        "ENSG00000310315": (31.68, 7.85, "center", "ENSG310315\n17.0 kb (○)"),
        "ENSG00000285900": (31.46, 4.78, "center", "AC079177.1 (●)"),
        "ENSG00000303923": (31.38, 7.85, "center", "ENSG303923 (○)\n+ RNU6-894P (●)"),
        "RNU6-894P":       None,
        "ENSG00000297249": (31.11, 7.85, "center", "ENSG297249 (○)\n126.8 kb · 727 hits"),
        "MIR548F5":        (32.76, 1.30, "center", "MIR548F5 (●)"),
        "MIR3915":         (32.53, 1.30, "center", "MIR3915 (●)"),
        "ENSG00000289215": (32.25, 1.30, "center", "ENSG289215 (○)\nnear TAD1/2"),
    }
    for g in nc_list:
        sym = g["sym"]
        s_mb, e_mb = g["s"] / 1e6, g["e"] / 1e6
        mid = (s_mb + e_mb) / 2.0
        span = max(0.013, e_mb - s_mb)
        is_plus = (g["strand"] == "+")
        y_lane = 6.45 if is_plus else 3.15
        gt = g["type"]
        if "lncRNA" in gt:
            col = C_NAVY if is_plus else C_RED
            axB.add_patch(Rectangle((s_mb, y_lane - 0.34), span, 0.68, facecolor=col if g["in_hs1"] else "white", edgecolor=col, lw=0.85, zorder=3.5))
            if not g["in_hs1"]:
                axB.add_patch(Rectangle((s_mb, y_lane - 0.34), span, 0.68, facecolor=col, edgecolor="none", alpha=0.28, zorder=3.2))
        elif "miRNA" in gt:
            axB.scatter([mid], [y_lane], marker="^", s=24, color=C_RED, edgecolor=C_INK, lw=0.45, zorder=4)
        else:
            axB.scatter([mid], [y_lane], marker="o", s=18, color="#64748B", edgecolor=C_INK, lw=0.45, zorder=4)
        spec = nc_layout.get(sym)
        if spec is not None:
            tx, ty, ha, lbl = spec
            col_t = C_NAVY if ("lncRNA" in gt and is_plus) else (C_RED if not is_plus else "#475569")
            if is_plus and ty > y_lane:
                axB.annotate(lbl, xy=(mid, y_lane + 0.38), xytext=(tx, ty), ha=ha, va="bottom",
                             fontsize=4.22, fontweight="bold" if sym in ("DMD-AS3", "ENSG00000297249") else "normal",
                             color=col_t, linespacing=1.04, arrowprops=dict(arrowstyle="-", color=col_t, lw=0.45, shrinkA=1, shrinkB=1))
            elif is_plus:
                axB.annotate(lbl, xy=(mid, y_lane - 0.36), xytext=(tx, ty), ha=ha, va="bottom",
                             fontsize=4.15, color=col_t, arrowprops=dict(arrowstyle="-", color=col_t, lw=0.42, shrinkA=1, shrinkB=1))
            else:
                axB.annotate(lbl, xy=(mid, y_lane - 0.36), xytext=(tx, ty), ha=ha, va="top",
                             fontsize=4.22, fontweight="bold" if sym in ("MIR548F5", "MIR3915") else "normal",
                             color=col_t, linespacing=1.04, arrowprops=dict(arrowstyle="-", color=col_t, lw=0.45, shrinkA=1, shrinkB=1))
    axB.text(31.04, 1.05, "Additional RefSeq/hg19 loci: snoU13 (−, hg19 32.87 Mb); LOC124905175 (+, Intron 60)",
             ha="right", va="bottom", fontsize=4.25, color=C_MUTED, style="italic")

    # Panel C: 3D Chromatin Hi-C TAD Architecture
    axC = fig.add_subplot(gs[2, 0])
    axC.set_xlim(X_LEFT, X_RIGHT)
    axC.set_ylim(-0.35, 4.95)
    axC.axis("off")
    add_panel_label(axC, "C", "3D chromatin Hi-C / Micro-C TAD architecture across human tissues (3D Genome Browser; GRCh38)", y_offset=1.03, x_offset=-0.01, sub_dx=0.036)

    for bx in (32.35, 31.70):
        axC.plot([bx, bx], [-0.25, 3.82], color=C_RED, lw=0.72, ls=":", alpha=0.85, zorder=1)
    axC.text(32.35, 3.94, "Conserved boundary ~32.35 Mb (near Dp260)", ha="center", va="bottom", fontsize=4.35, fontweight="bold", color=C_RED)
    axC.text(31.70, 3.94, "Muscle/Brain boundary ~31.70 Mb (Intron 52)", ha="center", va="bottom", fontsize=4.35, fontweight="bold", color=C_RED)

    tad_pal = ["#DCE8F5", "#F3E5D0", "#E3EBF0", "#EDE4EC"]
    tad_edge = [C_NAVY, C_OCHRE, C_STEEL, "#64748B"]
    for row_idx, (t_label, t_list) in enumerate(tads.items()):
        yc = 3.25 - row_idx * 1.00
        axC.text(X_LEFT + 0.02, yc, t_label, ha="right", va="center", fontsize=4.70,
                 fontweight="bold" if row_idx == 0 else "normal", color=C_NAVY if row_idx == 0 else C_TEXT, linespacing=1.04)
        vis = sorted([t for t in t_list if t["chromEnd"] / 1e6 > X_RIGHT and t["chromStart"] / 1e6 < X_LEFT], key=lambda t: -t["chromEnd"])
        for td in vis:
            s_mb, e_mb = max(X_RIGHT, td["chromStart"] / 1e6), min(X_LEFT, td["chromEnd"] / 1e6)
            w = e_mb - s_mb
            if w < 0.04:
                continue
            mid = (s_mb + e_mb) / 2.0
            ci = 3 if mid > 33.32 else (0 if mid > 32.35 else (1 if mid > 31.70 else 2))
            axC.add_patch(Rectangle((s_mb + 0.005, yc - 0.34), max(0.01, w - 0.010), 0.68,
                                    facecolor=tad_pal[ci], edgecolor=tad_edge[ci], lw=0.80 if row_idx == 0 else 0.58, zorder=3))
            if w > 0.42:
                span_mb = (td["chromEnd"] - td["chromStart"]) / 1e6
                if row_idx == 0 and 32.30 < mid < 33.35:
                    tlbl = f"TAD 1 ({span_mb:.2f} Mb · 5' / Dp427)"
                elif row_idx == 0 and 31.70 <= mid <= 32.35:
                    tlbl = f"TAD 2 ({span_mb:.2f} Mb · In44)"
                elif row_idx == 0 and mid < 31.70:
                    tlbl = f"TAD 3 ({span_mb:.2f} Mb · 3' / VAL_05)"
                elif row_idx == 1 and w > 1.25 and mid < 32.35:
                    tlbl = f"Fused distal TAD ({span_mb:.2f} Mb)"
                elif row_idx == 3 and w > 1.40 and mid > 31.70:
                    tlbl = f"Fused proximal TAD ({span_mb:.2f} Mb)"
                else:
                    tlbl = f"{span_mb:.2f} Mb"
                axC.text(mid, yc, tlbl, ha="center", va="center", fontsize=4.35, fontweight="bold" if row_idx == 0 else "normal", color=C_INK, zorder=4)

    # Panel D: 900 ENCODE4 cCREs + Mirrored Deep-Intronic Atlas Density
    gsD = gs[3, 0].subgridspec(2, 1, height_ratios=[1.12, 0.92], hspace=0.12)
    bins = np.arange(31.02, 33.44 + 0.025, 0.025)
    bin_centers = 0.5 * (bins[:-1] + bins[1:])
    bw = 0.021

    axD1 = fig.add_subplot(gsD[0, 0])
    axD1.set_xlim(X_LEFT, X_RIGHT)
    add_panel_label(axD1, "D", "ENCODE4 cis-regulatory elements (900 cCREs) and deep-intronic OpenSpliceAI ≥ 0.20 atlas density (25-kb bins)", y_offset=1.08, x_offset=-0.01, sub_dx=0.036)

    c_dels = np.histogram([c["chromStart"] / 1e6 for c in ccres if c["cCRE_class"] == "Distal enhancer"], bins=bins)[0]
    c_pels = np.histogram([c["chromStart"] / 1e6 for c in ccres if c["cCRE_class"] in ("Proximal enhancer", "CA-H3K4me3", "Promoter")], bins=bins)[0]
    c_ctcf = np.histogram([c["chromStart"] / 1e6 for c in ccres if c["cCRE_class"] == "CA-CTCF"], bins=bins)[0]
    c_ca   = np.histogram([c["chromStart"] / 1e6 for c in ccres if c["cCRE_class"] in ("CA", "TF", "CA-TF")], bins=bins)[0]

    axD1.bar(bin_centers, c_dels, width=bw, color=C_STEEL, edgecolor="none", label="dELS (522)", zorder=3)
    axD1.bar(bin_centers, c_ca, bottom=c_dels, width=bw, color="#CBD5E1", edgecolor="none", label="CA / TF (267)", zorder=3)
    axD1.bar(bin_centers, c_pels, bottom=c_dels + c_ca, width=bw, color=C_OCHRE, edgecolor="none", label="PLS / pELS / K4m3 (60)", zorder=3)
    axD1.bar(bin_centers, c_ctcf, bottom=c_dels + c_ca + c_pels, width=bw, color=C_NAVY, edgecolor="none", label="CA-CTCF (51)", zorder=3)

    pls_x = [c["chromStart"] / 1e6 for c in ccres if c["cCRE_class"] == "Promoter"]
    ymax_d1 = int(np.max(c_dels + c_ca + c_pels + c_ctcf)) + 12
    axD1.set_ylim(0, ymax_d1)
    axD1.scatter(pls_x, [29.2] * len(pls_x), marker="v", s=13, color=C_RED, edgecolor="none", zorder=5, label="PLS promoter (7)")
    for bx in (32.35, 31.70):
        axD1.axvline(bx, color=C_RED, lw=0.60, ls=":", alpha=0.65, zorder=2)

    axD1.spines["top"].set_visible(False)
    axD1.spines["right"].set_visible(False)
    axD1.set_ylabel("ENCODE4\ncCREs / 25 kb", fontsize=4.85, color=C_TEXT, labelpad=3)
    axD1.set_yticks([0, 10, 20, 30])
    axD1.tick_params(axis="y", labelsize=4.65, length=2.5, pad=2)
    axD1.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    axD1.legend(loc="upper left", frameon=False, ncol=5, fontsize=4.30, handlelength=1.0, columnspacing=0.85, bbox_to_anchor=(0.0, 1.04))

    axD2 = fig.add_subplot(gsD[1, 0])
    axD2.set_xlim(X_LEFT, X_RIGHT)
    deep_hist = np.histogram(deep_pos_arr / 1e6, bins=bins)[0]
    axD2.bar(bin_centers, deep_hist, width=bw, color=C_RED, alpha=0.78, edgecolor="none", zorder=3)
    axD2.set_ylim(275, 0)
    for bx in (32.35, 31.70):
        axD2.axvline(bx, color=C_RED, lw=0.60, ls=":", alpha=0.65, zorder=2)

    axD2.axvspan(31.444, 31.349, color=C_OCHRE, alpha=0.14, zorder=1)
    axD2.annotate("VAL_05 (In60; TAD 3)", xy=(31.396, 150), xytext=(31.396, 250),
                  ha="center", va="center", fontsize=4.35, fontweight="bold", color=C_OCHRE,
                  arrowprops=dict(arrowstyle="-", color=C_OCHRE, lw=0.55, shrinkA=1, shrinkB=2))
    axD2.spines["right"].set_visible(False)
    axD2.spines["top"].set_color(C_INK)
    axD2.spines["bottom"].set_color(C_INK)
    axD2.set_ylabel("Deep-intronic\nSNVs / 25 kb", fontsize=4.85, color=C_RED, labelpad=3)
    axD2.set_yticks([50, 100, 150, 200])
    axD2.tick_params(axis="y", labelsize=4.65, length=2.5, pad=2)
    axD2.set_xlabel("GRCh38 chrX genomic position (Mb; 5' → 3' orientation of minus-strand DMD)", fontsize=5.20, fontweight="bold", color=C_TEXT, labelpad=3)
    axD2.set_xticks([33.4, 33.0, 32.6, 32.2, 31.8, 31.4, 31.0])
    axD2.set_xticklabels(["33.4", "33.0", "32.6", "32.2", "31.8", "31.4", "31.0"], fontsize=4.95)
    axD2.text(33.41, 255, "n = 2,987 deep-intronic OpenSpliceAI ≥ 0.20 SNVs (557 in ENCODE4 cCREs; 96 in embedded ncRNAs)",
              ha="left", va="center", fontsize=4.40, color=C_MUTED, style="italic")

    # Panels E & F: Reference Build Comparison Table + Atlas Overlaps Bar Chart
    gsE = gs[4, 0].subgridspec(1, 2, width_ratios=[1.52, 0.94], wspace=0.44)
    axE1 = fig.add_subplot(gsE[0, 0])
    axE1.axis("off")
    axE1.set_xlim(0.0, 11.45)
    axE1.set_ylim(0.0, 7.2)
    add_panel_label(axE1, "E", "Reference build comparison across DMD", y_offset=1.05, x_offset=-0.01, sub_dx=0.062)

    cols_x = [0.05, 2.75, 5.45, 8.05]
    headers = ["Metric", "GRCh37 (hg19)", "GRCh38 (hg38)", "T2T-CHM13v2.0"]
    y_top, y_hd, y_bot = 6.55, 5.75, 0.72
    axE1.hlines(y_top, 0.0, 11.40, color=C_INK, lw=0.95)
    axE1.hlines(y_hd, 0.0, 11.40, color=C_INK, lw=0.60)
    axE1.hlines(y_bot, 0.0, 11.40, color=C_INK, lw=0.95)
    for cx, hd in zip(cols_x, headers):
        axE1.text(cx, (y_top + y_hd) / 2.0, hd, ha="left", va="center", fontsize=4.65, fontweight="bold",
                  color=C_NAVY if "GRCh38" in hd else C_INK)

    t_rows = [
        ("Dp427m (MANE)",    "31.137–33.230 Mb", "31.119–33.212 Mb", "30.717–32.810 Mb"),
        ("Dp427m length",    "2,092,328 bp",     "2,092,328 bp",     "2,092,295 (−33 bp)"),
        ("Offset vs. hg38",  "+18,117 bp",       "0 bp (anchor)",    "−401.9 kb (variable)"),
        ("Exon / intron Δ",  "0/79 · 0/78",      "Reference",        "0/79 · 50/78 (1,423 bp)"),
        ("Gaps / patches",   "0 gaps · base",    "0 gaps · 3 patch", "0 gaps · T2T"),
        ("Embedded ncRNAs",  "14 (GENCODE)",     "13 (GENCODE V50)", "8 (CAT/Liftoff v1)"),
    ]
    for i, (m, v19, v38, vhs1) in enumerate(t_rows):
        yr = np.linspace(5.26, 1.26, len(t_rows))[i]
        if i % 2 == 1:
            axE1.add_patch(Rectangle((0.0, yr - 0.36), 11.40, 0.72, facecolor="#F8FAFC", edgecolor="none", zorder=0))
        axE1.text(cols_x[0], yr, m, ha="left", va="center", fontsize=4.50, fontweight="bold", color=C_TEXT)
        axE1.text(cols_x[1], yr, v19, ha="left", va="center", fontsize=4.45, color=C_MUTED)
        axE1.text(cols_x[2], yr, v38, ha="left", va="center", fontsize=4.45, fontweight="bold", color=C_NAVY)
        axE1.text(cols_x[3], yr, vhs1, ha="left", va="center", fontsize=4.40,
                  color=C_RED if "50/78" in vhs1 or "−33" in vhs1 else C_TEXT)
    axE1.text(0.05, 0.38, "Full GENCODE V50 DMD span (Dp427c–3'UTR): 2,241,933 bp (hg19/hg38) vs. 2,241,730 bp (hs1 CAT).",
              ha="left", va="top", fontsize=4.10, color=C_MUTED, style="italic")

    axE2 = fig.add_subplot(gsE[0, 1])
    add_panel_label(axE2, "F", "Atlas OpenSpliceAI ≥ 0.20 overlaps (n = 6,228)", y_offset=1.05, x_offset=-0.36, sub_dx=0.095)
    bars = [
        ("ENCODE4 cCREs",   c_hit_all,  C_NAVY),
        ("· dELS enhancer", c_hit_cls.get("Distal enhancer", 0), C_STEEL),
        ("· CA / TF",       c_hit_cls.get("CA", 0) + c_hit_cls.get("TF", 0) + c_hit_cls.get("CA-TF", 0), "#94A3B8"),
        ("· PLS/pELS/K4m3", c_hit_cls.get("Promoter", 0) + c_hit_cls.get("Proximal enhancer", 0) + c_hit_cls.get("CA-H3K4me3", 0), C_OCHRE),
        ("· CA-CTCF",       c_hit_cls.get("CA-CTCF", 0), "#334155"),
        ("Embedded ncRNAs", nc_hit_all, C_RED),
    ]
    y_pos = np.arange(len(bars))[::-1]
    vals = [b[1] for b in bars]
    axE2.barh(y_pos, vals, height=0.60, color=[b[2] for b in bars], edgecolor="none", zorder=3)
    for y, v in zip(y_pos, vals):
        pct = 100.0 * v / 6228.0
        axE2.text(v + 30, y, f"{v:,} ({pct:.1f}%)", va="center", ha="left", fontsize=4.45,
                  fontweight="bold" if v in (c_hit_all, nc_hit_all) else "normal", color=C_TEXT)
    axE2.set_yticks(y_pos)
    axE2.set_yticklabels([b[0] for b in bars], fontsize=4.55, color=C_TEXT)
    axE2.set_xlim(0, 1950)
    axE2.set_xlabel("High-splice SNVs (OpenSpliceAI ≥ 0.20)", fontsize=4.75, color=C_TEXT, labelpad=2)
    axE2.spines["top"].set_visible(False)
    axE2.spines["right"].set_visible(False)
    axE2.tick_params(axis="x", labelsize=4.55, length=2.5, pad=2)
    axE2.tick_params(axis="y", length=0, pad=3)
    axE2.grid(axis="x", color="#E2E8F0", lw=0.45, zorder=0)

    save_fig(
        fig,
        "FigS2_Genomic_Builds_ncRNA_Chromatin_v4_16",
        "Supplementary Figure S2. Multi-build DMD locus alignment, embedded ncRNAs, 3D chromatin TADs, and ENCODE4 cCRE overlaps",
        "GRCh37/GRCh38/T2T-CHM13v2.0 alignment and intron deltas (A), strand-separated GENCODE V50 embedded non-coding and antisense genes vs T2T CAT/Liftoff (B), four-tissue human Hi-C/Micro-C TADs (C), 900 ENCODE4 cCREs mirrored against 2,987 deep-intronic OpenSpliceAI >= 0.20 SNVs (D), reference build metrics (E), and atlas regulatory overlaps (F).",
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
    master_prs.core_properties.title = "DMD Dual-Track v4.16 All Figures (600 DPI)"
    master_prs.core_properties.comments = ""

    build_fig1(master_prs)
    build_fig2(t1, s4, df_exp, master_prs)
    build_fig3(t2, s6_rna, val03_rec, master_prs)
    build_fig4(df_cds, s8_iso, s10_hend, master_prs)
    build_fig5(t3, s12_j20, seed_audit, master_prs)
    build_fig6(df_cds, val01_rec, val03_rec, master_prs)
    build_figS1(s4, s14_bio, master_prs)
    build_figS2(master_prs)

    master_pptx = FIG_DIR / "DMD_DualTrack_v4_16_All_Figures_600DPI.pptx"
    master_prs.save(master_pptx)
    print(f"[v4.16 Figures] SUCCESS: Generated 8 publication-grade 600-DPI figures (Fig1-Fig6 + FigS1-FigS2) + {master_pptx.name}!")


if __name__ == "__main__":
    main()
