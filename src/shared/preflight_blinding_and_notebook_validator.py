"""Pre-Flight Technical, Syntax, Manifest, and Strict Dual-Track Blinding Validator
for DMD_Systematics_2026_DualTrack Colab Notebooks (Phase 2).
"""

from __future__ import annotations

import ast
import json
from pathlib import Path
from typing import Any


TRACK1_FORBIDDEN_TOKENS = [
    "post2012_dmd",
    "post2012_bmd",
    "mixed_cohort_dmd",
    "mixed_cohort_bmd",
    "wb_reported_value",
    "brier_score",
    "Brier_B",
    "Brier_C",
    "spliceai2",
    "alphamissense",
    "revel_score",
    "clinical_severity_phenotype",
]

TRACK2_FORBIDDEN_TOKENS = [
    "colabfold",
    "alphafold",
    "openmm",
    "thermompnn",
    "delta_sasa",
    "plddt",
    "9EC1",
    "8YT8",
    "9D58",
    "1EG4",
    "brier_score",
    "wb_reported_value",
    "clinical_severity_phenotype",
]


def _strip_notebook_magics(src: str) -> str:
    """Comment out IPython shell/line magics (!pip, %cd, %%bash) for Python AST syntax check."""
    cleaned = []
    in_cell_magic = False
    for line in src.splitlines():
        s = line.lstrip()
        if s.startswith("%%"):
            in_cell_magic = True
            cleaned.append("# " + line)
        elif in_cell_magic:
            cleaned.append("# " + line)
        elif s.startswith("!") or s.startswith("%"):
            cleaned.append("# " + line)
        else:
            cleaned.append(line)
    return "\n".join(cleaned)


def validate_notebook(nb_path: Path, track: str) -> dict[str, Any]:
    raw = json.loads(nb_path.read_text(encoding="utf-8"))
    assert raw.get("nbformat") == 4, f"{nb_path.name}: expected nbformat 4"
    cells = raw.get("cells", [])
    assert len(cells) >= 5, f"{nb_path.name}: expected >=5 cells"

    code_cells = [c for c in cells if c.get("cell_type") == "code"]
    full_code_text = ""
    syntax_checked = 0
    for i, cell in enumerate(code_cells):
        src = "".join(cell.get("source", []))
        full_code_text += "\n" + src
        ast.parse(_strip_notebook_magics(src), filename=f"{nb_path.name}#code_cell_{i}")
        syntax_checked += 1

    forbidden = TRACK1_FORBIDDEN_TOKENS if track == "track1" else TRACK2_FORBIDDEN_TOKENS
    low_code = full_code_text.lower()
    leaks = [tok for tok in forbidden if tok.lower() in low_code]
    assert not leaks, f"BLINDING LEAK in {nb_path.name} ({track}): {leaks}"

    # Track-specific required technical guardrails
    if track == "track1":
        for req in ["9EC1", "2937", "8YT8", "ZN", "seeds", "42", "openmm", "sasa", "plddt", "qc_pass"]:
            assert req.lower() in low_code, f"Track 1 missing required guardrail token: {req}"
    elif track == "track2":
        for req in ["196608", "65536", "dna_breakpoint_resolution", "spliceai2", "alphamissense", "revel", "heptad"]:
            assert req.lower() in low_code, f"Track 2 missing required guardrail token: {req}"

    return {
        "notebook": nb_path.name,
        "track": track,
        "total_cells": len(cells),
        "code_cells_ast_verified": syntax_checked,
        "blinding_leaks": leaks,
        "status": "PREFLIGHT_PASS",
    }


def main() -> None:
    nb_dir = Path(str(Path(__import__("os").environ.get("DMD_PROJECT_ROOT", str(Path(__file__).resolve().parents[1])))) + "/notebooks")
    results = []
    for name, track in [
        ("01_DMD_Track1_Local3D_Modules_ColabGPU.ipynb", "track1"),
        ("02_DMD_Track2_RNA_SpliceAI2_Sequence_ColabGPU.ipynb", "track2"),
    ]:
        p = nb_dir / name
        if p.exists():
            res = validate_notebook(p, track)
            results.append(res)
            print(json.dumps(res, indent=2))
    if not results:
        print("No notebooks present yet.")


if __name__ == "__main__":
    main()
