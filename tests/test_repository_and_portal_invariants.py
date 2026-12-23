"""Repository metadata, licensing, privacy, provenance, and portal logic invariant tests."""
from __future__ import annotations

import csv
import gzip
import json
import re
import shutil
import subprocess
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
PUB_DIR = REPO_ROOT / "publication_v4_16"
WEB_DIR = REPO_ROOT / "web_portal"
PRIVACY_RE = re.compile(r"\bU?SC\d{4}\b|" + r"drscirak@" + r"googlemail\.com", re.IGNORECASE)


def test_citation_cff_and_zenodo_json_schema() -> None:
    expected_orcids = [
        "0009-0001-1011-2618",
        "0000-0001-8126-8209",
        "0000-0002-2647-6416",
        "0000-0002-9868-0184",
        "0000-0001-8355-1411",
        "0000-0002-8979-0445",
        "0000-0003-4495-4597",
        "0000-0003-1186-1108",
    ]
    cit = yaml.safe_load((REPO_ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    assert cit["cff-version"] == "1.2.0"
    assert cit["version"] == "4.16.0"
    assert re.fullmatch(r"2026-12-\d{2}", str(cit["date-released"]))
    assert len(cit["authors"]) == 8
    assert [a["orcid"] for a in cit["authors"]] == [f"https://orcid.org/{o}" for o in expected_orcids]

    zen = json.loads((REPO_ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    assert zen["version"] == "4.16.0"
    assert zen["publication_date"] == str(cit["date-released"])
    assert zen["license"] == "cc-by-nc-4.0"
    assert len(zen["creators"]) == 8
    assert [c["orcid"] for c in zen["creators"]] == expected_orcids


def test_provenance_pd05_timestamp_parity_with_table_s11() -> None:
    prov = json.loads((PUB_DIR / "repaired_data" / "PROVENANCE_v4_16.json").read_text(encoding="utf-8"))
    gen_utc = prov["generated_utc"]
    assert re.fullmatch(r"2026-12-\d{2}T\d{2}:\d{2}:\d{2}Z", gen_utc)
    gen_date = gen_utc[:10]

    with (PUB_DIR / "tables" / "TableS11_Protocol_Deviations_and_Timestamps_v4_16.csv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    pd05_rows = [r for r in rows if "PD-05" in str(r)]
    assert len(pd05_rows) == 1
    ts_field = str(pd05_rows[0]["Timestamp_UTC"])
    assert "2026-11-27" in ts_field or gen_date in ts_field


def test_zero_revel_in_open_atlas_and_zero_privacy_leaks() -> None:
    with gzip.open(PUB_DIR / "repaired_data" / "cds_33174_original_v4_16_CC_BY_NC.json.gz", "rt", encoding="utf-8") as fh:
        cds = json.load(fh)
    assert len(cds["rows"]) == 33_174
    assert "revel" not in [c.lower() for c in cds["cols"]]

    t3_txt = (PUB_DIR / "repaired_data" / "Track3_Full_Evaluation_Results_v4_16_strict_precision.json").read_text(encoding="utf-8")
    assert '"revel":' not in t3_txt and '"revel_score":' not in t3_txt
    assert PRIVACY_RE.search(t3_txt) is None

    for p in (PUB_DIR / "tables").glob("Table*.csv"):
        txt = p.read_text(encoding="utf-8")
        assert PRIVACY_RE.search(txt) is None, f"Privacy leak in {p.name}"


def test_curated_noncoding_alleles_and_exact_minus128_portal_logic() -> None:
    cur_path = WEB_DIR / "public" / "web_v4_atlas" / "curated_noncoding_alleles_v4_16.json"
    cur = json.loads(cur_path.read_text(encoding="utf-8"))
    assert cur["count"] == 110
    assert all(a.get("clinvar_id") != "Not_in_ClinVar" for a in cur["alleles"])
    hits = [a for a in cur["alleles"] if a["pos"] == 32348339 and a["ref"] == "T" and a["alt"] == "C"]
    assert len(hits) == 1 and hits[0]["clinvar_id"] == "2571778"

    av4_src = (WEB_DIR / "src" / "lib" / "atlasV4.ts").read_text(encoding="utf-8")
    assert "export function fmtOffsetV4(dp: number, exact = false): string" in av4_src
    assert "if (!exact && dp === -128)" in av4_src

    if shutil.which("node"):
        m = re.search(r"export function fmtOffsetV4[\s\S]*?\n\}", av4_src)
        assert m is not None
        js_fn = m.group(0).replace("export ", "").replace(": number", "").replace(": string", "")
        script = (
            f"const fn = (function(){{ {js_fn}; return fmtOffsetV4; }})();"
            "if (fn(-128) !== '>127 bp (unresolved in 1-byte shard)') process.exit(2);"
            "if (fn(-128, false) !== '>127 bp (unresolved in 1-byte shard)') process.exit(3);"
            "if (fn(-128, true) !== '-128') process.exit(4);"
            "if (fn(19, true) !== '+19') process.exit(5);"
        )
        res = subprocess.run(["node", "-e", script], check=False, capture_output=True, text=True)
        assert res.returncode == 0, res.stderr
