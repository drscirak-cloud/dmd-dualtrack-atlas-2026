"""Unit tests for the MIT-licensed LOVD v3 and canonical ENST00000357033 REVEL fetchers."""
from __future__ import annotations

import importlib.util
import io
import subprocess
import sys
import urllib.error
from pathlib import Path
from types import ModuleType
from unittest.mock import patch

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src" / "phase20_bib_v4_16"
TABLE_S2 = REPO_ROOT / "publication_v4_16" / "tables" / "TableS2_Expanded_PDB_Missense_ClinVar_LOVD_v4_16.csv"


def _load_module(name: str, path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_lovd_fetcher_extracts_142_valid_dbids_without_placeholders() -> None:
    mod = _load_module("lovd_fetcher", SRC_DIR / "fetch_lovd_dmd_pdb_v4_16.py")
    dbids = mod.parse_table_s2_dbids(TABLE_S2)
    assert len(dbids) == 142
    assert "DMD_000000" not in dbids
    assert "chrX_020561" in dbids
    assert "DMD_003984" in dbids
    assert "DMD_003985" in dbids
    assert all(";" not in d for d in dbids)

    res = subprocess.run(
        [sys.executable, str(SRC_DIR / "fetch_lovd_dmd_pdb_v4_16.py"), "--table-s2", str(TABLE_S2), "--dry-run"],
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0
    assert "142" in res.stdout
    assert "DMD_000000" not in res.stdout


def test_lovd_fetcher_rejects_doctype_xml_injection() -> None:
    mod = _load_module("lovd_fetcher_sec", SRC_DIR / "fetch_lovd_dmd_pdb_v4_16.py")

    class _FakeResp(io.BytesIO):
        def __enter__(self) -> _FakeResp:
            return self

        def __exit__(self, *_args: object) -> None:
            return None

    malicious_xml = b'<?xml version="1.0"?><!DOCTYPE foo [<!ENTITY xxe "bad">]><feed/>'
    with patch("urllib.request.urlopen", return_value=_FakeResp(malicious_xml)):
        with pytest.raises(ValueError, match="DOCTYPE/ENTITY"):
            mod.query_lovd_atom("DMD_002819", retries=1)


def test_lovd_fetcher_handles_network_errors_cleanly() -> None:
    mod = _load_module("lovd_fetcher_err", SRC_DIR / "fetch_lovd_dmd_pdb_v4_16.py")
    with patch("urllib.request.urlopen", side_effect=urllib.error.URLError("offline")), patch("time.sleep"):
        with pytest.raises(RuntimeError, match="LOVD query failed"):
            mod.query_lovd_atom("DMD_002819", retries=2)


def test_revel_fetcher_canonical_transcript_indexing_and_guards() -> None:
    mod = _load_module("revel_fetcher", SRC_DIR / "fetch_revel_enst00000357033_v4_16.py")
    assert mod.parse_variant_arg("chrx:31182786:t:c") == (31182786, "T", "C")
    assert mod.parse_variant_arg("X-31182786-T-C") == (31182786, "T", "C")
    assert mod.extract_canonical_revel(["ENST00000378677", "ENST00000357033.9"], [0.42, 0.865]) == (True, 0.865)
    assert mod.extract_canonical_revel(["ENST00000378677", "ENST00000357033.9"], [0.91, None]) == (True, None)
    assert mod.extract_canonical_revel(["ENST00000378677", "ENST00000357033.9", "ENST00000343523"], [None, 0.72]) == (
        True,
        None,
    )
    assert mod.extract_canonical_revel(["ENST00000378677"], 0.91) == (False, None)
    assert mod.extract_canonical_revel(["ENST00000357033.9"], ".") == (True, None)
    assert mod.extract_canonical_revel(["ENST00000357033.9"], {"unexpected": 1}) == (True, None)

    multi_payload = [
        {"ensembl": {"transcriptid": "ENST00000378677"}, "revel": {"score": 0.22}},
        {"ensembl": {"transcriptid": ["ENST00000357033.9"]}, "revel": {"score": [0.865]}},
    ]
    assert mod.extract_from_dbnsfp_payload(multi_payload) == (True, 0.865)
