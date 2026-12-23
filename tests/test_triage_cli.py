"""Unit and integration tests for the stdlib-only DMD v4.16 offline triage CLI."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
CLI_SCRIPT = REPO_ROOT / "src" / "phase20_bib_v4_16" / "triage_dmd_variant.py"


def _run_cli(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(CLI_SCRIPT), *args],
        cwd=str(REPO_ROOT),
        check=False,
        capture_output=True,
        text=True,
    )


def test_cli_help_and_demo_table() -> None:
    res_help = _run_cli("--help")
    assert res_help.returncode == 0
    assert "triage" in res_help.stdout.lower()

    res_demo = _run_cli("--demo", "--table")
    assert res_demo.returncode == 0
    assert "CC BY-NC 4.0" in res_demo.stdout
    assert "STAGE2_PROTEIN_DESTABILIZATION_PRIORITY" in res_demo.stdout


@pytest.mark.parametrize(
    ("query", "expected_routing", "expected_ref_status"),
    [
        ("chrX:31182786:T:C", "STAGE2_PROTEIN_DESTABILIZATION_PRIORITY", "VERIFIED_AGAINST_INDEXED_GRCH38_REF"),
        ("chrx:31182786:t:c", "STAGE2_PROTEIN_DESTABILIZATION_PRIORITY", "VERIFIED_AGAINST_INDEXED_GRCH38_REF"),
        ("chrX:31178784:G:A", "STAGE0_NONSENSE_PVS1_CANDIDATE", "VERIFIED_AGAINST_INDEXED_GRCH38_REF"),
        ("chrX:31121921:A:C", "STAGE0_STOP_LOST_PM4_REVIEW", "VERIFIED_AGAINST_INDEXED_GRCH38_REF"),
        ("chrX:33211312:T:A", "STAGE0_START_LOST_INITIATION_REVIEW", "VERIFIED_AGAINST_INDEXED_GRCH38_REF"),
        ("chrX:32348339:T:C", "STAGE1_CROSS_MODEL_SPLICING_DISCORDANCE", "VERIFIED_AGAINST_INDEXED_GRCH38_REF"),
        ("chrX:32849738:C:T", "STAGE3_SEQUENCE_PRIOR_REVIEW", "VERIFIED_AGAINST_INDEXED_GRCH38_REF"),
        ("chrX:31223115:A:G", "STAGE3_SEQUENCE_PRIOR_REVIEW", "VERIFIED_AGAINST_INDEXED_GRCH38_REF"),
        ("chrX:31261301:T:C", "STAGE4_LOW_SIGNAL_OR_NONCODING_ABSTENTION", "VERIFIED_AGAINST_INDEXED_GRCH38_REF"),
        ("chrX:32123456:G:C", "STAGE4_LOW_SIGNAL_OR_NONCODING_ABSTENTION", "REFERENCE_NOT_CHECKED_OUTSIDE_INDEXED_POSITIONS"),
        ("chrX:32123456:A:C", "STAGE4_LOW_SIGNAL_OR_NONCODING_ABSTENTION", "REFERENCE_NOT_CHECKED_OUTSIDE_INDEXED_POSITIONS"),
    ],
)
def test_in_scope_snv_routing_and_transparency(
    query: str, expected_routing: str, expected_ref_status: str
) -> None:
    res = _run_cli(query)
    assert res.returncode == 0, res.stderr
    payload = json.loads(res.stdout)
    assert payload["routing"] == expected_routing
    assert payload["reference_check_status"] == expected_ref_status
    assert "triage_transparency" in payload
    assert isinstance(payload["triage_transparency"]["open_checks"], list)


def test_unrounded_p75_boundaries_stay_in_stage3() -> None:
    for coord, expected_cdna in [("chrX:32849738:C:T", "c.176G>A"), ("chrX:31223115:A:G", "c.9293T>C")]:
        res = _run_cli(coord)
        assert res.returncode == 0
        payload = json.loads(res.stdout)
        assert payload["cdna"] == expected_cdna
        assert payload["routing"] == "STAGE3_SEQUENCE_PRIOR_REVIEW"
        assert payload["stage2_structure_3d"]["template_strict_lt_percentile_exact"] < 75.0


def test_cross_model_splicing_cache_flags() -> None:
    cached = json.loads(_run_cli("chrX:32348339:T:C").stdout)
    assert cached["stage1_splicing"]["cross_model_splicing_status"] == "CHECKED_3_MODELS"

    uncached = json.loads(_run_cli("chrX:31261301:T:C").stdout)
    assert uncached["cdna"] == "c.9225-285A>G"
    assert uncached["stage1_splicing"]["cross_model_splicing_status"] == "NOT_CHECKED_OFFLINE_CACHE_ABSENT"


def test_noncoding_high_splice_gnomad_overlay() -> None:
    res = _run_cli("chrX:31819016:T:C")
    assert res.returncode == 0
    payload = json.loads(res.stdout)
    priors = payload["stage3_priors_and_accessions"]
    assert priors["gnomad_v4_1_xy_hemi"] == 4165
    assert abs(float(priors["gnomad_v4_1_af"]) - 0.1288) < 1e-4


@pytest.mark.parametrize(
    ("query", "expected_status", "expected_routing"),
    [
        ("chrX:31182786:G:C", "GRCH38_REF_MISMATCH", "ABSTAIN_REF_MISMATCH"),
        ("chrX:31182786:T:T", "INVALID_REF_EQUALS_ALT", "ABSTAIN_REF_EQUALS_ALT"),
        ("chrX:32849753:AT:-", "NON_SNV_INDEL_OR_SV", "ABSTAIN_NON_SNV_SCOPE"),
        ("chrX:32849753:AT: -", "NON_SNV_INDEL_OR_SV", "ABSTAIN_NON_SNV_SCOPE"),
        ("chrX:1000:A:G", "OUT_OF_DMD_LOCUS_SCOPE", "ABSTAIN_OUTSIDE_DMD_LOCUS"),
    ],
)
def test_out_of_scope_and_validation_abstentions(
    query: str, expected_status: str, expected_routing: str
) -> None:
    res = _run_cli(query)
    assert res.returncode == 0
    payload = json.loads(res.stdout)
    assert payload["status"] == expected_status
    assert payload["routing"] == expected_routing
    assert "triage_transparency" not in payload
