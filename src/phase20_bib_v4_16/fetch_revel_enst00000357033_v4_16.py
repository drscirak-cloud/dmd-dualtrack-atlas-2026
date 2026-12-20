#!/usr/bin/env python3
"""On-demand canonical ENST00000357033 REVEL lookup via myvariant.info (v4.16, MIT License; Python 3.9+ compatible).

REVEL scores are restricted to academic/non-commercial use and are excluded from the open
DMD v4.16 coding atlas JSON, structured public web portal bundles, Tables S1-S16, and UCSC
Track Hub (ucsc_v4_16). This MIT utility retrieves canonical ENST00000357033 REVEL scores
on demand from myvariant.info (dbNSFP v4.8a) for academic research, strictly rejecting
non-canonical isoform fallbacks.
"""
from __future__ import annotations

import argparse
import json
import re
import urllib.request

QUERY_RE = re.compile(
    r"^(?:(?:chr)?x[:\-\s]*)?(?:g\.)?(\d{7,9})[:\-\s]*([ACGT])[:\-\s>]+([ACGT])$",
    re.IGNORECASE,
)


def parse_variant_arg(raw: str) -> tuple[int, str, str]:
    clean = raw.strip().replace(",", "")
    m = QUERY_RE.match(clean)
    if not m:
        raise ValueError(f"Expected chrX:pos:ref:alt (e.g. chrX:31182786:T:C), got: {raw!r}")
    return int(m.group(1)), m.group(2).upper(), m.group(3).upper()


def extract_canonical_revel(tx_list: list[str], revel_raw: object) -> tuple[bool, float | None]:
    """Extract strictly canonical ENST00000357033 REVEL score; never fall back to non-canonical transcripts."""
    mane_indices = [i for i, t in enumerate(tx_list) if str(t).startswith("ENST00000357033")]
    has_mane = len(mane_indices) > 0
    if not has_mane:
        return False, None

    if isinstance(revel_raw, list):
        if len(revel_raw) == len(tx_list):
            vals = [float(revel_raw[i]) for i in mane_indices if revel_raw[i] not in (None, ".", "")]
            return True, (vals[0] if vals else None)
        if len(revel_raw) > 0 and all(x not in (None, ".", "") for x in revel_raw):
            uniq = {float(x) for x in revel_raw}
            return True, (next(iter(uniq)) if len(uniq) == 1 else None)
        return True, None

    if isinstance(revel_raw, (int, float, str)) and revel_raw not in (".", ""):
        return True, float(revel_raw)
    return True, None


def extract_from_dbnsfp_payload(db_payload: object) -> tuple[bool, float | None]:
    """Scan single or multi-object dbnsfp payload for canonical ENST00000357033 entry."""
    entries = db_payload if isinstance(db_payload, list) else ([db_payload] if isinstance(db_payload, dict) else [])
    matched_mane = False
    for entry in entries:
        if not isinstance(entry, dict):
            continue
        ens = entry.get("ensembl")
        tx = ens.get("transcriptid") if isinstance(ens, dict) else None
        tx_list = [str(t) for t in tx] if isinstance(tx, list) else ([str(tx)] if tx else [])
        rev = entry.get("revel")
        revel_raw = rev.get("score") if isinstance(rev, dict) else None
        has_mane, score = extract_canonical_revel(tx_list, revel_raw)
        if has_mane:
            matched_mane = True
            if score is not None:
                return True, score
    return matched_mane, None


def fetch_revel(pos: int, ref: str, alt: str, timeout: int = 20) -> dict:
    hgvs = f"chrX:g.{pos}{ref.upper()}>{alt.upper()}"
    url = f"https://myvariant.info/v1/variant/{hgvs}?assembly=hg38&fields=dbnsfp.revel,dbnsfp.ensembl.transcriptid"
    req = urllib.request.Request(url, headers={"User-Agent": "DMD-DualTrack-v4.16-Academic-REVEL-Lookup/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    has_mane, score = extract_from_dbnsfp_payload(data.get("dbnsfp"))
    return {
        "hgvs_grch38": hgvs,
        "mane_transcript_present": has_mane,
        "revel_score": score,
        "license_notice": "REVEL / dbNSFP scores are for academic/non-commercial use only (https://www.dbnsfp.org/license/).",
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Fetch canonical ENST00000357033 REVEL score on demand (v4.16 MIT script, Python 3.9+).")
    ap.add_argument("variant", help="GRCh38 variant as chrX:pos:ref:alt, chrX-pos-ref-alt, or chrX:g.posRef>Alt")
    args = ap.parse_args()
    try:
        pos, ref, alt = parse_variant_arg(args.variant)
    except ValueError as exc:
        ap.error(str(exc))
    out = fetch_revel(pos, ref, alt)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
