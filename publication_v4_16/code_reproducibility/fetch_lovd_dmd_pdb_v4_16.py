#!/usr/bin/env python3
"""On-demand live Leiden LOVD v3 DMD variant lookup script (v4.16, MIT License; Python 3.9+ compatible).

Retrieves live variant-level summary records from the public Leiden LOVD v3 REST API
(https://databases.lovd.nl/shared/api/rest.php/variants/DMD) by LOVD Variant/DBID (--dbid),
NM_004006.3 cDNA HGVS (--cdna), or batch lookup from Table S2 LOVD_DBID accessions (--table-s2)
with polite rate limiting (--delay) and exponential retry backoff.

Supports both DMD_* and chrX_* LOVD Variant/DBID prefixes, automatically splits
semicolon-delimited multi-DBID cells in Table S2 (e.g. DMD_003984;DMD_003985), and skips
Leiden placeholder zero accessions (e.g. DMD_000000).

Copyright notice: Upstream Leiden LOVD v3 DMD records are Copyright (c) the curators of the
Leiden DMD database (Prof. Johan T. den Dunnen, LUMC; Fokkema et al., Eur J Hum Genet 2021).
Bulk LOVD caches are intentionally omitted from public redistribution pending written curator consent.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

BASE_URL = "https://databases.lovd.nl/shared/api/rest.php/variants/DMD"
DBID_RE = re.compile(r"^(?:DMD|chrX)_[0-9]+$", re.IGNORECASE)
PLACEHOLDER_DBID_RE = re.compile(r"^(?:DMD|chrX)_0+$", re.IGNORECASE)


def is_placeholder_dbid(term: str) -> bool:
    return bool(PLACEHOLDER_DBID_RE.match(term.strip()))


def build_lovd_url(search_term: str) -> str:
    term = search_term.strip()
    if DBID_RE.match(term):
        return f"{BASE_URL}?search_Variant/DBID={urllib.parse.quote(term)}"
    return f"{BASE_URL}?search_Variant/DNA={urllib.parse.quote(term)}"


def parse_table_s2_dbids(csv_path: Path) -> list[str]:
    dbids: list[str] = []
    seen: set[str] = set()
    with csv_path.open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            raw = (row.get("LOVD_DBID") or "").strip()
            if not raw:
                continue
            for part in raw.split(";"):
                acc = part.strip()
                if acc and not is_placeholder_dbid(acc) and acc not in seen:
                    seen.add(acc)
                    dbids.append(acc)
    return dbids


def query_lovd_atom(search_term: str, retries: int = 3, timeout: int = 30) -> list[dict[str, str]]:
    url = build_lovd_url(search_term)
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "DMD-DualTrack-v4.16-Academic-Lookup/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                xml_bytes = resp.read()
            break
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(1.5 * attempt)
    else:
        raise RuntimeError(f"LOVD query failed for {search_term} after {retries} retries: {last_err}")

    if b"<!DOCTYPE" in xml_bytes.upper() or b"<!ENTITY" in xml_bytes.upper():
        raise ValueError(f"Refusing XML payload containing DOCTYPE/ENTITY declarations for {search_term}")
    root = ET.fromstring(xml_bytes)  # noqa: S314
    ns = {"atom": "http://www.w3.org/2005/Atom"}
    records: list[dict[str, str]] = []
    for entry in root.findall("atom:entry", ns):
        rec: dict[str, str] = {}
        title = entry.findtext("atom:title", default="", namespaces=ns)
        content = entry.findtext("atom:content", default="", namespaces=ns)
        rec["title"] = title.strip()
        for ln in content.splitlines():
            if ":" in ln:
                k, v = ln.split(":", 1)
                rec[k.strip()] = v.strip()
        records.append(rec)
    return records


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Fetch live Leiden LOVD v3 DMD summary records on demand (v4.16 MIT script; respects LOVD curator copyright)."
    )
    ap.add_argument("--dbid", help="Single or semicolon-delimited LOVD Variant/DBID accession (e.g. DMD_002819 or chrX_020561)")
    ap.add_argument("--cdna", help="Single NM_004006.3 cDNA change (e.g. c.9926A>G)")
    ap.add_argument("--table-s2", type=Path, help="Path to TableS2 CSV to retrieve live records for all non-empty LOVD_DBID accessions")
    ap.add_argument("--dry-run", action="store_true", help="Print resolved LOVD REST API URLs without sending network requests")
    ap.add_argument("--delay", type=float, default=0.5, help="Polite delay in seconds between REST API requests during --table-s2 batch mode (default: 0.5)")
    ap.add_argument("--retries", type=int, default=3, help="Retry attempts per HTTP request (default: 3)")
    ap.add_argument("--out", type=Path, help="Optional JSON output path")
    args = ap.parse_args()

    if not any([args.dbid, args.cdna, args.table_s2]):
        ap.error("Provide one of --dbid, --cdna, or --table-s2.")

    terms: list[str] = []
    if args.dbid:
        terms = [p.strip() for p in args.dbid.split(";") if p.strip() and not is_placeholder_dbid(p)]
    elif args.cdna:
        terms = [args.cdna.strip()]
    elif args.table_s2:
        terms = parse_table_s2_dbids(args.table_s2)

    if args.dry_run:
        preview = [{"term": t, "url": build_lovd_url(t)} for t in terms]
        print(json.dumps({"count": len(preview), "queries": preview}, indent=2))
        return

    results: dict[str, list[dict[str, str]]] = {}
    for idx, term in enumerate(terms, 1):
        results[term] = query_lovd_atom(term, retries=args.retries)
        if idx < len(terms) and args.delay > 0:
            time.sleep(args.delay)

    out_txt = json.dumps(results, indent=2) + "\n"
    if args.out:
        args.out.write_text(out_txt, encoding="utf-8")
        print(f"[LOVD] Saved {len(results)} live queries to {args.out}", file=sys.stderr)
    else:
        print(out_txt)


if __name__ == "__main__":
    main()
