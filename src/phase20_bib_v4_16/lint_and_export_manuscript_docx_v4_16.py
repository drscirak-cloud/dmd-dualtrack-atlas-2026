#!/usr/bin/env python3
"""Automated Manuscript Style-and-Hygiene Linter + Clean Publication DOCX Exporter (v4.16 Briefings in Bioinformatics).
Portable: runs identically from src/phase20_bib_v4_16/ or an unpacked Peer-Review ZIP (code_reproducibility/).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

from docx import Document
from docx.shared import Inches, Pt, RGBColor


def resolve_ms_dir() -> Path:
    here = Path(__file__).resolve().parent
    candidates = [
        here.parent / "manuscript",
        here.parent.parent / "publication_v4_16" / "manuscript",
        here.parent.parent / "manuscript",
        Path.cwd() / "manuscript",
        Path.cwd() / "publication_v4_16" / "manuscript",
    ]
    for cand in candidates:
        if (cand / "DMD_DualTrack_v4_16_Manuscript_BriefingsInBioinformatics.md").exists():
            return cand
    raise FileNotFoundError("Cannot locate v4.16 manuscript directory relative to script or CWD.")


MS_DIR = resolve_ms_dir()
MS_MD = MS_DIR / "DMD_DualTrack_v4_16_Manuscript_BriefingsInBioinformatics.md"
SUPP_MD = MS_DIR / "DMD_DualTrack_v4_16_Supplementary_Notes.md"
COVER_MD = MS_DIR / "Cover_Letter_BriefingsInBioinformatics_v4_16.md"
RESP_MD = MS_DIR / "Response_to_Panel_v4_16.md"

PRIVACY_RE = re.compile(r"\bU?SC\d{4}\b")

BANNED_WORDS = [
    r"\bcrucially\b", r"\bimportantly\b", r"\bnotably\b", r"\bremarkably\b",
    r"\bstrikingly\b", r"\binterestingly\b", r"\bmoreover\b", r"\bfurthermore\b",
    r"\badditionally\b", r"\bcollectively\b", r"\bstrictly\b", r"\bsolely\b",
    r"\btestament to\b", r"\bdelve into\b", r"\bunderscores?\b", r"\bunderscored\b",
    r"\bhighlights?\b", r"\bhighlighted\b", r"\bpivotal\b", r"\bparamount\b",
    r"\blandscape\b", r"\btapestry\b", r"\brealm\b", r"\bshed light on\b",
    r"\bpave the way\b", r"\bparadigm shift\b", r"\bunprecedented\b",
    r"\bwholesale\b", r"\bdismantle\b", r"\brather than\b",
    r"\bAI engine\b", r"\bzero-hallucination\b", r"\bnext-generation framework\b",
    r"\bdeep structural reasoning\b", r"\bcontinual learning pipeline\b",
]

BANNED_CAVEATS = [
    r"\bcannot assign\b", r"\bdoes not establish\b", r"\bdoes not prove\b",
    r"\bcannot distinguish\b", r"\bunresolved in this analysis\b",
    r"\bwithout asserting\b", r"\bremains to be determined\b",
]

BANNED_DEBUG = [
    r"\bCounter Check\b", r"\bEqual Footing\b", r"\bnon-circular\b",
    r"\breal data row\b", r"\bAudit Note\b", r"\bFULLY_VERIFIED\b",
    r"Coord check:",
]

BANNED_PRIOR_ERRORS = [
    r"\bpre-registered\b", r"\bcalibration error\b",
    r"explicit-solvent Amber14", r"Amber14/TIP3P",
    r"\bconfirmed benign\b", r"healthy hemizygous males",
    r"57\.1th", r"57\.2th", r"97\.1th", r"98\.2th", r"93\.3th", r"89\.8th", r"77\.4th", r"90\.2th",
    r"54\.8th", r"74\.3th", r"78\.1th", r"97\.5th", r"99\.6th",
    r"ColabFold\s+v?1\.5\.5",
    r"5,480\s*U/L", r"7,692\s*U/L", r"3,900\s*U/L",
    r"\b838\b", r"seven families", r"7 families", r"46 Ulm",
    r"\b12,188\b", r"3,864", r"c\.9527A>G", r"REVEL score \(0\.140\)",
    r"\bODbL 1\.0\b", r"ucsc_v4_3/hub\.txt", r"ucsc_v4_9/hub\.txt", r"ucsc_v4_11/hub\.txt", r"ucsc_v4_12/hub\.txt", r"ucsc_v4_13/hub\.txt", r"ucsc_v4_14/hub\.txt",
    r"four donor gains, two acceptor gains", r"required companion rule",
    r"eliminates gnomAD circularity", r"0\.0048",
    r"\bzero downward\b", r"unidirectional isoform score inflation",
    r"Pure 3D apo", r"pure 3D apo",
    r"\bPP3_Strong\b", r"\bTable S3b\b", r"\bTable S4b\b",
    r"MIT ESM1b", r"MIT-licensed ESM1b",
    r"LICENSE_THIRD_PARTY_NOTICES\.txt",
    r"less-than percentile",
    r"OpenSpliceAI 0\.008", r"Pangolin 0\.194",
    r"9D58 Ex 1-8", r"-checkSettings",
    r"DMD_000123", r"DMD_000000", r"32,306,496",
    r"18\(1\):doi:",
    r"rose from 9\.5% to 30\.3%", r"Primary QC mean: 30\.3%", r"primary QC mean at 30\.3%",
    r"v4_11", r"v4_12", r"v4_13", r"v4_14", r"v4_15", r"phase15_bib", r"phase16_bib", r"phase17_bib", r"phase18_bib", r"phase19_bib", r"/Users/" + r"sebinho1",
    r"three benign flips", r"three benign AlphaMissense flips", r"matched REVEL", r"crossed zero", r"before applying PP3 or PS3",
    r"ruling out large Brier gains", r"98 non-splicing", r"[Tt]he six missed variants",
    r"alongside PM2_Supporting", r"candidate PM2_Supporting/PM4", r"plus PM2_Supporting", r"\*Alt-Text \(",
    r"\bdrscirak" + r"@googlemail\.com\b",
]

MANDATORY_METADATA_MAIN = [
    "Sebahattin Cirak, MD",
    "0009-0001-1011-2618",
    "sebahattin.cirak@uni-ulm.de",
    "Uğur Akpulat",
    "0000-0001-8126-8209",
    "Özkan Özdemir",
    "0000-0002-2647-6416",
    "Daniel Bamborschke",
    "0000-0002-9868-0184",
    "Uluç Yiş",
    "0000-0001-8355-1411",
    "Slavica Ostojić",
    "0000-0002-8979-0445",
    "Holger Thiele",
    "0000-0003-4495-4597",
    "Susanne Motameny",
    "0000-0003-1186-1108",
    "Division of Pediatric Neurology, Metabolics, and Social Pediatrics",
    "Frauensteige 10, 89075 Ulm, Germany",
    "German Center for Child and Adolescent Health (DZKJ)",
    "01GL2407A",
    "CI 218/1-1",
    "CI 218/5-1",
    "407493903",
    "Kerstin Becker",
    "Hülya-Sevcan Daimagüler",
    "CC-BY-NC-4.0",
    "MIT License",
    "CC0 1.0",
    "PolyForm Strict",
    "Johan den Dunnen",
    "SpliceVarDB",
    "Problem Solving Protocol",
    "https://github.com/drscirak-cloud/dmd-dualtrack-atlas-2026",
    "https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/",
    "https://drscirak-cloud.github.io/dmd-dualtrack-atlas-2026/ucsc_v4_16/hub.txt",
    "repaired_data/PROVENANCE_v4_16.json",
    "19-1269",
    "17-096",
]

EXCLUDED_PERSON_NAMES = [
    "Polat",
    "Karakaya",
    "Beensen",
    "Calvino",
    "Kirst",
    "Semler",
    "Altmüller",
    "Nürnberg",
]

MANDATORY_SECTIONS_MAIN = [
    "Abstract",
    "Keywords",
    "Key Points",
    "Introduction",
    "Results",
    "Discussion",
    "Methods",
    "Data and Code Availability",
    "Acknowledgements",
    "Author Contributions",
    "Funding",
    "Conflicts of Interest",
    "Author Biographies",
    "Figure Legends",
    "References",
]


def split_sections(md_text: str) -> dict[str, str]:
    secs: dict[str, str] = {}
    cur = "Header"
    buf: list[str] = []
    for line in md_text.splitlines():
        if line.startswith("## "):
            secs[cur] = "\n".join(buf).strip()
            cur = line[3:].strip()
            buf = []
        else:
            buf.append(line)
    secs[cur] = "\n".join(buf).strip()
    return secs


def extract_sentences(text: str) -> list[str]:
    filtered: list[str] = []
    in_code = False
    for ln in text.splitlines():
        if ln.strip().startswith("```"):
            in_code = not in_code
            continue
        if in_code:
            continue
        if ln.startswith("#") or ln.strip() == "---":
            continue
        if re.match(r"^\*\*(Date|To|From|Subject|Article Type|Running Title|Manuscript Title|Manuscript|Authors?|Affiliations?|Correspondence|License|Licensing|Funding|Email|ORCID|Compliance):?\*?\*", ln.strip()):
            continue
        if ln.strip() == "Sincerely,":
            break
        filtered.append(ln)
    joined = " ".join(filtered)
    protected = re.sub(r"https?://\S+", "URL", joined)
    protected = re.sub(r"\b(et al|Fig|Figs|No|vs|Dr|Prof|Table|Tables|Eq|i\.i\.d)\.", r"\1<DOT>", protected)
    protected = re.sub(r"\bi\.i\.d\.", "iid", protected)
    protected = re.sub(r"([a-zA-Z])\.([A-Z][a-z]{2}\d)", r"\1<DOT>\2", protected)
    protected = re.sub(r"\bc\.(\d)", r"c<DOT>\1", protected)
    protected = re.sub(r"\bp\.([A-Z])", r"p<DOT>\1", protected)
    protected = re.sub(r"(\d)\.(\d)", r"\1<DOT>\2", protected)
    protected = re.sub(r"(v\d)<DOT>(\d)<DOT>(\d)", r"\1<DOT>\2<DOT>\3", protected)
    protected = re.sub(r"(v\d)<DOT>(\d)", r"\1<DOT>\2", protected)
    protected = re.sub(r"(NM_\d+)<DOT>(\d)", r"\1<DOT>\2", protected)
    protected = re.sub(r"(ENST\d+)<DOT>(\d)", r"\1<DOT>\2", protected)
    protected = re.sub(r"(NP_\d+)<DOT>(\d)", r"\1<DOT>\2", protected)
    protected = re.sub(r"(ENSG\d+)<DOT>(\d)", r"\1<DOT>\2", protected)
    protected = re.sub(r"(\.[a-z]{2,4})\b", lambda m: "<DOT>" + m.group(1)[1:], protected)
    raw = re.split(r"(?<=[.!?])\s+", protected)
    return [s.replace("<DOT>", ".").strip() for s in raw if len(s.strip().split()) >= 3]


def parse_numeric_citations_in_order(text: str) -> tuple[set[int], list[int]]:
    cited_set: set[int] = set()
    first_order: list[int] = []
    for m in re.finditer(r"\[([0-9,\-\s]+)\]", text):
        inner = m.group(1).strip()
        if not inner or not re.search(r"\d", inner):
            continue
        nums: list[int] = []
        for raw_part in inner.split(","):
            part = raw_part.strip()
            if "-" in part:
                a, b = part.split("-", 1)
                if a.strip().isdigit() and b.strip().isdigit():
                    nums.extend(range(int(a), int(b) + 1))
            elif part.isdigit():
                nums.append(int(part))
        for n in nums:
            if n not in cited_set:
                cited_set.add(n)
                first_order.append(n)
    return cited_set, first_order


def parse_supp_tables_in_order(text: str) -> list[int]:
    seen: set[int] = set()
    order: list[int] = []
    pattern = re.compile(r"\bTables?\s+(S\d+(?:(?:\s*(?:,|/|and)\s*|\s*(?:to|-)\s*)S\d+)*)")
    for m in pattern.finditer(text):
        span = m.group(1)
        range_m = re.match(r"^S(\d+)\s*(?:to|-)\s*S(\d+)$", span.strip())
        if range_m:
            nums = list(range(int(range_m.group(1)), int(range_m.group(2)) + 1))
        else:
            nums = [int(x) for x in re.findall(r"S(\d+)", span)]
        for n in nums:
            if n not in seen:
                seen.add(n)
                order.append(n)
    return order


def lint_markdown(path: Path, is_main: bool, is_response: bool = False) -> list[str]:
    text = path.read_text(encoding="utf-8")
    secs = split_sections(text)
    errors: list[str] = []

    print(f"\n================ LINT REPORT: {path.name} ================")
    if "—" in text or "–" in text:
        errors.append("Contains em-dash (—) or en-dash (–)")

    priv_hits = sorted(set(PRIVACY_RE.findall(text)))
    if priv_hits:
        errors.append(f"PRIVACY VIOLATION: Internal ID pattern matched: {priv_hits}")
    if "@uniklinik-ulm.de" in text.lower():
        errors.append("Forbidden email domain @uniklinik-ulm.de detected!")
    if ("drscirak@" + "googlemail.com") in text.lower():
        errors.append("Personal Gmail address leaked into manuscript document!")

    prose_no_refs = text.split("## References")[0]
    if is_main:
        stale_singular = [
            tok for tok in ("sole author", "The author thanks", "The author declares", "The author designed")
            if tok in prose_no_refs
        ]
        if stale_singular:
            errors.append(f"Stale single-author wording detected in multi-author manuscript: {stale_singular}")
    for excl in EXCLUDED_PERSON_NAMES:
        if excl in prose_no_refs:
            errors.append(f"Excluded person name `{excl}` detected in {path.name}!")

    if is_main:
        req_list = MANDATORY_METADATA_MAIN
    elif is_response:
        req_list = MANDATORY_METADATA_MAIN[:3]
    else:
        req_list = [
            "Sebahattin Cirak, MD", "0009-0001-1011-2618", "sebahattin.cirak@uni-ulm.de",
            "Uğur Akpulat", "Özkan Özdemir", "Daniel Bamborschke", "Uluç Yiş",
            "Slavica Ostojić", "Holger Thiele", "Susanne Motameny",
            "01GL2407A", "CI 218/1-1", "CI 218/5-1", "407493903",
        ]
    for req in req_list:
        if req not in text:
            errors.append(f"Missing mandatory metadata: `{req}`")

    if not is_response:
        for pat in BANNED_WORDS:
            hits = re.findall(pat, prose_no_refs, flags=re.IGNORECASE)
            if hits:
                errors.append(f"Banned cliche/buzzword `{pat}`: {hits}")
        for pat in BANNED_CAVEATS:
            hits = re.findall(pat, prose_no_refs, flags=re.IGNORECASE)
            if hits:
                errors.append(f"Defensive caveat `{pat}`: {hits}")
        for pat in BANNED_DEBUG:
            hits = re.findall(pat, prose_no_refs, flags=re.IGNORECASE)
            if hits:
                errors.append(f"Internal debug artifact `{pat}`: {hits}")
        for pat in BANNED_PRIOR_ERRORS:
            hits = re.findall(pat, prose_no_refs, flags=re.IGNORECASE)
            if hits:
                errors.append(f"Peer-review regression `{pat}`: {hits}")
    else:
        for pat in (r"LICENSE_THIRD_PARTY_NOTICES\.txt", r"/Users/" + r"sebinho1"):
            if re.search(pat, text):
                errors.append(f"Forbidden token `{pat}` in Response!")

    if is_main:
        for ms in MANDATORY_SECTIONS_MAIN:
            if ms not in secs:
                errors.append(f"Missing mandatory Briefings in Bioinformatics section `## {ms}`")

        abs_txt = secs.get("Abstract", "")
        abs_w = len([w for w in abs_txt.split() if w != "---"])
        if abs_w > 250:
            errors.append(f"Abstract exceeds 250-word limit ({abs_w} > 250)")

        kw_txt = secs.get("Keywords", "").replace("---", "").strip()
        kw_items = [k.strip() for k in kw_txt.split(";") if k.strip()]
        print(f"  Keywords count: {len(kw_items)} (BiB limit: 3-6)")
        if not (3 <= len(kw_items) <= 6):
            errors.append(f"Keywords must be 3-6 items for BiB (found {len(kw_items)}: {kw_items})")

        kp_lines = [ln.strip()[2:].strip() for ln in secs.get("Key Points", "").splitlines() if ln.strip().startswith("- ")]
        if not (3 <= len(kp_lines) <= 5):
            errors.append(f"Key Points must have 3-5 bullets (found {len(kp_lines)})")
        for idx_k, kp in enumerate(kp_lines, 1):
            kw = len(kp.split())
            if kw > 25:
                errors.append(f"Key Point #{idx_k} too long ({kw} words > 25): {kp}")

        body_secs = ["Introduction", "Results", "Discussion", "Methods"]
        body_text = "\n\n".join(secs.get(s, "") for s in body_secs)
        for s in ["Abstract", "Key Points", *body_secs, "Figure Legends"]:
            w = len([tok for tok in secs.get(s, "").split() if tok != "---"])
            print(f"  Section `{s}`: {w} words")
        total_body_words = len([tok for tok in body_text.split() if tok != "---"])
        print(f"  TOTAL Main Body (Intro+Results+Discussion+Methods): {total_body_words} words (limit 2,000-5,000; target <= 4,900)")
        if total_body_words > 4900 or total_body_words < 2000:
            errors.append(f"Main body out of 2,000-4,900 range ({total_body_words})")

        prose_no_bt = "\n".join(secs.get(s, "") for s in ["Abstract", "Key Points", "Introduction", "Discussion", "Figure Legends"])
        bt_hits = re.findall(r"`[^`]+`", prose_no_bt)
        if bt_hits:
            errors.append(f"Prose contains {len(bt_hits)} backtick spans: {bt_hits[:8]}")

        sents = extract_sentences(body_text)
        lens = [len(s.split()) for s in sents]
        mean_len = sum(lens) / len(lens)
        max_len = max(lens)
        over40 = [(len(s.split()), s) for s in sents if len(s.split()) > 40]
        print(f"  Body sentences: {len(sents)} | Mean length: {mean_len:.1f} words | Max: {max_len} words | >40 words: {len(over40)}")
        for wl, st in over40:
            errors.append(f"Body sentence > 40 words ({wl} w): {st[:160]}...")

        for extra_sec in ("Abstract", "Figure Legends", "Data and Code Availability"):
            esents = extract_sentences(secs.get(extra_sec, ""))
            for st in esents:
                if len(st.split()) > 40:
                    errors.append(f"{extra_sec} sentence > 40 words ({len(st.split())} w): {st[:160]}...")

        alt_n = len(re.findall(r"^Alt text:", secs.get("Figure Legends", ""), re.M))
        print(f"  OUP 'Alt text:' blocks in Figure Legends: {alt_n}/5")
        if alt_n != 5:
            errors.append(f"Expected 5 OUP 'Alt text:' blocks, found {alt_n}")
        if "Large language model" not in secs.get("Acknowledgements", ""):
            errors.append("AI-assisted disclosure must be integrated inside ## Acknowledgements!")
        if "AI-Assisted Technologies Disclosure" in secs:
            errors.append("Standalone ## AI-Assisted Technologies Disclosure heading should be folded into ## Acknowledgements!")

        disc = secs.get("Discussion", "")
        disc_decimals = re.findall(r"\b\d+\.\d+\b", disc)
        bad_disc_nums = [d for d in disc_decimals if not re.search(rf"(?:v|NM_|ENST|NP_|4\.|CC-BY-NC-|CC0 ){re.escape(d)}", disc)]
        if bad_disc_nums:
            errors.append(f"Discussion contains decimal measurements: {bad_disc_nums}")
        else:
            print("  Discussion decimal repetition check: 0 decimal measurements repeated.")

        refs_sec = secs.get("References", "")
        ref_nums = [int(m.group(1)) for m in re.finditer(r"^(\d+)\.\s+", refs_sec, re.M)]
        expected_list = list(range(1, len(ref_nums) + 1))
        cited_set, ref_first_order = parse_numeric_citations_in_order(body_text + "\n" + secs.get("Data and Code Availability", ""))
        uncited = sorted(set(expected_list) - cited_set)
        dangling = sorted(cited_set - set(expected_list))
        print(f"  References count: {len(ref_nums)} | Cited: {len(cited_set)} | Strict sequential: {ref_first_order == expected_list}")
        if len(ref_nums) != 51:
            errors.append(f"Expected 51 references, found {len(ref_nums)}")
        if uncited:
            errors.append(f"Uncited references in References list: {uncited}")
        if dangling:
            errors.append(f"Dangling citations not in References list: {dangling}")
        if ref_first_order != expected_list:
            errors.append(f"References NOT in strict sequential order of first appearance! Got: {ref_first_order}")

        supp_search_text = "\n\n".join(secs.get(s, "") for s in ["Introduction", "Results", "Discussion", "Methods", "Data and Code Availability"])
        supp_order = parse_supp_tables_in_order(supp_search_text)
        expected_supp = list(range(1, 18))
        print(f"  Supplementary Tables first-appearance order: {supp_order} (strict 1..17: {supp_order == expected_supp})")
        if supp_order != expected_supp:
            errors.append(f"Supplementary Tables NOT in strict sequential order 1..17! Got: {supp_order}")
    else:
        sents = extract_sentences(text)
        lens = [len(s.split()) for s in sents]
        over40 = [(len(s.split()), s) for s in sents if len(s.split()) > 40]
        w_supp = len(re.findall(r"\b[\w'-]+\b", text))
        print(f"  Total words: {w_supp} | Mean sentence: {sum(lens)/len(lens):.1f} | Max: {max(lens)} | >40 words: {len(over40)}")
        if not is_response:
            for wl, st in over40:
                errors.append(f"Sentence > 40 words ({wl} w): {st[:160]}...")
        if path.name.startswith("DMD_DualTrack_v4_16_Supplementary_Notes"):
            supp_refs = set(parse_supp_tables_in_order(text))
            missing_s = sorted(set(range(1, 18)) - supp_refs)
            extra_s = sorted(supp_refs - set(range(1, 18)))
            print(f"  Supplementary Notes referenced Table S numbers: {sorted(supp_refs)}")
            if missing_s or extra_s:
                errors.append(f"Supplementary Notes Table S coverage mismatch: missing={missing_s}, extra={extra_s}")

    if errors:
        print("  [ISSUES FOUND]:")
        for e in errors:
            print(f"    - {e}")
    else:
        print("  [PASS] ZERO style, word-limit, keyword, sentence-length, privacy, Key Points, dash, metadata, sequential-ref, or sequential-table violations!")
    return errors


_INLINE_RE = re.compile(
    r"(`[^`]+`|\*\*(?:(?!\*\*).)+\*\*|(?<!\*)\*(?!\s)(?:[^*]+?)(?<!\s)\*(?!\*))"
)
_REAL_CODE_RE = re.compile(r"(/|\.py\b|\.json\b|\.gz\b|\.csv\b|\.xlsx\b|\.bb\b|\.bw\b|\.txt\b|\.sh\b|\.cff\b|\bhubCheck\b|\bpython3?\b|\buv\s|\bchrX:|\b--demo\b|\b--table\b|\b--dry-run\b)")


def _emit_run(p, text: str, bold: bool = False, italic: bool = False, code: bool = False) -> None:
    if not text:
        return
    r = p.add_run(text)
    if code and _REAL_CODE_RE.search(text):
        r.font.name = "Courier New"
        r.font.size = Pt(10)
    else:
        r.font.name = "Times New Roman"
    if bold:
        r.bold = True
    if italic:
        r.italic = True


def add_formatted_runs(p, text: str, bold: bool = False, italic: bool = False) -> None:
    pos = 0
    for m in _INLINE_RE.finditer(text):
        if m.start() > pos:
            _emit_run(p, text[pos:m.start()], bold=bold, italic=italic, code=False)
        tok = m.group(0)
        if tok.startswith("`") and tok.endswith("`"):
            _emit_run(p, tok[1:-1], bold=bold, italic=italic, code=True)
        elif tok.startswith("**") and tok.endswith("**"):
            add_formatted_runs(p, tok[2:-2], bold=True, italic=italic)
        elif tok.startswith("*") and tok.endswith("*"):
            add_formatted_runs(p, tok[1:-1], bold=bold, italic=True)
        pos = m.end()
    if pos < len(text):
        _emit_run(p, text[pos:], bold=bold, italic=italic, code=False)


def verify_docx_zero_markdown(docx_path: Path) -> None:
    doc = Document(docx_path)
    bad: list[tuple[int, str]] = []
    courier_runs = 0
    for idx, p in enumerate(doc.paragraphs, 1):
        t = p.text
        if "**" in t or "`" in t or "*" in t:
            bad.append((idx, t[:180]))
        if PRIVACY_RE.search(t):
            print(f"  [FAIL] PRIVACY VIOLATION in {docx_path.name} P{idx}!")
            sys.exit(1)
        for r in p.runs:
            if r.font.name == "Courier New":
                courier_runs += 1
    if bad:
        print(f"  [FAIL] Raw Markdown remnants found in {docx_path.name}: {len(bad)} paragraphs!")
        for idx, snippet in bad[:10]:
            print(f"    P{idx}: {snippet}")
        sys.exit(1)
    print(f"  [DOCX CLEAN] {docx_path.name}: {len(doc.paragraphs)} paragraphs, 0 raw Markdown, 0 privacy leaks, {courier_runs} genuine code/path runs.")


def export_md_to_docx(md_path: Path, docx_path: Path) -> None:
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(1.0)
        sec.bottom_margin = Inches(1.0)
        sec.left_margin = Inches(1.0)
        sec.right_margin = Inches(1.0)

    normal_style = doc.styles["Normal"]
    normal_style.font.name = "Times New Roman"
    normal_style.font.size = Pt(11.5)
    normal_style.paragraph_format.line_spacing = 1.5
    normal_style.paragraph_format.space_after = Pt(6)

    in_code = False
    for line in md_path.read_text(encoding="utf-8").splitlines():
        raw_indent = len(line) - len(line.lstrip(" "))
        s = line.strip()
        if s.startswith("```"):
            in_code = not in_code
            continue
        if in_code:
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.35)
            p.paragraph_format.line_spacing = 1.15
            p.paragraph_format.space_after = Pt(2)
            r = p.add_run(line)
            r.font.name = "Courier New"
            r.font.size = Pt(9.5)
            continue
        if not s or s == "---":
            continue
        if s.startswith("# "):
            p = doc.add_paragraph(style="Title")
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(10)
            p.paragraph_format.line_spacing = 1.15
            add_formatted_runs(p, s[2:], bold=True)
            for r in p.runs:
                r.bold = True
                r.font.size = Pt(15)
                r.font.color.rgb = RGBColor(15, 23, 42)
        elif s.startswith("## "):
            p = doc.add_paragraph(style="Heading 1")
            p.paragraph_format.space_before = Pt(12)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.keep_with_next = True
            add_formatted_runs(p, s[3:], bold=True)
            for r in p.runs:
                r.bold = True
                r.font.size = Pt(13)
                r.font.color.rgb = RGBColor(15, 23, 42)
        elif s.startswith("### "):
            p = doc.add_paragraph(style="Heading 2")
            p.paragraph_format.space_before = Pt(8)
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.keep_with_next = True
            add_formatted_runs(p, s[4:], bold=True, italic=True)
            for r in p.runs:
                r.bold = True
                r.italic = True
                r.font.size = Pt(11.5)
                r.font.color.rgb = RGBColor(30, 41, 59)
        elif s.startswith("- "):
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.line_spacing = 1.35
            p.paragraph_format.space_after = Pt(4)
            if raw_indent >= 2:
                p.paragraph_format.left_indent = Inches(0.55)
            add_formatted_runs(p, s[2:])
        elif re.match(r"^\d+\.\s+", s):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.32)
            p.paragraph_format.first_line_indent = Inches(-0.32)
            p.paragraph_format.line_spacing = 1.25
            p.paragraph_format.space_after = Pt(3)
            add_formatted_runs(p, s)
            for r in p.runs:
                r.font.size = Pt(10.5)
        else:
            p = doc.add_paragraph()
            add_formatted_runs(p, s)

    doc.save(docx_path)
    print(f"[EXPORTED] {docx_path} ({docx_path.stat().st_size:,} bytes)")
    verify_docx_zero_markdown(docx_path)


def main() -> None:
    err1 = lint_markdown(MS_MD, is_main=True)
    err2 = lint_markdown(SUPP_MD, is_main=False)
    err3 = lint_markdown(COVER_MD, is_main=False) if COVER_MD.exists() else []
    err4 = lint_markdown(RESP_MD, is_main=False, is_response=True) if RESP_MD.exists() else []
    all_err = err1 + err2 + err3 + err4
    if "--export" in sys.argv:
        if all_err:
            print("\n[BLOCKED] Fix all lint issues before exporting DOCX!")
            sys.exit(1)
        export_md_to_docx(MS_MD, MS_DIR / "DMD_DualTrack_v4_16_Manuscript_BriefingsInBioinformatics.docx")
        export_md_to_docx(SUPP_MD, MS_DIR / "DMD_DualTrack_v4_16_Supplementary_Notes.docx")
        if COVER_MD.exists():
            export_md_to_docx(COVER_MD, MS_DIR / "Cover_Letter_BriefingsInBioinformatics_v4_16.docx")
        if RESP_MD.exists():
            export_md_to_docx(RESP_MD, MS_DIR / "Response_to_Panel_v4_16.docx")
    elif all_err:
        sys.exit(1)


if __name__ == "__main__":
    main()
