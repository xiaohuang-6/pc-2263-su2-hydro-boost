#!/usr/bin/env python3
"""Validate ISSUE_DRAFT.md format, 18 headers, math delimiters, tail, leaks, pyc, and URLs."""
import json
import pathlib
import re
import sys
import urllib.error
import urllib.request

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from _guard import refuse_optimize

refuse_optimize()

ROOT = pathlib.Path(__file__).resolve().parents[1]
REF_PATH = pathlib.Path("/pscratch/sd/x/xhuang6/physics-commons/gradeB_100/_ref_11303.json")

EXPECTED_HEADERS = [
    "### Problem",
    "### Which open part does this address?",
    "### Earlier submissions this builds on",
    "### Result",
    "### Claim",
    "### Checker verdict",
    "### Materials",
    "### AI trajectory",
    "### Sources used",
    "### Tools used",
    "### AI models and settings",
    "### Harness",
    "### Approximate AI working time",
    "### Tokens or cost",
    "### Contributors",
    "### Notes",
    "### Confirmation",
    "### Credit consent",
]

LEAK_PATTERNS = [
    r"/global/homes/",
    r"/pscratch/sd/",
    r"answer_keys",
    r"LOGIN_TOKEN|gho_[A-Za-z0-9]{10,}|ghp_[A-Za-z0-9]{10,}",
    r"xhuang6@|lbl\.gov",
]


def check_math_balanced(text: str):
    # Remove fenced code blocks and inline code spans first
    cleaned = re.sub(r"```.*?```", "", text, flags=re.S)
    cleaned = re.sub(r"`[^`\n]+`", "", cleaned)
    # Count $$ delimiters
    dd = cleaned.count("$$")
    if dd % 2 != 0:
        return False, f"unbalanced $$ count={dd}"
    no_dd = cleaned.replace("$$", "")
    # Count unescaped single $
    singles = len(re.findall(r"(?<!\\)\$", no_dd))
    if singles % 2 != 0:
        return False, f"unbalanced $ count={singles}"
    return True, f"$$={dd} (pairs={dd//2}), $={singles} (pairs={singles//2})"


def check_urls(text: str):
    urls = sorted(set(re.findall(r"https?://[^\s\)\]>\"']+", text)))
    results = []
    ok_all = True
    for u in urls:
        u = u.rstrip(".,;:")
        if "orcid.org" in u:
            results.append({"url": u, "status": "SKIPPED_BOT_403"})
            continue
        req = urllib.request.Request(u, method="HEAD", headers={"User-Agent": "Mozilla/5.0"})
        try:
            with urllib.request.urlopen(req, timeout=12) as resp:
                code = resp.getcode()
        except urllib.error.HTTPError as e:
            if e.code in (403, 405):
                req2 = urllib.request.Request(u, method="GET", headers={"User-Agent": "Mozilla/5.0"})
                try:
                    with urllib.request.urlopen(req2, timeout=12) as resp2:
                        code = resp2.getcode()
                except urllib.error.HTTPError as e2:
                    code = e2.code
                except Exception as ex:
                    code = str(ex)
            else:
                code = e.code
        except Exception as ex:
            code = str(ex)
        ok = (code == 200)
        if not ok:
            ok_all = False
        results.append({"url": u, "status": code})
    return ok_all, results


def main():
    issue_path = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "ISSUE_DRAFT.md"
    skip_urls = "--skip-urls" in sys.argv
    text = issue_path.read_text(encoding="utf-8")

    errors = []
    headers = [l for l in text.splitlines() if l.startswith("### ")]
    if headers != EXPECTED_HEADERS:
        errors.append(f"headers mismatch: got {len(headers)} -> {headers}")

    nested = [l for l in text.splitlines() if l.startswith("#### ") or re.match(r"^\s+### ", l)]
    if nested:
        errors.append(f"nested headers found: {nested}")

    if "> ```math" in text or ">```math" in text:
        errors.append("forbidden > ```math found")

    # Byte-exact Contributors, Confirmation, Credit consent blocks vs _ref_11303.json
    if REF_PATH.is_file():
        ref_body = json.loads(REF_PATH.read_text())["body"]
        for sec in ("### Contributors", "### Confirmation", "### Credit consent"):
            def extract(s):
                i = s.index(sec)
                nxt = s.find("\n### ", i + len(sec))
                return s[i:] if nxt == -1 else s[i:nxt + 1]
            if extract(text) != extract(ref_body):
                errors.append(f"section {sec} not byte-exact vs _ref_11303.json")

    m_ok, m_msg = check_math_balanced(text)
    if not m_ok:
        errors.append(m_msg)

    # Full 40-char SHA check in Materials
    shas = re.findall(r"\b[0-9a-f]{40}\b", text)
    if not shas:
        errors.append("no 40-char git SHA found")

    # Repo hygiene: zero pyc, zero pdf/tex/official files, zero leaks across repo
    pyc_count = sum(1 for _ in ROOT.rglob("*.pyc")) + sum(1 for _ in ROOT.rglob("*.pyo"))
    bad_ext = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*") if p.is_file() and p.suffix.lower() in (".pdf", ".tex")]
    leak_hits = []
    for p in ROOT.rglob("*"):
        if not p.is_file() or ".git" in p.parts or p.parts[-2:] == ("slurm", p.name) and p.suffix in (".out", ".err"):
            continue
        if p.name == "validate_issue.py" or p.name == "manifest.json":
            continue
        try:
            s = p.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        # Allow exact REF_PATH reference inside validate_issue.py (already skipped) and slurm scripts referencing $REPO
        if "slurm" in p.parts:
            continue
        for pat in LEAK_PATTERNS:
            if re.search(pat, s):
                leak_hits.append(f"{p.relative_to(ROOT)}:{pat}")
    if pyc_count != 0:
        errors.append(f"PYC_COUNT={pyc_count}")
    if bad_ext:
        errors.append(f"forbidden redistributed files: {bad_ext}")
    if leak_hits:
        errors.append(f"LEAK_HITS={leak_hits}")

    url_res = []
    if not skip_urls:
        u_ok, url_res = check_urls(text)
        if not u_ok:
            bad = [x for x in url_res if x["status"] not in (200, "SKIPPED_BOT_403")]
            errors.append(f"non-200 URLs: {bad}")

    summary = {
        "header_count": len(headers),
        "math_check": m_msg,
        "sha40_found": shas[:3],
        "pyc_count": pyc_count,
        "forbidden_ext_files": bad_ext,
        "leak_hits": len(leak_hits),
        "url_count": len(url_res),
        "urls": url_res,
        "errors": errors,
        "passed": len(errors) == 0,
    }
    print(json.dumps(summary, indent=2))
    if errors:
        sys.exit(1)


if __name__ == "__main__":
    main()
