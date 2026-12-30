"""Validate Physics Commons issue markdown formatting against strict OpenRSI gates."""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _guard import refuse_python_optimize

refuse_python_optimize()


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


def count_unescaped_dollars(text: str) -> tuple[int, int]:
    # Strip fenced code blocks and inline code spans first
    cleaned = re.sub(r"```.*?```", "", text, flags=re.S)
    cleaned = re.sub(r"`[^`]*`", "", cleaned)
    # Count $$ pairs first, remove them, then count single $
    dd = len(re.findall(r"(?<!\\)\$\$", cleaned))
    cleaned2 = re.sub(r"(?<!\\)\$\$", "", cleaned)
    sd = len(re.findall(r"(?<!\\)\$", cleaned2))
    return dd, sd


def validate(md_path: Path, ref_json_path: Path, expected_sha: str | None = None) -> None:
    body = md_path.read_text(encoding="utf-8")
    lines = body.splitlines()

    # Exact 18 ### headers, zero #### or nested ###
    headers = [l for l in lines if l.startswith("### ")]
    sub4 = [l for l in lines if l.startswith("####")]
    nested = [l for l in lines if re.match(r"^\s+###\s", l) or re.match(r"^>\s*###\s", l)]
    assert len(headers) == 18, f"Expected 18 '### ' headers, got {len(headers)}: {headers}"
    assert headers == EXPECTED_HEADERS, f"Header order mismatch:\n  got: {headers}\n  exp: {EXPECTED_HEADERS}"
    assert len(sub4) == 0, f"Found #### headers: {sub4}"
    assert len(nested) == 0, f"Found nested ### headers: {nested}"

    # Zero blockquote math blocks
    assert "> ```math" not in body, "Found forbidden '> ```math' block"

    # Balanced $$ and $
    dd, sd = count_unescaped_dollars(body)
    assert dd % 2 == 0, f"Unbalanced $$ count: {dd}"
    assert sd % 2 == 0, f"Unbalanced $ count: {sd}"

    # Byte-exact tail match for Contributors, Confirmation, Credit consent from _ref_11303.json
    ref_body = json.loads(ref_json_path.read_text(encoding="utf-8"))["body"]

    def extract_sec(src: str, hdr: str) -> str:
        idx = src.index(hdr)
        nxt = src.find("\n### ", idx + len(hdr))
        return src[idx:] if nxt == -1 else src[idx:nxt + 1]

    for hdr in ["### Contributors", "### Confirmation", "### Credit consent"]:
        got = extract_sec(body, hdr)
        exp = extract_sec(ref_body, hdr)
        assert got == exp, f"Byte-exact mismatch in {hdr}:\nGOT: {got!r}\nEXP: {exp!r}"

    # Full 40-char SHA check if provided
    if expected_sha is not None:
        assert re.fullmatch(r"[0-9a-f]{40}", expected_sha), f"Invalid 40-char SHA: {expected_sha}"
        assert expected_sha in body, f"40-char SHA {expected_sha} missing from issue body"

    # Zero forbidden leaks
    for bad in ["answer" + "_keys", "physics-commons/aud" + "it", "pscratch/sd/x"]:
        assert bad not in body, f"Leak hit in issue body: {bad}"

    print(f"ISSUE_MD_OK | headers={len(headers)} | $$={dd} | $={sd} | tail=BYTE_EXACT")


if __name__ == "__main__":
    p = Path(sys.argv[1])
    ref = Path(sys.argv[2])
    sha = sys.argv[3] if len(sys.argv) > 3 else None
    validate(p, ref, sha)
