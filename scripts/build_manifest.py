"""Build and verify deterministic SHA-256 manifest.json for PC-1618 repository."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _guard import refuse_python_optimize, repo_root, write_deterministic_json

refuse_python_optimize()


def collect_files(root: Path) -> list[Path]:
    files: list[Path] = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root)
        parts = rel.parts
        if ".git" in parts or "__pycache__" in parts:
            continue
        if rel.as_posix() == "manifest.json":
            continue
        if p.suffix in {".pyc", ".pyo", ".pdf", ".tex"}:
            raise RuntimeError(f"Forbidden file in repository: {rel}")
        files.append(p)
    return files


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build(root: Path) -> dict:
    entries = {}
    for p in collect_files(root):
        rel = p.relative_to(root).as_posix()
        entries[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    manifest = {
        "schema": "pc-manifest/1",
        "problem": "PC-1618",
        "file_count": len(entries),
        "files": entries,
    }
    write_deterministic_json(root / "manifest.json", manifest)
    return manifest


def verify(root: Path) -> dict:
    mp = root / "manifest.json"
    if not mp.exists():
        raise FileNotFoundError("manifest.json missing")
    manifest = json.loads(mp.read_text(encoding="utf-8"))
    actual = collect_files(root)
    actual_map = {p.relative_to(root).as_posix(): p for p in actual}
    expected_files = set(manifest["files"].keys())
    actual_files = set(actual_map.keys())
    if expected_files != actual_files:
        missing = sorted(expected_files - actual_files)
        extra = sorted(actual_files - expected_files)
        raise AssertionError(f"Manifest file set mismatch: missing={missing}, extra={extra}")
    for rel, meta in sorted(manifest["files"].items()):
        p = actual_map[rel]
        got_sha = sha256_file(p)
        got_bytes = p.stat().st_size
        if got_sha != meta["sha256"] or got_bytes != meta["bytes"]:
            raise AssertionError(f"Manifest mismatch on {rel}: got ({got_sha}, {got_bytes}) vs ({meta['sha256']}, {meta['bytes']})")
    return manifest


def main() -> None:
    root = repo_root()
    if len(sys.argv) > 1 and sys.argv[1] == "--verify":
        m = verify(root)
        print(f"MANIFEST VERIFY OK | {m['file_count']} files verified")
    else:
        m = build(root)
        print(f"MANIFEST BUILD OK | {m['file_count']} files indexed")


if __name__ == "__main__":
    main()
