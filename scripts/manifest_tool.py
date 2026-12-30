#!/usr/bin/env python3
"""Build and verify SHA-256 manifest.json over repo artifacts."""
import hashlib
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from _guard import refuse_optimize

refuse_optimize()

ROOT = pathlib.Path(__file__).resolve().parents[1]
EXCLUDE_PREFIXES = (".git/", "bin/", "manifest.json", "__pycache__/")
EXCLUDE_SUFFIXES = (".pyc", ".pyo", ".out", ".err")


def collect_files(root: pathlib.Path):
    files = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if any(rel.startswith(pr) or f"/{pr}" in rel for pr in EXCLUDE_PREFIXES):
            continue
        if rel.endswith(EXCLUDE_SUFFIXES):
            continue
        files.append((rel, p))
    return files


def sha256_file(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build(root: pathlib.Path):
    entries = {}
    for rel, p in collect_files(root):
        entries[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
    manifest = {"schema": "pc2263-manifest-v1", "file_count": len(entries), "files": entries}
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(f"Built manifest.json with {len(entries)} files")


def verify(root: pathlib.Path) -> bool:
    mp = root / "manifest.json"
    if not mp.is_file():
        print("FAIL: manifest.json missing")
        return False
    manifest = json.loads(mp.read_text())
    expected = manifest.get("files", {})
    actual = {rel: {"sha256": sha256_file(p), "bytes": p.stat().st_size} for rel, p in collect_files(root)}
    ok = True
    for rel, meta in expected.items():
        if rel not in actual:
            print(f"FAIL: missing {rel}")
            ok = False
        elif actual[rel] != meta:
            print(f"FAIL: modified {rel}")
            ok = False
    for rel in actual:
        if rel not in expected:
            print(f"FAIL: unexpected extra file {rel}")
            ok = False
    if ok:
        print(f"OK: manifest.json verified ({len(expected)} files)")
    return ok


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "verify"
    root = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT
    if mode == "build":
        build(root)
    elif mode == "verify":
        if not verify(root):
            sys.exit(1)
    else:
        print("usage: manifest_tool.py [build|verify] [root]")
        sys.exit(2)


if __name__ == "__main__":
    main()
