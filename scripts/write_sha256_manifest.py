#!/usr/bin/env python3
"""Write a SHA256 manifest for all project files except Git/cache data."""
from hashlib import sha256
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "SHA256SUMS.txt"
EXCLUDE_DIRS = {".git", ".pytest_cache", "__pycache__", ".mypy_cache", ".ruff_cache"}
lines = []
for path in sorted(p for p in ROOT.rglob("*") if p.is_file() and p != MANIFEST):
    rel = path.relative_to(ROOT)
    if any(part in EXCLUDE_DIRS for part in rel.parts):
        continue
    if path.suffix in {".pyc", ".pyo"}:
        continue
    digest = sha256(path.read_bytes()).hexdigest()
    lines.append(f"{digest}  {rel.as_posix()}")
MANIFEST.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"Wrote {len(lines)} entries to {MANIFEST.relative_to(ROOT)}")
