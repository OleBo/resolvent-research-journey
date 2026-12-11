#!/usr/bin/env python3
"""Check local Markdown links and images under docs/ and repository README."""
from __future__ import annotations
import re
from pathlib import Path
from urllib.parse import unquote, urlparse
ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
LINK = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
BAD = []
FILES = [ROOT / "README.md", *DOCS.rglob("*.md")]
for md in FILES:
    text = md.read_text(encoding="utf-8")
    for raw in LINK.findall(text):
        target = raw.strip().split()[0].strip("<>")
        if not target or target.startswith(("http://", "https://", "mailto:", "#")):
            continue
        parsed = urlparse(target)
        path = unquote(parsed.path)
        if not path:
            continue
        resolved = (md.parent / path).resolve()
        if not resolved.exists():
            BAD.append((md.relative_to(ROOT), target))
if BAD:
    for source, target in BAD:
        print(f"BROKEN: {source}: {target}")
    raise SystemExit(f"{len(BAD)} broken local link(s)")
print(f"Checked local links in {len(FILES)} Markdown files: all resolved.")
