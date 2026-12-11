#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REPO_NAME="${REPO_NAME:-resolvent-research-journey}"
VISIBILITY="${1:-public}"
if [[ "$VISIBILITY" != "public" && "$VISIBILITY" != "private" ]]; then
  echo "Usage: $0 [public|private]" >&2
  exit 2
fi
if ! command -v gh >/dev/null 2>&1; then
  echo "GitHub CLI (gh) is required. Install it from https://cli.github.com/ and run 'gh auth login'." >&2
  exit 2
fi
gh auth status >/dev/null
cd "$ROOT"
if git remote get-url origin >/dev/null 2>&1; then
  echo "Remote 'origin' already exists: $(git remote get-url origin)" >&2
  echo "Refusing to overwrite an existing remote. Inspect it and push manually if appropriate." >&2
  exit 3
fi
if [[ -n "$(git status --porcelain)" ]]; then
  echo "Working tree has uncommitted changes. Commit them before publishing." >&2
  exit 4
fi
gh repo create "$REPO_NAME" "--$VISIBILITY" --source . --remote origin --push
cat <<MSG

Repository created and pushed. Next enable GitHub Pages:
  Settings -> Pages -> Build and deployment -> Source: GitHub Actions

The pages workflow will publish the MkDocs site on the next push to main.
MSG
