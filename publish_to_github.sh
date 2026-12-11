#!/usr/bin/env bash
#
# Create a GitHub repository for this project and push everything to it.
#
#   Usage:   ./publish_to_github.sh [repo-name] [public|private]
#   Default: ./publish_to_github.sh weil-positivity-inverse public
#
# Run this from the folder holding the downloaded files. If the download arrived
# flat (no code/ data/ figures/ subdirectories, which is what the chat export
# gives you), the script rebuilds that structure before committing.
#
# Requirements:
#   git                                     https://git-scm.com
#   gh  (GitHub CLI, authenticated)         https://cli.github.com
#       authenticate once with:  gh auth login
#
# If you would rather not install gh, see the MANUAL FALLBACK at the bottom.

set -euo pipefail

REPO_NAME="${1:-weil-positivity-inverse}"
VISIBILITY="${2:-public}"
DESCRIPTION="Finite-window Weil positivity as an inverse problem: numerical experiments, with code and paper."

say()  { printf '\n\033[1m==> %s\033[0m\n' "$*"; }
fail() { printf '\n\033[31merror: %s\033[0m\n' "$*" >&2; exit 1; }

# ---------------------------------------------------------------- checks ----
say "Checking prerequisites"

command -v git >/dev/null 2>&1 || fail "git is not installed."
command -v gh  >/dev/null 2>&1 || fail "GitHub CLI (gh) is not installed. See https://cli.github.com, or use the manual fallback at the bottom of this script."

gh auth status >/dev/null 2>&1 || fail "gh is not authenticated. Run: gh auth login"

case "$VISIBILITY" in
  public|private) ;;
  *) fail "Visibility must be 'public' or 'private', got '$VISIBILITY'." ;;
esac

# The chat download may deliver every file flat, with no subdirectories.
# Rebuild the expected layout if that has happened.
if [ ! -f code/weil.py ] && [ -f weil.py ]; then
  say "Flat layout detected - rebuilding code/, data/ and figures/"
  mkdir -p code data figures
  for f in weil.py part*.py make_figures.py requirements.txt; do
    [ -f "$f" ] && mv "$f" code/
  done
  for f in *.npy; do
    [ -f "$f" ] && mv "$f" data/
  done
  for f in fig*.png; do
    [ -f "$f" ] && mv "$f" figures/
  done
  printf '  code/     %s files\n' "$(ls code 2>/dev/null | wc -l | tr -d ' ')"
  printf '  data/     %s files\n' "$(ls data 2>/dev/null | wc -l | tr -d ' ')"
  printf '  figures/  %s files\n' "$(ls figures 2>/dev/null | wc -l | tr -d ' ')"
fi

MISSING=""
for f in README.md paper.tex Finite-Window-Weil-Positivity.pdf code/weil.py; do
  [ -f "$f" ] || MISSING="$MISSING  $f\n"
done
if [ -n "$MISSING" ]; then
  printf '\n\033[31mMissing expected files:\033[0m\n'
  printf "$MISSING"
  printf '\nFiles in the current directory:\n'
  ls -1 | sed 's/^/  /'
  fail "Run this script from the folder containing the downloaded files."
fi

say "Prerequisites OK. Repository: $REPO_NAME ($VISIBILITY)"

# ------------------------------------------------------------ housekeeping --
say "Writing .gitignore and LICENSE"

cat > .gitignore <<'EOF'
__pycache__/
*.pyc
.ipynb_checkpoints/
.DS_Store

# LaTeX build artefacts (paper.tex and the built PDF are tracked)
*.aux
*.log
*.out
*.toc
*.fls
*.fdb_latexmk
*.synctex.gz
EOF

if [ ! -f LICENSE ]; then
  YEAR=$(date +%Y)
  cat > LICENSE <<EOF
MIT License

Copyright (c) $YEAR Tuomas Peronvuo

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
EOF
fi

# --------------------------------------------------------------- git init ---
say "Initialising repository"

git init -q
git branch -M main

# Only set identity locally if the user has no global one configured.
git config user.name  >/dev/null 2>&1 || git config user.name  "Tuomas Peronvuo"
git config user.email >/dev/null 2>&1 || git config user.email "$(gh api user --jq '.email // empty' 2>/dev/null || echo 'tuomas@example.com')"

git add -A
git -c core.pager=cat status --short

git commit -q -m "Finite-window Weil positivity as an inverse problem

Numerical experiments on the semilocal Weil quadratic form, with the paper,
all scripts, cached zeta zeros and figures.

Contents:
  paper.tex, Finite-Window-Weil-Positivity.pdf  the write-up
  code/weil.py                                  shared machinery
  code/partA..partI                             one script per section
  code/make_figures.py                          the three figures
  data/zeta_zeros.npy                           1000 cached zeta zeros
  figures/                                      generated figures"

say "Creating GitHub repository and pushing"

gh repo create "$REPO_NAME" \
  --"$VISIBILITY" \
  --source=. \
  --remote=origin \
  --description "$DESCRIPTION" \
  --push

URL=$(gh repo view --json url --jq .url)

# -------------------------------------------------------------- metadata ----
say "Adding repository topics"
gh repo edit --add-topic number-theory \
             --add-topic riemann-hypothesis \
             --add-topic experimental-mathematics \
             --add-topic semidefinite-programming \
             --add-topic reproducible-research >/dev/null 2>&1 || \
  printf 'note: could not set topics (non-fatal)\n'

say "Done"
cat <<EOF

  Repository:  $URL
  Paper:       $URL/blob/main/Finite-Window-Weil-Positivity.pdf
  Code:        $URL/tree/main/code

  Suggested next steps:
    - Check the PDF renders in GitHub's viewer (click the paper link above).
    - Tag a release if you want a citable snapshot:
        gh release create v1.0 --title "v1.0" --notes "Initial release"
    - For a DOI, connect the repo to Zenodo and re-tag.

EOF

# ----------------------------------------------------------------------------
# MANUAL FALLBACK (no GitHub CLI)
#
#   1. Create an empty repository on github.com (no README, no .gitignore).
#   2. From this directory:
#
#        git init
#        git branch -M main
#        git add -A
#        git commit -m "Finite-window Weil positivity as an inverse problem"
#        git remote add origin https://github.com/<you>/<repo>.git
#        git push -u origin main
#
# ----------------------------------------------------------------------------
