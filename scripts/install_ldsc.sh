#!/usr/bin/env bash
# Install the official LDSC software (github.com/bulik/ldsc, GPL-3.0) for R/02b_ldsc_official.R.
# Clones a pinned commit into external/ldsc and creates its Python 2.7 conda environment.
# Usage: bash scripts/install_ldsc.sh            (from the repository root; needs git and conda/mamba)
set -euo pipefail
LDSC_COMMIT=2fdeeb3b44379408794154993dbd6101b8946b7e   # tested commit
DEST=${LDSC_DIR:-external/ldsc}
ENV_NAME=${LDSC_ENV:-ldsc}

if [ ! -d "$DEST/.git" ]; then
  git clone https://github.com/bulik/ldsc.git "$DEST"
fi
git -C "$DEST" fetch --quiet origin
git -C "$DEST" checkout --quiet "$LDSC_COMMIT"

CONDA=$(command -v mamba || command -v conda)
if ! "$CONDA" env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
  "$CONDA" env create -n "$ENV_NAME" -f "$DEST/environment.yml"
fi
PY=$("$CONDA" run -n "$ENV_NAME" which python)
"$PY" "$DEST/ldsc.py" -h > /dev/null && echo "ldsc OK"

cat <<MSG
Add to ~/.Renviron (or export before running R):
  LDSC_DIR=$(cd "$DEST" && pwd)
  LDSC_PYTHON=$PY
MSG
