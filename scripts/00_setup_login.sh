#!/usr/bin/env bash
# =============================================================================
#  00_setup_login.sh — ONE-TIME SETUP. Run on the LOGIN node (needs internet).
#
#  On Narval (and most Alliance clusters): LOGIN nodes have internet, COMPUTE
#  nodes do NOT. Everything that downloads (Miniforge, conda env, data, caches)
#  must happen here, on the login node.
#
#  Installs:
#    1. Miniforge  -> $SOFT/miniforge3
#    2. conda env 'neoloop' (validated pins: cooler 0.9.x, setuptools<80, ...)
#    3. Data: K562 Hi-C (~7.4 GB) + SK-N-MC smoke dataset
#    4. pyensembl release-110 cache (compute nodes can't fetch it later)
#
#  Usage:   export NEOLOOP_HOME=/path/to/neoloop-k562-pilot
#           bash scripts/00_setup_login.sh
# =============================================================================
set -uo pipefail

# --- locate repository config -------------------------------------------------
if [ -z "${NEOLOOP_HOME:-}" ]; then
  NEOLOOP_HOME="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")/.." 2>/dev/null && pwd)"
fi
if [ ! -f "${NEOLOOP_HOME:-/nonexistent}/config.sh" ]; then
  echo "ERROR: config.sh not found. Set NEOLOOP_HOME to the repo path:" >&2
  echo "       export NEOLOOP_HOME=/path/to/neoloop-k562-pilot" >&2
  exit 1
fi
export NEOLOOP_HOME
source "$NEOLOOP_HOME/config.sh"

mkdir -p "$SOFT" "$HIC_DIR" "$SMOKE_DIR" "$K562_DIR" "$PYENSEMBL_DIR"

# --- 1) Miniforge -------------------------------------------------------------
if [ ! -d "$SOFT/miniforge3" ]; then
  echo ">> Installing Miniforge into $SOFT/miniforge3"
  curl -L -o "$SOFT/miniforge.sh" \
    "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
  bash "$SOFT/miniforge.sh" -b -p "$SOFT/miniforge3"
  rm -f "$SOFT/miniforge.sh"
fi
source "$SOFT/miniforge3/etc/profile.d/conda.sh"
unset PYTHONPATH                    # Narval's StdEnv sets PYTHONPATH, which breaks conda
conda config --add channels bioconda        >/dev/null 2>&1 || true
conda config --add channels conda-forge      >/dev/null 2>&1 || true
conda config --set channel_priority strict   >/dev/null 2>&1 || true

# --- 2) NeoLoopFinder environment (validated recipe) --------------------------
# WHY these pins:
#   cooler 0.9.x   -> cooler >=0.10 removed `from cooler import balance` (ImportError in neoloop)
#   setuptools<80  -> restores pkg_resources (removed in setuptools 80+), needed by pyensembl
if ! conda env list | grep -q '/neoloop$'; then
  echo ">> Creating conda env 'neoloop'"
  mamba create -y -n neoloop "cooler>=0.9,<0.10" matplotlib pyensembl pybigwig \
        intervaltree rpy2 r-mgcv scikit-learn=1.1.2 joblib=1.1.0 "pomegranate<=0.14.8"
fi
conda activate neoloop
pip install -q -U neoloop TADLib eaglec
pip install -q "setuptools<80"
echo ">> 'neoloop' env ready:  $(python -c 'import cooler,neoloop; print("cooler",cooler.__version__)')"

# --- 3) Data (login node = fast, stable connection) ---------------------------
echo ">> K562 Hi-C (~7.4 GB) -> $K562_MCOOL   (resumable)"
[ -f "$K562_MCOOL" ] || curl -L -C - -o "$K562_MCOOL" "$K562_MCOOL_URL"

echo ">> SK-N-MC smoke dataset -> $SMOKE_DIR"
[ -f "$SMOKE_DIR/SKNMC.mcool" ]         || curl -L -o "$SMOKE_DIR/SKNMC.mcool"         "$SKNMC_MCOOL_URL"
[ -f "$SMOKE_DIR/SKNMC.EagleC.SV.txt" ] || curl -L -o "$SMOKE_DIR/SKNMC.EagleC.SV.txt" "$SKNMC_SV_URL"

# --- 4) Pre-load pyensembl cache (compute nodes have no internet) -------------
export PYENSEMBL_CACHE_DIR="$PYENSEMBL_DIR"
pyensembl install --release 110 --species homo_sapiens \
  || echo "(pyensembl: re-run if a later step complains)"

echo ""
echo ">> Setup complete under $BASE"
echo "   Check :  conda activate neoloop && cooler ls $K562_MCOOL"
echo "   Next  :  bash scripts/01_smoke_test.sh      # validate the chain on SK-N-MC (login)"
