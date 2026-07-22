#!/usr/bin/env bash
# =============================================================================
#  10_eaglec_setup_login.sh — set up EagleC 2.1.1 to call K562 SVs. LOGIN node.
#
#  ⚠️  This is the ONE part of the pipeline that is NOT validated end-to-end.
#      Do it interactively, in daytime, and check each step. The CNV chain
#      (00/01/02/03) is validated; this SV-calling branch is the frontier.
#
#  EagleC 2.1.1 differs a lot from older EagleC:
#    * no `download-pretrained-models` command;
#    * models are downloaded MANUALLY (EagleC2-models.zip);
#    * predictSV uses --mcool / --resolutions / --cpu (no --hic-5k, no
#      --output-format); it writes <prefix>.SV_calls.txt (13 columns);
#    * `reformatSV` converts that to the 6-column NeoLoopFinder format.
#
#  This script builds the 'eaglec' env and fetches the models. Then submit
#  11_run_eaglec_k562.sh to produce  $K562_DIR/K562.SV.txt.
# =============================================================================
set -uo pipefail

if [ -z "${NEOLOOP_HOME:-}" ]; then
  NEOLOOP_HOME="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")/.." 2>/dev/null && pwd)"
fi
if [ ! -f "${NEOLOOP_HOME:-/nonexistent}/config.sh" ]; then
  echo "ERROR: config.sh not found. export NEOLOOP_HOME=/path/to/neoloop-k562-pilot" >&2
  exit 1
fi
export NEOLOOP_HOME
source "$NEOLOOP_HOME/config.sh"
source "$SOFT/miniforge3/etc/profile.d/conda.sh"
unset PYTHONPATH
conda config --add channels bioconda        >/dev/null 2>&1 || true
conda config --add channels conda-forge      >/dev/null 2>&1 || true
conda config --set channel_priority strict   >/dev/null 2>&1 || true

MODELS="$K562_DIR/EagleC2-models"

echo ">> [1/3] conda env 'eaglec' (python 3.10 + TensorFlow for .keras models)"
# EagleC2 models are .keras (Keras v3) -> need TF >= 2.13. We stay on TF 2.15
# (tf.keras == Keras 2.x, which reads .keras) to avoid Keras 3 surprises (TF>=2.16).
if ! conda env list | grep -q '/eaglec$'; then
  mamba create -y -n eaglec python=3.10 \
        "cooler>=0.9,<0.10" pyensembl pybigwig scikit-learn statsmodels matplotlib \
        joblib cython numba || { echo "!! env creation failed"; exit 1; }
fi
conda activate eaglec || { echo "!! could not activate 'eaglec'"; exit 1; }
pip install -q -U eaglec
pip install -q "tensorflow-cpu>=2.13,<2.16"
pip install -q "setuptools<80"

echo ">> [2/3] checking EagleC 2.1.1 commands"
if predictSV -h >/dev/null 2>&1 && reformatSV -h >/dev/null 2>&1; then
  echo "   OK  predictSV & reformatSV respond."
else
  echo "   !! predictSV/reformatSV do not run (usually a TensorFlow issue)."
  echo "      Test:  python -c 'import tensorflow as tf; print(tf.__version__)'"
fi

echo ">> [3/3] EagleC2 pretrained models ($MODELS)"
if ls "$MODELS"/*.keras >/dev/null 2>&1; then
  echo "   OK  models present ($(ls -1 "$MODELS"/*.keras | wc -l | tr -d ' ') .keras files)."
else
  echo "   .. trying automatic download (often blocked: jianguoyun is a web page, not a direct link)"
  mkdir -p "$K562_DIR"
  wget -q --tries=2 --timeout=60 -O "$K562_DIR/EagleC2-models.zip" -L "$EAGLEC_MODELS_URL" || true
  if [ -s "$K562_DIR/EagleC2-models.zip" ] && unzip -tq "$K562_DIR/EagleC2-models.zip" >/dev/null 2>&1; then
    ( cd "$K562_DIR" && unzip -oq EagleC2-models.zip )
    echo "   OK  models downloaded and extracted."
  else
    rm -f "$K562_DIR/EagleC2-models.zip"
    echo "   !! Automatic download failed. DO IT MANUALLY:"
    echo "      1) In a browser, open:  $EAGLEC_MODELS_URL"
    echo "      2) Download EagleC2-models.zip"
    echo "      3) Copy it to the cluster, e.g.:"
    echo "           scp EagleC2-models.zip <user>@narval.alliancecan.ca:$K562_DIR/"
    echo "      4) On the cluster:  cd $K562_DIR && unzip EagleC2-models.zip"
    echo "      5) Re-run this script to confirm."
    exit 0
  fi
fi

echo ""
echo ">> Ready. Generate the K562 SV list (long on CPU, but offline-safe once models are here):"
echo "     sbatch scripts/11_run_eaglec_k562.sh"
echo ">> Then get the neo-loops (CNV already done):"
echo "     sbatch scripts/03_run_k562.sh"
