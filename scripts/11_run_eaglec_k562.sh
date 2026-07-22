#!/usr/bin/env bash
#SBATCH --account=def-audginny          # edit, or submit with: sbatch --account=<acct>
#SBATCH --job-name=k562-eaglec
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x-%j.out
# =============================================================================
#  11_run_eaglec_k562.sh — EagleC 2.1.1 SV calling for K562 (SLURM job, CPU).
#
#  Prerequisite: 10_eaglec_setup_login.sh (env 'eaglec' + EagleC2-models present).
#  Offline-safe: the .keras models and the gap-masks (shipped inside the pip
#  package) are all that predictSV needs — no downloads during the job.
#
#  Genome-wide on purpose: translocations INTO chr1 require the partner
#  chromosomes to be analysed too. This is the slow part on CPU (a GPU A100
#  build is much faster — see README).
#
#  Output:  $K562_DIR/K562.SV.txt   (6-col NeoLoopFinder format)
#  Then:    sbatch scripts/03_run_k562.sh   -> chr1 neo-loops
# =============================================================================
set -euo pipefail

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
export PYENSEMBL_CACHE_DIR="$PYENSEMBL_DIR"
conda activate eaglec
cd "$K562_DIR"
NP="${SLURM_CPUS_PER_TASK:-8}"
MODELS="$K562_DIR/EagleC2-models"

# 1) predictSV -> K562.SV_calls.txt (13 columns)
predictSV --mcool "$K562_MCOOL" --resolutions 5000,10000,25000 \
          -O K562 -g "$GENOME" --balance-type ICE --cpu -p "$NP" \
          --model-path "$MODELS"

# 2) reformat to the 6-column NeoLoopFinder format: chrA chrB orient pos1 pos2 type
reformatSV --input-file K562.SV_calls.txt -O K562.SV.txt

echo ">> SV list ready: $K562_DIR/K562.SV.txt ($(wc -l < K562.SV.txt | tr -d ' ') genome-wide SVs)"
echo ">> Next:  sbatch scripts/03_run_k562.sh   (CNV already done -> chr1 neo-loops)"
