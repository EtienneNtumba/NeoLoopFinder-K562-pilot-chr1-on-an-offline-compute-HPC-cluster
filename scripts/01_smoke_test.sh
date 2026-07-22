#!/usr/bin/env bash
#SBATCH --account=def-audginny          # edit, or submit with: sbatch --account=<acct>
#SBATCH --job-name=nlf-smoke
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=%x-%j.out
# =============================================================================
#  01_smoke_test.sh — validate the full NeoLoopFinder chain on SK-N-MC.
#
#  The tool downloads hg38 references + a Peakachu model on first use, and
#  COMPUTE nodes are offline. So run the FIRST time on the LOGIN node (this
#  primes the .cache); afterwards you may resubmit with sbatch.
#
#     FIRST run (login, primes cache + validates):   bash scripts/01_smoke_test.sh
#     Re-run (cache already warm):                   sbatch scripts/01_smoke_test.sh
#
#  Expected result: SKNMC.neo-loops.txt with a few hundred neo-loops.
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
conda activate neoloop
export PYENSEMBL_CACHE_DIR="$PYENSEMBL_DIR"
NP="${SLURM_CPUS_PER_TASK:-8}"

cd "$SMOKE_DIR"
COOL="SKNMC.mcool"; PFX="SKNMC"
die(){ echo ">> ERROR: $*" >&2; exit 1; }

echo ">> [1/5] calculate-cnv  (raw CNV profile @ ${RES})"
calculate-cnv -H "${COOL}::resolutions/${RES}" -g "$GENOME" -e "$ENZYME" \
              --output "${PFX}.CNV-profile.bedGraph"                       || die "calculate-cnv"

echo ">> [2/5] segment-cnv  (HMM segmentation)"
segment-cnv --cnv-file "${PFX}.CNV-profile.bedGraph" --binsize "$RES" --ploidy 2 \
            --output "${PFX}.CNV-seg.bedGraph" --nproc "$NP"               || die "segment-cnv"

echo ">> [3/5] correct-cnv  (CNV-aware matrix balancing @ ${RES} ONLY)"
correct-cnv -H "${COOL}::resolutions/${RES}" --cnv-file "${PFX}.CNV-seg.bedGraph" \
            --nproc "$NP" -f                                              || die "correct-cnv"

echo ">> [4/5] assemble-complexSVs  (rebuild rearranged neo-loci)"
assemble-complexSVs -O "$PFX" -B "${PFX}.EagleC.SV.txt" \
    --balance-type CNV --protocol insitu --nproc "$NP" \
    -H "${COOL}::resolutions/${RES}"                                      || die "assemble-complexSVs"

echo ">> [5/5] neoloop-caller  (--nproc 1 : multiprocessing triggers EOFError)"
neoloop-caller -O "${PFX}.neo-loops.txt" --assembly "${PFX}.assemblies.txt" \
    --balance-type CNV --protocol insitu --prob 0.95 --nproc 1 \
    -H "${COOL}::resolutions/${RES}"                                      || die "neoloop-caller"

echo ">> OK — $SMOKE_DIR/${PFX}.neo-loops.txt ($(wc -l < ${PFX}.neo-loops.txt | tr -d ' ') neo-loops)"
