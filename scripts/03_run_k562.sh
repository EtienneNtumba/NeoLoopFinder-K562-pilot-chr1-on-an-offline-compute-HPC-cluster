#!/usr/bin/env bash
#SBATCH --account=def-audginny          # overridden when submitted via 02_precache_login.sh
#SBATCH --job-name=nlf-k562
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x-%j.out
# =============================================================================
#  03_run_k562.sh — K562 chr1 pilot (SLURM job; COMPUTE node is offline).
#
#  Submit AFTER 02_precache_login.sh (which primes every cache). Never run this
#  with `bash` on the login node — it is a compute job -> use sbatch.
#
#   [A] CNV correction @ RES  — VALIDATED (same chain as the SK-N-MC smoke test).
#       Heavy, network-free (refs pre-cached). ALWAYS runs. Idempotent via a
#       sentinel (.k562_cnv_done): re-running skips it.
#   [B] chr1 neo-loops        — only if a SV list exists at $K562_DIR/K562.SV.txt
#       (6 cols: chrA chrB orientation pos1 pos2 type). Filter chr1 -> assemble
#       -> neoloop-caller, fully offline (Peakachu models pre-cached, --nproc 1).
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
export PYENSEMBL_CACHE_DIR="$PYENSEMBL_DIR"
NP="${SLURM_CPUS_PER_TASK:-8}"

WORK="$K562_DIR"; mkdir -p "$WORK/.cache"; cd "$WORK"
COOL="$K562_MCOOL"
die(){ echo ">>> ERROR: $*" >&2; exit 1; }

echo "=================================================================="
echo ">>> K562 pilot started : $(date)  |  host $(hostname)  |  $NP cores"
echo ">>> WORK=$WORK"
echo "=================================================================="
[ -f "$COOL" ] || die "K562.mcool not found ($COOL) — run 00_setup_login.sh."
conda activate neoloop || die "conda env 'neoloop' not found."

# ---------------------------------------------------------------------------
#  [A] CNV correction @ RES  (VALIDATED — no network)
# ---------------------------------------------------------------------------
if [ -f "$WORK/.k562_cnv_done" ]; then
  echo ">>> [A] CNV already corrected (sentinel present) -> skipping."
else
  echo ">>> [A] CNV correction @ ${RES} — start $(date)"
  calculate-cnv -H "${COOL}::resolutions/${RES}" -g "$GENOME" -e "$ENZYME" \
                --output K562.CNV-profile.bedGraph                        || die "calculate-cnv"
  segment-cnv --cnv-file K562.CNV-profile.bedGraph --binsize "$RES" --ploidy 2 \
              --output K562.CNV-seg.bedGraph --nproc "$NP"                || die "segment-cnv"
  correct-cnv -H "${COOL}::resolutions/${RES}" --cnv-file K562.CNV-seg.bedGraph \
              --nproc "$NP" -f                                           || die "correct-cnv"
  touch "$WORK/.k562_cnv_done"
  echo ">>> [A] DONE : K562 matrix CNV-corrected @ ${RES}.  $(date)"
fi

# ---------------------------------------------------------------------------
#  [B] chr1 neo-loops  (needs a SV list)
# ---------------------------------------------------------------------------
SVFILE=""
if   [ -s "$WORK/K562.SV.txt" ];         then SVFILE="$WORK/K562.SV.txt"
elif [ -s "$WORK/K562.SV.neoloop.txt" ]; then SVFILE="$WORK/K562.SV.neoloop.txt"
fi

if [ -z "$SVFILE" ]; then
  echo ""
  echo ">>> [B] No SV list found (expected $WORK/K562.SV.txt)."
  echo ">>>     CNV is done; only 2 fast steps remain (assemble + neoloop-caller)."
  echo ">>>     1) Generate SVs: bash scripts/10_eaglec_setup_login.sh ; sbatch scripts/11_run_eaglec_k562.sh"
  echo ">>>        or drop your own K562 list (chrA chrB orient pos1 pos2 type) at $WORK/K562.SV.txt"
  echo ">>>     2) Re-run: sbatch scripts/03_run_k562.sh   (CNV is skipped)"
  echo ">>> JOB DONE (CNV OK) : $(date)"
  exit 0
fi

echo ">>> [B] SV list: $SVFILE"
# keep SVs touching chr1 (intra-chr1 + translocations either direction);
# robust to 'chr1'/'1' naming and to space/tab; original line is preserved.
awk '($1=="chr1"||$1=="1"||$2=="chr1"||$2=="1"){print $0}' "$SVFILE" > K562.chr1.SV.txt
N="$(wc -l < K562.chr1.SV.txt | tr -d ' ')"
echo ">>> [B] $N SVs touching chr1 -> K562.chr1.SV.txt"
[ "$N" -gt 0 ] || { echo ">>> [B] No chr1 SV — nothing to assemble. DONE: $(date)"; exit 0; }

echo ">>> [B] assemble-complexSVs @ ${RES}"
assemble-complexSVs -O K562_chr1 -B K562.chr1.SV.txt \
    --balance-type CNV --protocol insitu --nproc "$NP" \
    -H "${COOL}::resolutions/${RES}"                                     || die "assemble-complexSVs"
echo ">>> [B] assembled : $WORK/K562_chr1.assemblies.txt"

if ls "$WORK/.cache/"peakachu_v2.res${RES}.depth*.pkl >/dev/null 2>&1; then
  echo ">>> [B] neoloop-caller @ ${RES} (--nproc 1, Peakachu model cached)"
  if neoloop-caller -O K562_chr1.neo-loops.txt --assembly K562_chr1.assemblies.txt \
       --balance-type CNV --protocol insitu --prob 0.95 --nproc 1 \
       -H "${COOL}::resolutions/${RES}"; then
    echo "=================================================================="
    echo ">>> [B] DONE -> $WORK/K562_chr1.neo-loops.txt"
    echo ">>>     $(wc -l < K562_chr1.neo-loops.txt | tr -d ' ') chr1 neo-loops."
    echo "=================================================================="
  else
    echo ">>> !! neoloop-caller failed. The assembly is saved; re-run neoloop-caller"
    echo ">>>    on the LOGIN node (internet available) to finish."
  fi
else
  echo ">>> !! No Peakachu model in $WORK/.cache — run 02_precache_login.sh first."
fi
echo ">>> JOB DONE : $(date)"
