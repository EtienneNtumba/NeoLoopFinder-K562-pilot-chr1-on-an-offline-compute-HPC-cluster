#!/usr/bin/env bash
# =============================================================================
#  02_precache_login.sh — "launch and sleep". Run on the LOGIN node.
#
#  Primes EVERYTHING the offline compute node will need, then submits the K562
#  pilot job (03_run_k562.sh) with sbatch.
#
#    1. Checks K562.mcool + the 'neoloop' env.
#    2. Into  $K562_DIR/.cache  :
#         - 3 hg38 references for calculate-cnv (npz / GC / mappability)
#         - ALL 27 Peakachu 25 kb models. neoloop-caller picks the model whose
#           "depth" matches K562's coverage (unknown ahead of time), so we cache
#           every bucket: whichever it needs will be there.
#    3. sbatch 03_run_k562.sh
#
#  Usage:   export NEOLOOP_HOME=/path/to/neoloop-k562-pilot
#           tmux new -s k562 'bash scripts/02_precache_login.sh'   # survives SSH drop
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

FAILED=0
CACHE="$K562_DIR/.cache"
JOB="$NEOLOOP_HOME/scripts/03_run_k562.sh"

echo "=================================================================="
echo ">>> K562 PRE-CACHE  ($(date))   BASE=$BASE"
echo "=================================================================="

# robust downloader: skip if present & big enough; else fetch & size-check
fetch(){ # $1=url  $2=dest  $3=min_bytes(optional)
  local url="$1" dst="$2" min="${3:-1}" name sz
  name="$(basename "$dst")"
  if [ -s "$dst" ]; then
    sz="$(stat -c%s "$dst" 2>/dev/null || echo 0)"
    if [ "$sz" -ge "$min" ]; then echo "   OK   $name (cached, $sz B)"; return 0; fi
    echo "   ~    $name too small ($sz B) -> refetch"; rm -f "$dst"
  fi
  wget -q --tries=3 --timeout=60 -O "$dst" -L "$url"
  sz="$(stat -c%s "$dst" 2>/dev/null || echo 0)"
  if [ "$sz" -ge "$min" ]; then echo "   DL   $name ($sz B)"; return 0; fi
  echo "   FAIL $name  <- $url"; rm -f "$dst"; FAILED=$((FAILED+1)); return 1
}

# --- 0) sanity ----------------------------------------------------------------
echo ">>> [0] Checks"
[ -f "$K562_MCOOL" ] || { echo "   !! K562.mcool missing ($K562_MCOOL) — run 00_setup_login.sh first."; exit 1; }
echo "   OK   K562.mcool ($(stat -c%s "$K562_MCOOL" 2>/dev/null || echo '?') B)"
conda activate neoloop 2>/dev/null || { echo "   !! env 'neoloop' missing — run 00_setup_login.sh."; exit 1; }
command -v calculate-cnv >/dev/null 2>&1 && echo "   OK   neoloop env (calculate-cnv found)" \
                                          || echo "   !! calculate-cnv missing — check 00_setup_login.sh"
[ -f "$JOB" ] || { echo "   !! $JOB not found."; exit 1; }
mkdir -p "$CACHE"

# --- 1) hg38 references for calculate-cnv -------------------------------------
echo ">>> [1] hg38 references (enzyme $ENZYME) in $CACHE"
# fast path: reuse the validated smoke cache if present (same hg38/enzyme refs)
if [ -d "$SMOKE_DIR/.cache" ]; then
  for f in "${GENOME}.${ENZYME}.npz" "${GENOME}_1kb_GC.bw" "${GENOME}_mappability_100mer.1kb.bw"; do
    [ -s "$SMOKE_DIR/.cache/$f" ] && [ ! -s "$CACHE/$f" ] && \
      cp -p "$SMOKE_DIR/.cache/$f" "$CACHE/$f" 2>/dev/null && echo "   CP   $f (from smoke cache)"
  done
fi
fetch "$NLF_REFS/${GENOME}.${ENZYME}.npz"                  "$CACHE/${GENOME}.${ENZYME}.npz"                  50000
fetch "$NLF_REFS/${GENOME}_1kb_GC.bw"                      "$CACHE/${GENOME}_1kb_GC.bw"                      50000
fetch "$NLF_REFS/${GENOME}_mappability_100mer.1kb.bw"      "$CACHE/${GENOME}_mappability_100mer.1kb.bw"      50000

# --- 2) All 25 kb Peakachu models (neoloop-caller) ----------------------------
echo ">>> [2] Peakachu ${RES} models (27 depth buckets)"
PEAKACHU_TABLE="\
5000000 5million
10000000 10million
30000000 30million
50000000 50million
100000000 100million
150000000 150million
200000000 200million
250000000 250million
300000000 300million
350000000 350million
400000000 400million
450000000 450million
500000000 500million
550000000 550million
600000000 600million
650000000 650million
700000000 700million
750000000 750million
800000000 800million
850000000 850million
900000000 900million
1000000000 1billion
1200000000 1.2billion
1400000000 1.4billion
1600000000 1.6billion
1800000000 1.8billion
2000000000 2billion"
while read -r depth label; do
  [ -n "${depth:-}" ] || continue
  fetch "$PEAKACHU_BASE/high-confidence.${label}.25kb.w5.pkl" \
        "$CACHE/peakachu_v2.res${RES}.depth${depth}.pkl" 100000
done <<< "$PEAKACHU_TABLE"

# --- 3) summary + submit ------------------------------------------------------
echo ">>> [3] Cache summary"
echo "   hg38 refs      : $(ls -1 "$CACHE/${GENOME}"* 2>/dev/null | wc -l | tr -d ' ') / 3"
echo "   Peakachu 25 kb : $(ls -1 "$CACHE"/peakachu_v2.res${RES}.depth*.pkl 2>/dev/null | wc -l | tr -d ' ') / 27"
[ "$FAILED" -gt 0 ] && echo "   !! $FAILED download(s) failed — the northwestern host can be slow; just re-run this script."

echo ">>> [3] Submitting the K562 job (sbatch)"
JOBID="$(sbatch --parsable --account="$ACCOUNT" \
                --export=ALL,NEOLOOP_HOME="$NEOLOOP_HOME" "$JOB")" \
  || { echo "   !! sbatch failed."; exit 1; }
echo "   OK   submitted job $JOBID"

cat <<EOF

==================================================================
>>> LAUNCHED — you can sleep now.
==================================================================
  Watch  :  squeue -j $JOBID
  Log    :  tail -f nlf-k562-$JOBID.out   (written in the directory you ran this script from)

  ON WAKE-UP
  ----------
  * GUARANTEED : K562 CNV-corrected matrix @ ${RES}.
  * BONUS      : $K562_DIR/K562_chr1.neo-loops.txt  (only if K562.SV.txt was present).

  If there are no neo-loops yet (no SV list this run):
    1) Generate SVs (daytime, interactive):   bash scripts/10_eaglec_setup_login.sh
                                              sbatch scripts/11_run_eaglec_k562.sh
       -> writes  $K562_DIR/K562.SV.txt
    2) Re-run the pilot (CNV is skipped):      sbatch scripts/03_run_k562.sh
==================================================================
EOF
