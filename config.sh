#!/usr/bin/env bash
# =============================================================================
#  config.sh — shared configuration for the NeoLoopFinder K562 pilot.
#
#  EDIT THIS FILE for your cluster, account and paths. It is sourced by every
#  script in scripts/. Do NOT add `set -e` here (it is only variable definitions).
#
#  All values can also be overridden from the environment, e.g.:
#      ACCOUNT=rrg-audginny BASE=$SCRATCH/neoloop bash scripts/00_setup_login.sh
# =============================================================================

# --- SLURM -------------------------------------------------------------------
ACCOUNT="${ACCOUNT:-def-audginny}"          # sbatch --account (def-*  or  rrg-* for higher priority)

# --- Working location --------------------------------------------------------
# Absolute path on a LARGE filesystem (Lustre /lustre06/... or $SCRATCH).
# Software and data live here; this can be different from where the repo is cloned.
BASE="${BASE:-/lustre06/project/6070409/ekabongo/Analyse_FH/Test1}"
SOFT="$BASE/software"                        # Miniforge + conda environments
DATA="$BASE/data"                            # hic/  smoke/  k562/  pyensembl/

# --- Analysis knobs ----------------------------------------------------------
GENOME="${GENOME:-hg38}"
ENZYME="${ENZYME:-MboI}"    # 4DN K562 is assumed MboI. DpnII is equivalent (same ^GATC site).
                            # VERIFY the enzyme of your own .mcool and change if needed.
RES="${RES:-25000}"         # Working resolution. CNV is corrected ONLY at this resolution (validated).

# --- Public data URLs --------------------------------------------------------
# K562 in situ Hi-C (~7.4 GB), 4DN Open Data on AWS (accession 4DNFI18UHVRO):
K562_MCOOL_URL="https://4dn-open-data-public.s3.amazonaws.com/fourfront-webprod/wfoutput/230ad652-0232-47f2-97ef-296c7a040bd9/4DNFI18UHVRO.mcool"
# SK-N-MC smoke-test dataset (NeoLoopFinder tutorial, X. Wang's Dropbox):
SKNMC_MCOOL_URL="https://www.dropbox.com/s/tuhhrecipkp1u8k/SKNMC-MboI-allReps-filtered.mcool?dl=1"
SKNMC_SV_URL="https://www.dropbox.com/s/g1wa799wgwta9p4/SK-N-MC.EagleC.txt?dl=1"

# --- Tool reference / model hosts (needed on the LOGIN node only) -------------
NLF_REFS="http://3dgenome.fsm.northwestern.edu/neoLoopFinder"     # hg38 refs for calculate-cnv
PEAKACHU_BASE="http://3dgenome.fsm.northwestern.edu/peakachu"     # neoloop-caller loop models
EAGLEC_MODELS_URL="https://www.jianguoyun.com/p/DWhJeUsQh9qdDBjVpoEGIAA"  # EagleC2-models.zip (manual DL)

# --- Derived paths (do not edit) ---------------------------------------------
HIC_DIR="$DATA/hic"
SMOKE_DIR="$DATA/smoke"
K562_DIR="$DATA/k562"
PYENSEMBL_DIR="$DATA/pyensembl"
K562_MCOOL="$HIC_DIR/K562.mcool"
