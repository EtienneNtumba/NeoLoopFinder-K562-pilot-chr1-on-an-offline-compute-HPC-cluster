# NeoLoopFinder K562 pilot (chr1) on an HPC cluster with offline compute nodes

By Etienne Ntumba, Zhao Lab, MBZUAI.

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
![Platform](https://img.shields.io/badge/platform-SLURM%20%2F%20Alliance%20Narval-blue)
![CNV chain](https://img.shields.io/badge/CNV%20chain-validated-brightgreen)
![EagleC](https://img.shields.io/badge/EagleC%20SV%20calling-experimental-orange)

A reproducible pipeline that detects neo-loops (chromatin loops created by genome rearrangements) on chromosome 1 of the K562 cell line, using [NeoLoopFinder](https://github.com/XiaoTaoWang/NeoLoopFinder) and [EagleC](https://github.com/XiaoTaoWang/EagleC). I built it for the Digital Research Alliance of Canada "Narval" cluster, where login nodes have internet but compute nodes do not. That one fact drives most of the design here.

The copy-number correction part is validated on the SK-N-MC tutorial dataset (about 275 neo-loops, including a chr1-to-chrX translocation neo-loop). The EagleC structural-variant (SV) calling step works but is less tested, so I marked it experimental (see [Section 9](#9-the-sv-list-eaglec-21x-experimental)).

---

## Table of contents

- [1. What is a neo-loop, and why this pipeline](#1-what-is-a-neo-loop-and-why-this-pipeline)
- [2. Pipeline overview](#2-pipeline-overview)
- [3. Offline compute nodes](#3-offline-compute-nodes)
- [4. Repository layout](#4-repository-layout)
- [5. Prerequisites](#5-prerequisites)
- [6. Configuration](#6-configuration)
- [7. Quickstart](#7-quickstart)
- [8. Step by step](#8-step-by-step)
- [9. The SV list (EagleC 2.1.x, experimental)](#9-the-sv-list-eaglec-21x-experimental)
- [10. Outputs](#10-outputs)
- [11. Design decisions and pinned versions](#11-design-decisions-and-pinned-versions)
- [12. Troubleshooting](#12-troubleshooting)
- [13. Reproducibility (Apptainer)](#13-reproducibility-apptainer)
- [14. Data sources](#14-data-sources)
- [15. Citing the tools](#15-citing-the-tools)
- [16. License and disclaimer](#16-license-and-disclaimer)

---

## 1. What is a neo-loop, and why this pipeline

Hi-C measures how often two genomic loci touch in 3D. In a normal genome those contacts follow the linear chromosome. In a cancer genome, structural variants (translocations, large deletions, duplications, inversions) join pieces of DNA that are normally far apart.

When two rearranged pieces are joined, the DNA refolds around the new junction and can form a chromatin loop that does not exist in the normal genome. That is a neo-loop. It becomes biologically important when it pulls a strong enhancer next to a gene it should not normally regulate, often an oncogene, which can switch that gene on. This is called enhancer hijacking, and it is a known driver in several cancers.

NeoLoopFinder finds neo-loops in three steps:

1. Copy-number (CNV) correction. Amplified regions produce more reads and deleted regions fewer, which distorts contact frequencies. NeoLoopFinder rebalances the Hi-C matrix with a CNV profile so that loop signal is not confounded by copy number.
2. Local reassembly. Given a list of SV breakpoints, it stitches the rearranged neighbourhoods back into "neo-assemblies" that represent the tumour's actual local genome.
3. Loop calling on the neo-assemblies, using a pretrained Peakachu model.

The SV list in step 2 comes from EagleC, a deep-learning caller that reads SVs directly from the Hi-C map.

This repository wires that together as a chromosome-1 proof of concept on K562, a chronic myelogenous leukemia line with a heavily rearranged genome, and runs it unattended on SLURM.

---

## 2. Pipeline overview

```mermaid
flowchart TD
    A["00 · setup_login<br/>Miniforge + neoloop env + data"] --> B["01 · smoke_test<br/>validate the chain on SK-N-MC"]
    B --> C["02 · precache_login<br/>cache hg38 refs + all Peakachu models"]
    C -->|sbatch| D["03 · run_k562 [A]<br/>CNV correction @ 25 kb (validated)"]
    D --> E{"K562.SV.txt present?"}
    E -->|yes| F["03 · run_k562 [B]<br/>filter chr1, assemble, neoloop-caller"]
    E -->|no| G["stop cleanly after CNV"]
    F --> K["K562_chr1.neo-loops.txt (result)"]

    subgraph SV["SV list, experimental branch"]
      H["10 · eaglec_setup_login<br/>EagleC 2.1.1 env + models"] --> I["11 · run_eaglec_k562<br/>predictSV + reformatSV"]
      I --> J["K562.SV.txt"]
    end
    J -.->|drop into K562_DIR| E
```

Two node types are used. The login node (has internet) runs the steps that download things: 00, 01 on its first run, 02, and 10. The compute node (offline, reached with `sbatch`) runs the heavy jobs: 03 and 11.

---

## 3. Offline compute nodes

On Narval, compute nodes have no internet. Several tools in this stack download things on first use:

- `calculate-cnv` fetches three hg38 reference tracks into a `./.cache` folder;
- `neoloop-caller` fetches a Peakachu model into the same `./.cache`;
- `pyensembl` fetches gene annotations;
- EagleC needs pretrained CNN models.

If any of these runs on a compute node it fails. Worse, a partial download can leave a corrupt file that then breaks every later run with an `EOFError`. So the pipeline downloads everything on the login node first (scripts 00 and 02), which makes the compute jobs fully offline. Skipping this is the usual reason a job dies partway through the night.

Two rules worth keeping in mind. Do not run a heavy step with `bash` on a login node, since it gets killed; use `sbatch`. And do not let a compute job download anything; pre-cache on the login node first.

---

## 4. Repository layout

```
neoloop-k562-pilot/
├── README.md
├── LICENSE                       # MIT
├── .gitignore                    # never commit data/models/caches/logs
├── config.sh                     # EDIT: account, paths, knobs (sourced by every script)
├── scripts/
│   ├── 00_setup_login.sh         # LOGIN  · Miniforge + 'neoloop' env + data + pyensembl cache
│   ├── 01_smoke_test.sh          # LOGIN/sbatch · validate the full chain on SK-N-MC
│   ├── 02_precache_login.sh      # LOGIN  · cache hg38 refs + all Peakachu models, then sbatch 03
│   ├── 03_run_k562.sh            # sbatch · [A] CNV correction  [B] chr1 neo-loops
│   ├── 10_eaglec_setup_login.sh  # LOGIN  · EagleC 2.1.1 env + models (experimental)
│   └── 11_run_eaglec_k562.sh     # sbatch · predictSV + reformatSV, writes K562.SV.txt (experimental)
├── containers/
│   └── neoloop.def               # Apptainer/Singularity image (reproducible alternative)
└── docs/                         # room for notes and figures
```

Data and software are not stored in the repo. They live under `$BASE` (set in `config.sh`) and are created by the scripts.

---

## 5. Prerequisites

- Access to a SLURM cluster whose login nodes have internet and a large filesystem (Lustre `/lustre06/...` or `$SCRATCH`). Written and tested on Alliance Narval.
- A valid SLURM account (`def-*` or `rrg-*`).
- About 15 GB of space for data (K562 Hi-C is roughly 7.4 GB) plus a few GB for the conda env and caches.
- Standard tools on the login node: `bash`, `curl`, `wget`, `unzip`, `git`, and `tmux` (recommended).
- No conda or Python needed beforehand; `00_setup_login.sh` installs Miniforge.

---

## 6. Configuration

Everything tunable lives in `config.sh`. At a minimum, set your account and `BASE` path:

```bash
ACCOUNT="def-audginny"                                        # your SLURM account
BASE="/lustre06/project/6070409/ekabongo/Analyse_FH/Test1"    # where software and data will live
ENZYME="MboI"     # restriction enzyme of your .mcool (4DN K562 assumed MboI; DpnII is equivalent)
RES=25000         # working resolution (leave at 25000 unless you know why)
```

Every script finds `config.sh` through the `NEOLOOP_HOME` environment variable, which is the repo path. Set it once:

```bash
export NEOLOOP_HOME=/path/to/neoloop-k562-pilot
# optional but handy: add that line to ~/.bashrc
```

`02_precache_login.sh` forwards `NEOLOOP_HOME` to the compute job for you (`sbatch --export`), so batch jobs find the config too. If you submit `03` or `11` by hand, export `NEOLOOP_HOME` in your shell first.

---

## 7. Quickstart

```bash
# clone and point NEOLOOP_HOME at it
git clone https://github.com/<your-username>/neoloop-k562-pilot.git
cd neoloop-k562-pilot
export NEOLOOP_HOME=$(pwd)

# edit config.sh (ACCOUNT, BASE), then, on the LOGIN node:
bash scripts/00_setup_login.sh        # install env + download data (~7.4 GB)
bash scripts/01_smoke_test.sh         # validate the whole chain on SK-N-MC (primes caches)

# launch the K562 pilot and walk away (survives an SSH disconnect):
tmux new -s k562 'bash scripts/02_precache_login.sh'
#   it pre-caches refs and all Peakachu models, then submits 03_run_k562.sh

# check on it later:
squeue -u $USER
tail -f nlf-k562-<jobid>.out
```

After `02` you have a CNV-corrected K562 matrix. To get neo-loops you also need a K562 SV list at `$K562_DIR/K562.SV.txt`. Generate it with the EagleC branch below, or drop in your own, then run:

```bash
sbatch scripts/03_run_k562.sh         # CNV is skipped (sentinel), goes straight to chr1 neo-loops
```

---

## 8. Step by step

### 00_setup_login.sh (LOGIN, one-time setup)
Installs Miniforge to `$SOFT/miniforge3`, creates the `neoloop` conda env with the pinned versions, downloads the K562 `.mcool` (resumable) and the SK-N-MC smoke dataset, and primes the pyensembl release-110 cache. You can re-run it; it skips whatever already exists.

### 01_smoke_test.sh (LOGIN first)
Runs the full NeoLoopFinder chain on SK-N-MC: `calculate-cnv`, `segment-cnv`, `correct-cnv`, `assemble-complexSVs`, `neoloop-caller`, all at 25 kb. Run it on the login node the first time, because it downloads the hg38 references and a Peakachu model into `$SMOKE_DIR/.cache` and writes `SKNMC.neo-loops.txt`. If this works, your environment is correct.

### 02_precache_login.sh (LOGIN, "launch and sleep")
Checks the mcool and the env, then fills `$K562_DIR/.cache` with the three hg38 references (`hg38.MboI.npz`, `hg38_1kb_GC.bw`, `hg38_mappability_100mer.1kb.bw`), reused from the smoke cache when possible, plus all 27 Peakachu 25 kb models (the reason for all of them is in [Section 11](#11-design-decisions-and-pinned-versions)). It then submits `03_run_k562.sh` with your account and `NEOLOOP_HOME`. Run it inside `tmux` or `nohup` so it survives an SSH drop.

### 03_run_k562.sh (sbatch, offline-safe)
Part [A] is the CNV correction at 25 kb. This is the validated part and the heaviest, and it needs no network. It always runs, and it is idempotent: a sentinel file (`.k562_cnv_done`) makes re-runs skip it.

Part [B] is the chr1 neo-loop calling. It runs only if `$K562_DIR/K562.SV.txt` exists. It keeps the SVs touching chr1 (intra-chr1, and translocations in either direction), assembles them, and calls neo-loops with `neoloop-caller --nproc 1`. It stays offline thanks to `02`. If there is no SV list yet, the job finishes cleanly after [A] and prints what to do next.

---

## 9. The SV list (EagleC 2.1.x, experimental)

> This is the least tested part of the pipeline. It depends on TensorFlow loading `.keras` models and on downloading models from a third party host. Run it interactively and check each step. If you already have a trustworthy K562 SV list, skip EagleC and place it at `$K562_DIR/K562.SV.txt` in the 6-column format below.

EagleC 2.1.1 changed its interface from older releases. The current flow:

```bash
bash scripts/10_eaglec_setup_login.sh     # LOGIN: builds the 'eaglec' env, fetches EagleC2 models
sbatch scripts/11_run_eaglec_k562.sh      # compute: predictSV (--cpu) + reformatSV
sbatch scripts/03_run_k562.sh             # CNV already done, goes to chr1 neo-loops
```

`predictSV --mcool ... --resolutions 5000,10000,25000 -O K562 -g hg38 --balance-type ICE --cpu` writes `K562.SV_calls.txt` (13 columns). Note that `--hic-5k`, `--output-format`, `--prob-cutoff-5k`, and `download-pretrained-models` no longer exist in 2.1.1; those belong to old EagleC and will error.

`reformatSV --input-file K562.SV_calls.txt -O K562.SV.txt` converts it to the 6-column NeoLoopFinder format:

```
chrA   chrB   orientation(++|+-|-+|--)   pos1   pos2   type
```

The models are `.keras` (Keras v3), so they need TensorFlow 2.13 or newer (this repo pins `tensorflow-cpu` to the 2.13-2.15 range to avoid Keras 3 surprises). You cannot pull them from the command line, so you fetch `EagleC2-models.zip` by hand and unzip it into `$K562_DIR/EagleC2-models/`. `10_eaglec_setup_login.sh` tries an automatic download and, if that fails, prints exact manual steps.

SV calling runs genome-wide on purpose: to catch translocations into chr1, the partner chromosomes have to be analysed too. On CPU this is the slow step; a GPU (A100) build is much faster.

---

## 10. Outputs

Under `$K562_DIR` (`$BASE/data/k562/`):

| File | Meaning |
|------|---------|
| `K562.CNV-profile.bedGraph` | raw per-bin CNV profile |
| `K562.CNV-seg.bedGraph` | HMM-segmented CNV |
| `.k562_cnv_done` | sentinel: CNV correction finished (matrix carries CNV weights) |
| `K562.SV.txt` | SV list (from EagleC or your own), 6-column format |
| `K562.chr1.SV.txt` | SVs touching chr1 (filtered) |
| `K562_chr1.assemblies.txt` | reassembled neo-loci around chr1 rearrangements |
| `K562_chr1.neo-loops.txt` | final result: neo-loops on chr1 |

The neo-loops file lists loop anchor coordinates (in the reassembled frame) with probabilities. Each one is a candidate rearrangement-induced contact to inspect for enhancer hijacking.

---

## 11. Design decisions and pinned versions

Every pin below was needed to make the stack run. Do not upgrade to latest without reading the reason.

| Component | Pin / choice | Why |
|-----------|--------------|-----|
| `cooler` | `>=0.9,<0.10` | cooler 0.10 removed `from cooler import balance`, which NeoLoopFinder imports, so you get an `ImportError`. |
| `setuptools` | `<80` | setuptools 80 removed `pkg_resources`, which pyensembl imports, so you get a `ModuleNotFoundError`. |
| Working resolution | 25 kb only | CNV is corrected only at 25 kb. Correcting at 10 kb or 5 kb fails because the 25 kb segmentation does not align to finer bins, and `assemble` / `neoloop-caller` at other resolutions need CNV weights that exist only at 25 kb. |
| `neoloop-caller` | `--nproc 1` | its multiprocessing path throws an `EOFError`; a single process is reliable. |
| Peakachu models | cache all 27 depth buckets | `neoloop-caller` derives the model "depth" from the mcool's coverage (not known ahead of time), then loads `.cache/peakachu_v2.res25000.depth<D>.pkl`. Caching every bucket guarantees the one it picks is already there, offline. |
| `pomegranate` | `<=0.14.8` | API used by the `segment-cnv` HMM. |
| `scikit-learn` / `joblib` | `1.1.2` / `1.1.0` | compatibility with the neoloop model pickles. |
| EagleC | `2.1.1` + TF 2.13 to 2.15 | the 2.1.1 CLI is `--mcool/--resolutions/--cpu`; models are `.keras` and need TF 2.13+. |
| `PYTHONPATH` | `unset` in every script | Narval's `StdEnv` sets `PYTHONPATH`, which breaks conda's Python resolution. |

---

## 12. Troubleshooting

| Symptom | Cause | Fix |
|---------|-------|-----|
| `cannot import name 'balance' from 'cooler'` | cooler 0.10 or newer | keep cooler `0.9.x` (already pinned in `00`). |
| `ModuleNotFoundError: No module named 'pkg_resources'` | setuptools 80 or newer | `pip install "setuptools<80"` (already in `00`). |
| `correct-cnv` crashes at *"Match CNV segmentation to matrix bins"* | correcting at 10 kb with a 25 kb segmentation | correct at 25 kb only (the pipeline already does). |
| `assemble-complexSVs` crashes at *"Current resolution: 10000"* | CNV weights exist only at 25 kb | use 25 kb only (the pipeline already does). |
| `neoloop-caller` hangs or `EOFError` | multiprocessing pickling | run with `--nproc 1` (the pipeline already does). |
| `neoloop-caller` `EOFError` while loading a model | a failed offline `wget` left a corrupt `.pkl` | delete `$K562_DIR/.cache/peakachu_v2.*.pkl`, then re-run `02_precache_login.sh` on the login node. |
| `predictSV: error: unrecognized arguments: --hic-5k` | old EagleC command on EagleC 2.1.1 | use `11_run_eaglec_k562.sh` (`--mcool/--resolutions/--cpu`). |
| `download-pretrained-models: command not found` | removed in EagleC 2.1.1 | download `EagleC2-models.zip` by hand (see `10`). |
| a job fails trying to download something | it ran on an offline compute node | pre-cache on the login node (`00`, `02`) before `sbatch`. |
| a heavy step gets killed instantly | you ran it with `bash` on a login node | submit with `sbatch`. |
| `config.sh not found` | `NEOLOOP_HOME` not set for a manual `sbatch` | `export NEOLOOP_HOME=/path/to/repo` before submitting. |

---

## 13. Reproducibility (Apptainer)

The Alliance recommends containers over large conda trees on Lustre. `containers/neoloop.def` builds an Apptainer or Singularity image for the `neoloop` environment:

```bash
module load apptainer
export APPTAINER_CACHEDIR=$SCRATCH/.apptainer
apptainer build --fakeroot neoloop.sif containers/neoloop.def

# then, inside a job, replace the `conda activate neoloop` lines with:
apptainer exec -B /lustre06,/scratch neoloop.sif \
    neoloop-caller -O out.txt --assembly a.txt \
       --balance-type CNV --protocol insitu --prob 0.95 --nproc 1 \
       -H file.mcool::resolutions/25000
```

EagleC (TensorFlow) stays in its own environment rather than this image.

---

## 14. Data sources

- K562 in situ Hi-C: 4DN Open Data on AWS, accession 4DNFI18UHVRO (`.mcool`, roughly 7.4 GB), from the public `4dn-open-data-public` bucket. See the [4D Nucleome data portal](https://data.4dnucleome.org/).
- SK-N-MC smoke dataset: the NeoLoopFinder tutorial's `SKNMC-MboI-allReps-filtered.mcool` and `SK-N-MC.EagleC.txt` (X. Wang's public Dropbox).
- hg38 references and Peakachu models: `http://3dgenome.fsm.northwestern.edu/` (Yue Lab).
- EagleC2 models: distributed by the EagleC authors (jianguoyun/Nutstore share).

All third party data keep their original terms; check the usage rights for your context.

---

## 15. Citing the tools

If this pipeline supports academic work, please cite the underlying methods:

- NeoLoopFinder: Wang X, et al. "Genome-wide detection of enhancer-hijacking events from chromatin interaction data in rearranged genomes." Nature Methods 18, 661-668 (2021). PMC8191102.
- EagleC: Wang X, Luan Y, Yue F. "EagleC: A deep-learning framework for detecting a full range of structural variations from bulk and single-cell contact maps." Science Advances 8, eabn9215 (2022). doi:10.1126/sciadv.abn9215. PMC9200291.
- Peakachu: Salameh TJ, et al. "A supervised learning framework for chromatin loop detection in genome-wide contact maps." Nature Communications 11, 3428 (2020). PMC7347923.
- cooler: Abdennur N, Mirny LA. "Cooler: scalable storage for Hi-C data and other genomically labeled arrays." Bioinformatics 36, 311-316 (2020).

Please also acknowledge the Digital Research Alliance of Canada for the compute (Narval).

---

## Author

Etienne Ntumba, Zhao Lab, Mohamed bin Zayed University of Artificial Intelligence (MBZUAI).

---

## 16. License and disclaimer

The pipeline scripts are released under the [MIT License](LICENSE). The third party tools they orchestrate and the datasets they download keep their own licenses and terms.

This is research code, a proof of concept, not a clinical or diagnostic tool. Verify the enzyme (MboI) and the resolution for your own data. Results depend heavily on the quality of the input SV list.
