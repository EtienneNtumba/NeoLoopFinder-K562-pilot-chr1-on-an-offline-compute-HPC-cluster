# NeoLoopFinder K562 pilot (chr1) on an offline-compute HPC cluster

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
![Platform](https://img.shields.io/badge/platform-SLURM%20%2F%20Alliance%20Narval-blue)
![Status](https://img.shields.io/badge/CNV%20chain-validated-brightgreen)
![Status](https://img.shields.io/badge/EagleC%20SV%20calling-experimental-orange)

A reproducible, **offline-compute-safe** pipeline to detect **neo-loops** (rearrangement-induced chromatin loops) on chromosome 1 of the **K562** cell line, using [NeoLoopFinder](https://github.com/XiaoTaoWang/NeoLoopFinder) and [EagleC](https://github.com/XiaoTaoWang/EagleC). It is written for the **Digital Research Alliance of Canada "Narval"** cluster, where **login nodes have internet but compute nodes do not** — the single constraint that shapes every design choice here.

The copy-number-correction chain is **validated end to end** on the SK-N-MC tutorial dataset (≈275 neo-loops, including a *chr1–chrX* translocation neo-loop). The EagleC structural-variant (SV) calling branch is provided but **flagged as experimental** (see [The SV list](#5-the-sv-list-eaglec-21x--experimental)).

---

## Table of contents

- [1. What is a neo-loop, and why this pipeline](#1-what-is-a-neo-loop-and-why-this-pipeline)
- [2. Pipeline overview](#2-pipeline-overview)
- [3. The one rule that shapes everything: offline compute nodes](#3-the-one-rule-that-shapes-everything-offline-compute-nodes)
- [4. Repository layout](#4-repository-layout)
- [5. Prerequisites](#5-prerequisites)
- [6. Configuration](#6-configuration)
- [7. Quickstart](#7-quickstart)
- [8. Step by step](#8-step-by-step)
- [9. The SV list (EagleC 2.1.x — experimental)](#9-the-sv-list-eaglec-21x--experimental)
- [10. Outputs](#10-outputs)
- [11. Design decisions & pinned versions](#11-design-decisions--pinned-versions)
- [12. Troubleshooting](#12-troubleshooting)
- [13. Reproducibility (Apptainer)](#13-reproducibility-apptainer)
- [14. Data sources](#14-data-sources)
- [15. Citing the tools](#15-citing-the-tools)
- [16. License & disclaimer](#16-license--disclaimer)

---

## 1. What is a neo-loop, and why this pipeline

**Hi-C** measures how often any two genomic loci are in physical 3D contact. In a normal genome those contacts follow the linear chromosome; in a **cancer genome**, structural variants (SVs) — translocations, large deletions, duplications, inversions — glue together pieces of DNA that are normally far apart.

When rearranged pieces are joined, the 3D folding is rebuilt around the new junction and can create **chromatin loops that do not exist in the normal genome**. These are **neo-loops**. A neo-loop matters biologically when it drags a strong **enhancer** into contact with a gene it should never regulate — typically an **oncogene** — switching it on. This mechanism is called **enhancer hijacking**, and it is a recurrent driver in cancer.

**NeoLoopFinder** finds these neo-loops in three conceptual moves:

1. **Copy-number (CNV) correction** — amplified regions produce more reads and deleted regions fewer, which distorts contact frequencies. NeoLoopFinder re-balances the Hi-C matrix using a CNV profile so that loop signal is not confounded by copy number.
2. **Local reassembly** — given a list of SV breakpoints, it stitches the rearranged neighbourhoods back together into "neo-assemblies" that represent the tumour's actual local genome.
3. **Loop calling on the neo-assemblies** — it scores loops on those reassembled maps with a pretrained **Peakachu** model, and reports the ones created by the rearrangement.

The SV list in step 2 comes from **EagleC**, a deep-learning SV caller that reads SVs directly from the Hi-C map.

This repository wires all of that together as a **chromosome-1 proof of concept on K562** (a chronic-myelogenous-leukemia line with a well-studied, heavily rearranged karyotype), runnable unattended on a SLURM cluster.

---

## 2. Pipeline overview

```mermaid
flowchart TD
    A["00 · setup_login<br/>Miniforge + neoloop env + data"] --> B["01 · smoke_test<br/>validate the chain on SK-N-MC"]
    B --> C["02 · precache_login<br/>cache hg38 refs + all Peakachu models"]
    C -->|sbatch| D["03 · run_k562 — [A]<br/>CNV correction @ 25 kb (validated)"]
    D --> E{"K562.SV.txt present?"}
    E -->|yes| F["03 · run_k562 — [B]<br/>filter chr1 → assemble → neoloop-caller"]
    E -->|no| G["stop cleanly after CNV"]
    F --> K["🎯 K562_chr1.neo-loops.txt"]

    subgraph SV["SV list — experimental branch"]
      H["10 · eaglec_setup_login<br/>EagleC 2.1.1 env + models"] --> I["11 · run_eaglec_k562<br/>predictSV + reformatSV"]
      I --> J["K562.SV.txt"]
    end
    J -.->|drop into $K562_DIR| E
```

Two node types are used:

- **LOGIN node** (internet): everything that downloads — `00`, `01` (first run), `02`, `10`.
- **COMPUTE node** (offline, via `sbatch`): the heavy jobs — `03`, `11`.

---

## 3. The one rule that shapes everything: offline compute nodes

On Narval, **compute nodes have no internet**. Several tools in this stack lazily `wget` things on first use:

- `calculate-cnv` downloads three hg38 reference tracks into a `./​.cache/` folder;
- `neoloop-caller` downloads a Peakachu loop model into the same `./​.cache/`;
- `pyensembl` downloads gene annotations;
- `EagleC` needs pretrained CNN models.

If any of these runs on a compute node it fails — and worse, a **partial download leaves a corrupt file** that then breaks every later run with an `EOFError`. The pipeline therefore **pre-downloads everything on the login node** (`00` and `02`) so the compute jobs are 100% offline-safe. This is not optional hardening; it is the difference between a job that finishes overnight and one that dies at 2 a.m.

> **Golden rules:** never run a heavy step with `bash` on a login node (it will be killed) — use `sbatch`. And never let a compute job download anything — pre-cache on login first.

---

## 4. Repository layout

```
neoloop-k562-pilot/
├── README.md
├── LICENSE                       # MIT
├── .gitignore                    # never commit data/models/caches/logs
├── config.sh                     # ← EDIT: account, paths, knobs (sourced by every script)
├── scripts/
│   ├── 00_setup_login.sh         # LOGIN  · Miniforge + 'neoloop' env + data + pyensembl cache
│   ├── 01_smoke_test.sh          # LOGIN/sbatch · validate the full chain on SK-N-MC
│   ├── 02_precache_login.sh      # LOGIN  · cache hg38 refs + all Peakachu models, then sbatch 03
│   ├── 03_run_k562.sh            # sbatch · [A] CNV correction  [B] chr1 neo-loops
│   ├── 10_eaglec_setup_login.sh  # LOGIN  · EagleC 2.1.1 env + models (experimental)
│   └── 11_run_eaglec_k562.sh     # sbatch · predictSV + reformatSV → K562.SV.txt (experimental)
├── containers/
│   └── neoloop.def               # Apptainer/Singularity image (reproducible alternative)
└── docs/                         # (room for notes / figures)
```

Data and software are **not** stored in the repo. They live under `$BASE` (set in `config.sh`) and are created by the scripts.

---

## 5. Prerequisites

- Access to a SLURM cluster with **login nodes that have internet** and a **large filesystem** (Lustre `/lustre06/...` or `$SCRATCH`). Written and tested on **Alliance Narval**.
- A valid SLURM **account** (`def-*` or `rrg-*`).
- ~**15 GB** of space for data (K562 Hi-C is ≈7.4 GB) plus a few GB for the conda env and caches.
- Standard tools on the login node: `bash`, `curl`, `wget`, `unzip`, `git`, `tmux` (recommended).
- No conda/Python needed beforehand — `00_setup_login.sh` installs Miniforge.

---

## 6. Configuration

Everything tunable lives in **`config.sh`**. At minimum set your **account** and **BASE** path:

```bash
ACCOUNT="def-audginny"                                   # your SLURM account
BASE="/lustre06/project/6070409/ekabongo/Analyse_FH/Test1"   # where software + data will live
ENZYME="MboI"     # restriction enzyme of your .mcool (4DN K562 assumed MboI; DpnII is equivalent)
RES=25000         # working resolution (leave at 25000 unless you know why)
```

Every script locates `config.sh` through the **`NEOLOOP_HOME`** environment variable (the repo path). Set it once:

```bash
export NEOLOOP_HOME=/path/to/neoloop-k562-pilot
# optional but recommended: add that line to ~/.bashrc
```

`02_precache_login.sh` forwards `NEOLOOP_HOME` to the compute job automatically (`sbatch --export`), so batch jobs find the config too. If you submit `03`/`11` **manually**, make sure `NEOLOOP_HOME` is exported in your shell first.

---

## 7. Quickstart

```bash
# clone and point NEOLOOP_HOME at it
git clone https://github.com/<your-username>/neoloop-k562-pilot.git
cd neoloop-k562-pilot
export NEOLOOP_HOME=$(pwd)

# edit config.sh (ACCOUNT, BASE) then, on the LOGIN node:
bash scripts/00_setup_login.sh        # install env + download data (~7.4 GB)
bash scripts/01_smoke_test.sh         # validate the whole chain on SK-N-MC (primes caches)

# launch the K562 pilot and walk away (survives an SSH disconnect):
tmux new -s k562 'bash scripts/02_precache_login.sh'
#   → pre-caches refs + all Peakachu models, then submits 03_run_k562.sh

# check on it later:
squeue -u $USER
tail -f nlf-k562-<jobid>.out
```

After `02`, you are **guaranteed** a CNV-corrected K562 matrix. To get neo-loops you also need a K562 **SV list** (`$K562_DIR/K562.SV.txt`); generate it with the EagleC branch below, or drop in your own, then:

```bash
sbatch scripts/03_run_k562.sh         # CNV is skipped (sentinel) → chr1 neo-loops
```

---

## 8. Step by step

### `00_setup_login.sh` — one-time setup (LOGIN)
Installs Miniforge to `$SOFT/miniforge3`, creates the **`neoloop`** conda env with the validated pins, downloads the K562 `.mcool` (resumable) and the SK-N-MC smoke dataset, and primes the pyensembl release-110 cache. Re-runnable; it skips whatever already exists.

### `01_smoke_test.sh` — validate the chain (LOGIN first)
Runs the complete NeoLoopFinder chain on SK-N-MC:
`calculate-cnv → segment-cnv → correct-cnv → assemble-complexSVs → neoloop-caller`, all at 25 kb.
Run it **on the login node the first time** — it downloads the hg38 references and a Peakachu model into `$SMOKE_DIR/.cache` and produces `SKNMC.neo-loops.txt`. Success here means your environment is correct.

### `02_precache_login.sh` — "launch and sleep" (LOGIN)
Checks the mcool and env, then fills `$K562_DIR/.cache` with:
- the three hg38 references (`hg38.MboI.npz`, `hg38_1kb_GC.bw`, `hg38_mappability_100mer.1kb.bw`), reused from the smoke cache when possible;
- **all 27 Peakachu 25 kb models** (see [§11](#11-design-decisions--pinned-versions) for why all of them).

Then it submits `03_run_k562.sh` with your account and `NEOLOOP_HOME`. Run it inside `tmux` (or `nohup`) so it survives an SSH drop.

### `03_run_k562.sh` — the pilot job (sbatch, offline-safe)
- **[A] CNV correction @ 25 kb** — the validated, heavy, network-free part. Always runs, and is **idempotent**: a sentinel file (`.k562_cnv_done`) makes re-runs skip it.
- **[B] chr1 neo-loops** — only if `$K562_DIR/K562.SV.txt` exists. It keeps SVs touching chr1 (intra-chr1 **and** translocations either way), assembles them, and calls neo-loops with `neoloop-caller --nproc 1`. Fully offline thanks to `02`.

If there is no SV list yet, the job finishes cleanly after [A] and prints exactly what to do next.

---

## 9. The SV list (EagleC 2.1.x — experimental)

> ⚠️ **This is the only part not validated end to end.** It depends on TensorFlow loading `.keras` models and on downloading models from a third-party host. Do it **interactively, in daytime**, and check each step. If you already have a trustworthy K562 SV list, skip EagleC and just place it at `$K562_DIR/K562.SV.txt` in the 6-column format below.

**EagleC 2.1.1 changed its interface** versus older releases. The current, correct flow:

```bash
bash scripts/10_eaglec_setup_login.sh     # LOGIN: builds 'eaglec' env, fetches EagleC2 models
sbatch scripts/11_run_eaglec_k562.sh      # compute: predictSV (--cpu) + reformatSV
sbatch scripts/03_run_k562.sh             # CNV already done → chr1 neo-loops
```

- `predictSV --mcool ... --resolutions 5000,10000,25000 -O K562 -g hg38 --balance-type ICE --cpu` writes `K562.SV_calls.txt` (13 columns). **There is no `--hic-5k`, `--output-format`, `--prob-cutoff-5k`, or `download-pretrained-models` in 2.1.1** — those are old-EagleC and will error.
- `reformatSV --input-file K562.SV_calls.txt -O K562.SV.txt` converts it to the **6-column NeoLoopFinder format**:

  ```
  chrA   chrB   orientation(++|+-|-+|--)   pos1   pos2   type
  ```

- **Models** are `.keras` (Keras v3), so they need **TensorFlow ≥ 2.13** (this repo pins `tensorflow-cpu` 2.13–2.15 to avoid Keras-3 surprises). They are **not** downloadable by command line — you fetch `EagleC2-models.zip` manually and unzip it into `$K562_DIR/EagleC2-models/`. `10_eaglec_setup_login.sh` attempts an automatic download and, if it fails, prints exact manual instructions.
- SV calling is run **genome-wide on purpose**: to catch translocations *into* chr1, the partner chromosomes must be analysed too. On CPU this is the slow step; a GPU A100 build is much faster (ask if you want the `--gres=gpu` variant).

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
| **`K562_chr1.neo-loops.txt`** | **final: neo-loops on chr1** |

The neo-loops file lists loop anchor coordinates (in the reassembled frame) with probabilities; each is a candidate rearrangement-induced contact to inspect for enhancer hijacking.

---

## 11. Design decisions & pinned versions

Every pin below was needed to make the stack actually run. Do not "upgrade to latest" without reading the reason.

| Component | Pin / choice | Why |
|-----------|--------------|-----|
| `cooler` | `>=0.9,<0.10` | cooler ≥ 0.10 removed `from cooler import balance`, which NeoLoopFinder imports → `ImportError`. |
| `setuptools` | `<80` | setuptools ≥ 80 removed `pkg_resources`, which pyensembl imports → `ModuleNotFoundError`. |
| Working resolution | **25 kb only** | CNV is corrected **only** at 25 kb. Correcting at 10 kb/5 kb fails because the 25 kb segmentation does not align to finer bins; `assemble`/`neoloop-caller` at other resolutions need CNV weights that only exist at 25 kb. |
| `neoloop-caller` | `--nproc 1` | its multiprocessing path throws an `EOFError`; single-process is correct and reliable. |
| Peakachu models | **cache all 27 depth buckets** | `neoloop-caller` derives the model "depth" from the mcool's coverage (unknown ahead of time), then loads `.cache/peakachu_v2.res25000.depth<D>.pkl`. Caching every bucket guarantees the one it picks is present offline. |
| `pomegranate` | `<=0.14.8` | API used by `segment-cnv`'s HMM. |
| `scikit-learn` / `joblib` | `1.1.2` / `1.1.0` | compatibility with the neoloop model pickles. |
| EagleC | `2.1.1` + TF `2.13–2.15` | 2.1.1 CLI is `--mcool/--resolutions/--cpu`; models are `.keras` (need TF ≥ 2.13). |
| `PYTHONPATH` | `unset` in every script | Narval's `StdEnv` sets `PYTHONPATH`, which breaks conda's Python resolution. |

---

## 12. Troubleshooting

| Symptom | Cause | Fix |
|---------|-------|-----|
| `cannot import name 'balance' from 'cooler'` | cooler ≥ 0.10 | keep cooler `0.9.x` (already pinned in `00`). |
| `ModuleNotFoundError: No module named 'pkg_resources'` | setuptools ≥ 80 | `pip install "setuptools<80"` (already in `00`). |
| `correct-cnv` crashes at *"Match CNV segmentation to matrix bins"* | correcting at 10 kb with a 25 kb segmentation | correct at 25 kb only (pipeline already does). |
| `assemble-complexSVs` crashes at *"Current resolution: 10000"* | CNV weights exist only at 25 kb | use 25 kb only (pipeline already does). |
| `neoloop-caller` hangs or `EOFError` | multiprocessing pickling | run with `--nproc 1` (pipeline already does). |
| `neoloop-caller` `EOFError` while loading a model | a failed offline `wget` left a **corrupt** `.pkl` | delete `$K562_DIR/.cache/peakachu_v2.*.pkl` and re-run `02_precache_login.sh` on the login node. |
| `predictSV: error: unrecognized arguments: --hic-5k` | old-EagleC command on EagleC 2.1.1 | use `11_run_eaglec_k562.sh` (`--mcool/--resolutions/--cpu`). |
| `download-pretrained-models: command not found` | removed in EagleC 2.1.1 | download `EagleC2-models.zip` manually (see `10`). |
| any job fails trying to download something | it ran on an **offline compute node** | pre-cache on the login node (`00`, `02`) before `sbatch`. |
| a heavy step gets killed instantly | you ran it with `bash` on a **login node** | submit with `sbatch`. |
| `config.sh not found` | `NEOLOOP_HOME` not set for a manual `sbatch` | `export NEOLOOP_HOME=/path/to/repo` before submitting. |

---

## 13. Reproducibility (Apptainer)

The Alliance recommends containers over large conda trees on Lustre. `containers/neoloop.def` builds an Apptainer/Singularity image for the `neoloop` environment:

```bash
module load apptainer
export APPTAINER_CACHEDIR=$SCRATCH/.apptainer
apptainer build --fakeroot neoloop.sif containers/neoloop.def

# then, inside a job, swap the `conda activate neoloop` lines for:
apptainer exec -B /lustre06,/scratch neoloop.sif \
    neoloop-caller -O out.txt --assembly a.txt \
       --balance-type CNV --protocol insitu --prob 0.95 --nproc 1 \
       -H file.mcool::resolutions/25000
```

EagleC (TensorFlow) is kept in its own environment rather than this image.

---

## 14. Data sources

- **K562 in situ Hi-C** — 4DN Open Data on AWS, accession **4DNFI18UHVRO** (`.mcool`, ~7.4 GB), fetched anonymously from the public `4dn-open-data-public` bucket. See the [4D Nucleome data portal](https://data.4dnucleome.org/).
- **SK-N-MC smoke dataset** — the NeoLoopFinder tutorial's `SKNMC-MboI-allReps-filtered.mcool` and `SK-N-MC.EagleC.txt` (X. Wang's public Dropbox).
- **hg38 references & Peakachu models** — `http://3dgenome.fsm.northwestern.edu/` (Yue Lab).
- **EagleC2 models** — distributed by the EagleC authors (jianguoyun/Nutstore share).

All third-party data keep their original terms; verify usage rights for your context.

---

## 15. Citing the tools

If this pipeline supports academic work, cite the underlying methods:

- **NeoLoopFinder** — Wang X, *et al.* "Genome-wide detection of enhancer-hijacking events from chromatin interaction data in rearranged genomes." *Nature Methods* 18, 661–668 (2021). PMC8191102.
- **EagleC** — Wang X, Luan Y, Yue F. "EagleC: A deep-learning framework for detecting a full range of structural variations from bulk and single-cell contact maps." *Science Advances* 8, eabn9215 (2022). doi:10.1126/sciadv.abn9215. PMC9200291.
- **Peakachu** — Salameh TJ, *et al.* "A supervised learning framework for chromatin loop detection in genome-wide contact maps." *Nature Communications* 11, 3428 (2020). PMC7347923.
- **cooler** — Abdennur N, Mirny LA. "Cooler: scalable storage for Hi-C data and other genomically labeled arrays." *Bioinformatics* 36, 311–316 (2020).

Please also acknowledge the **Digital Research Alliance of Canada** for the compute (Narval).

---

## 16. License & disclaimer

The pipeline scripts are released under the **[MIT License](LICENSE)**. The third-party tools they orchestrate and the datasets they download keep their own licenses and terms.

This is **research/proof-of-concept code**, not a clinical or diagnostic tool. The enzyme (MboI) and the choice of resolution should be verified for your own data. Results depend heavily on the quality of the input SV list.
