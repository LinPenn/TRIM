# TRIM: Targeted Reduction of Interaction Magnitude

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Project Website](https://img.shields.io/badge/Website-GitHub%20Pages-6366f1.svg)](https://linpenn.github.io/TRIM/)
[![BioCode: BT008093](https://img.shields.io/badge/NGDC%20BioCode-BT008093-green.svg)](https://ngdc.cncb.ac.cn/biocode/tool/BT008093)

**TRIM** (**T**argeted **R**eduction of **I**nteraction **M**agnitude) is an automated, structure-based, interface-guided computational pipeline for rationally prioritizing point mutations that disrupt specific protein–protein interactions (PPIs) while preserving monomer folding stability.

In addition to a single-command CLI workflow, TRIM includes a **zero-dependency local web interface** (`web/start_web.sh`, built solely on the Python 3 standard library) for interactive structure upload, chain inspection, single-GPU job queuing, real-time stage monitoring, candidate exploration, and one-click ZIP export.

- **Project Website & Interactive Benchmark Demo**: https://linpenn.github.io/TRIM/
- **GitHub Repository**: https://github.com/LinPenn/TRIM
- **NGDC BioCode Archive**: https://ngdc.cncb.ac.cn/biocode/tool/BT008093

---

## Overview & Pipeline Architecture

<p align="center">
  <img src="docs/assets/trim_workflow.png" alt="TRIM Three-Stage Conceptual Workflow" width="100%" />
</p>

TRIM implements a modular three-stage architecture with extensible predictor adapters:

```text
Stage 1: design   Interface residue detection (<= 8.0 A) -> design/sites.csv
Stage 2: predict  Full saturation mutagenesis (Pythia-PPI ddG_Bind + SPURS ddG_Stab <= 0.5 kcal/mol)
                  -> predict/selected_mutations.csv, predict/model_queue.csv (Top K)
Stage 3: model    Symmetric GPU relaxation (tmol v1.0.0, 100 conformations, medoid selection)
                  + Interface RMSD QC + PLIP v2.4.0 interaction profiling + Ensemble BSA/contacts
                  + 5-term equal-weight Z-score fusion re-ranking + 6 publication-ready figures
                  -> tmol/, plip/, structure/, result/
```

### Energetic Sign Conventions & Composite Re-ranking Score

- **`ddG_Bind`** (Pythia-PPI binding free-energy change, ΔΔG, kcal/mol): **positive values indicate weakened binding** (stronger disruption).
- **`ddG_Stab`** (SPURS monomer folding stability change, ΔΔG, kcal/mol): **positive values indicate destabilization**. By default, variants with `ddG_Stab > 0.5 kcal/mol` are filtered out before structural modeling.
- **Composite Score** (`result/fusion_scores.csv`): Each shortlisted candidate (default Top `K = 50`) and the wild-type (WT) complex undergo identical symmetric relaxation (100 all-atom conformations each via `tmol` v1.0.0 with `beta_nov16` energy function and fixed random seed `2026`; ensemble medoid selected by minimum mean all-atom RMSD). Five features are standardized via within-system Z-scores and summed with equal weights (no fitted regression weights):

$$
\mathrm{Composite\ Score} = z(\mathrm{ddG}_{\mathrm{Bind}}) + z(\mathrm{iface}) + z(\mathrm{sc}) + z(\mathrm{interaction}) + z(\mathrm{contact})
$$

| Component | Definition | Direction |
| :--- | :--- | :--- |
| **`ddG_Bind`** | Predicted binding ΔΔG from Pythia-PPI (kcal/mol) | Larger = stronger predicted disruption |
| **`iface`** | WT side-chain area buried by partner (`sc_sasa_free - sc_sasa`, Å², Shrake–Rupley SASA) | Larger = more buried at interface |
| **`sc`** | Negated WT side-chain SASA in complex (`-sc_sasa`, Å²) | Larger = less solvent-exposed |
| **`interaction`** | Absolute change `|Δ|` in total PLIP non-covalent interactions at the site across all 8 PLIP categories | Larger = stronger local interaction remodeling |
| **`contact`** | Absolute change `|Δ|` in partner residues within 5.0 Å of side-chain heavy atoms | Larger = stronger local contact remodeling |

---

## Requirements & Installation

TRIM runs on Linux workstations or HPC clusters with an NVIDIA GPU (CUDA) for `Pythia-PPI`, `SPURS`, and `tmol`. External predictors are isolated in separate Conda environments via a registry-managed adapter layer (`tools/predictors.py`).

### 1. Clone the repository

```bash
git clone https://github.com/LinPenn/TRIM.git
cd TRIM
```

### 2. Prepare Conda environments & dependencies

| Component | Default Env / Variable in `config.sh` | Key Dependencies / Version |
| :--- | :--- | :--- |
| Core Python toolchain | `CONDA_ENV="trim"` | Python ≥ 3.10, `numpy`, `pandas`, `matplotlib`, `seaborn`, `biopython` |
| Binding-affinity predictor | `pythia-ppi` (`PYTHIA_DIR`) | [Pythia-PPI](https://github.com/Wublab/Pythia-PPI) (`ppi_affinity` model) |
| Stability predictor | `SPURS` (`SPURS_DIR`) | [SPURS](https://github.com/luoyunan/SPURS) |
| Ensemble relaxation | `TMOL_ENV="tmol"` | [tmol](https://github.com/uw-ipd/tmol) v1.0.0 (PyTorch + CUDA) |
| Interaction profiling | `PLIP_BIN` | [PLIP](https://github.com/pharmai/plip) v2.4.0 |

Create the core `trim` Conda environment:

```bash
conda create -n trim -c conda-forge python=3.10 numpy pandas matplotlib seaborn biopython -y
```

### 3. Configure `config.sh`

Edit `config.sh` to match your local installation paths and hardware:

```bash
CONDA_BASE="/path/to/miniconda3"              # Root directory of your Conda installation
CONDA_ENV="trim"                              # Core Python environment (numpy/pandas/matplotlib/seaborn/biopython)
PLIP_BIN="/path/to/conda/envs/plip/bin/plip"  # Path to the PLIP executable
PYTHIA_DIR="$HOME/software/pythia_ppi"        # Local Pythia-PPI checkout
SPURS_DIR="$HOME/software/SPURS"              # Local SPURS checkout
GPU="0"                                       # Default GPU index
```

---

## Quick Start

### Option A: Local Web Interface (Recommended for Interactive Use)

TRIM ships with a zero-dependency local web interface (`web/start_web.sh`) requiring only the Python 3 standard library.

```bash
./web/start_web.sh
# Optional custom host/port:
./web/start_web.sh --host 127.0.0.1 --port 8501
```

Open `http://127.0.0.1:8501` in your browser. If running on a remote headless GPU server, forward the port over SSH from your local computer:

```bash
ssh -L 8501:127.0.0.1:8501 <user>@<server>
```

**Web interface capabilities:**
- Upload `.pdb`, `.cif`, or `.mmcif` complex structures (including AlphaFold 3 models) with automatic chain and residue-range parsing.
- Configure design parameters with a live, reproducible CLI command preview.
- Single-GPU FIFO job queue with real-time stage progress (`design` → `predict` → `model`) and streaming execution logs.
- Interactive searchable/sortable candidate table, Run Summary & Run Configuration viewer, interactive viewer for all **6 output figures**, and one-click ZIP export.

### Option B: Command-Line Interface (CLI)

#### 1. Inspect available chains and residue ranges

```bash
./pipeline.sh --list-chains -p complex.pdb
# Also supports mmCIF / AlphaFold 3 outputs:
./pipeline.sh --list-chains -p alphafold3_model.cif
```

#### 2. Run the full end-to-end pipeline

```bash
./pipeline.sh -p complex.pdb -r B -l A --top-k 50 --device 0
```

- `-p, --pdb`: Input complex structure (`.pdb`, `.cif`, or `.mmcif`; mmCIF files are automatically converted to PDB via Biopython).
- `-r, --rec`: Receptor / partner chain ID(s), comma-separated for multi-chain partners (e.g., `B` or `A,B`).
- `-l, --lig`: Target chain to mutate (e.g., `A`).
- `-o, --out`: Output directory (default: `out/<pdb_stem>_out`).
- `-t, --thread`: CPU thread count (default: `THREAD` in `config.sh`).
- `--top-k`: Number of stability-filtered top candidates entering Stage 3 ensemble modeling (default: `50`; `0` = all).
- `--nstruct`: Relaxed conformations per structure (default: `100`).
- `--batch`, `--pack`: GPU batch size and packed mutant count per relaxation batch (auto-halves on GPU OOM).
- `--device`: CUDA GPU index shared by prediction and modeling stages.
- `--stage`: Run a specific stage only (`design`, `predict`, `model`, or `all`).
- `--conda-base`: Override `CONDA_BASE` from `config.sh`.
- `--force`: Recompute existing stage outputs instead of resuming from checkpoints.
- `--dry-run`: Print planned commands without executing them.

#### 3. Monitor a running job from the terminal

```bash
./status.sh <system_name>
```

---

## Configuration & Extending Predictors

### Key Parameters in `config.sh`

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `INTERFACE_RADIUS` | `8.0` | Heavy-atom distance cutoff (Å) defining interface design sites |
| `BIND_PREDICTOR` | `"pythia"` | Binding-affinity predictor adapter registered in `tools/predictors.py` |
| `STAB_PREDICTOR` | `"spurs"` | Folding-stability predictor adapter registered in `tools/predictors.py` |
| `ML_STAB_MAX` | `0.5` | Maximum tolerated `ddG_Stab` (kcal/mol); variants `> 0.5` are excluded |
| `MODEL_TOP_K` | `50` | Number of top-ranked stability-filtered mutants passed to Stage 3 modeling |
| `TRIM_TOPK` | `20` | Number of top composite-ranked candidates displayed in summary plots |
| `TMOL_NSTRUCT` | `100` | Independent all-atom relaxation trajectories per structure (WT & mutants) |
| `TMOL_SEED` | `2026` | Fixed random seed ensuring symmetric sampling |
| `TMOL_NUM_REPEATS` | `2` | Pack/min repeat count per relaxation (kept identical for WT and mutants) |
| `PLIP_JOBS` | `16` | Parallel workers for PLIP non-covalent interaction profiling |

### Adding a Custom Predictor Adapter

1. Implement a `<name>_main(argv)` adapter function in `tools/predictors.py` following the standard CSV output contract.
2. Register the adapter name, role (`binding` / `stability` / `both`), and Conda environment name in `PREDICTORS` and `COMMANDS` inside `tools/predictors.py`.
3. Update `BIND_PREDICTOR` or `STAB_PREDICTOR` in `config.sh`.

A zero-dependency `dummy` adapter (`tools/predictors.py dummy`) is also bundled for GPU-free smoke testing of the adapter interface.

---

## Output Structure & Interpretation Guide

All outputs are written to `out/<name>_out/` (or the path passed to `-o`):

```text
out/<name>_out/
├── run_config.txt                # Exact parameters & paths recorded for reproducibility
├── .stages/                      # Stage checkpoint markers (design/predict/model.done)
├── design/
│   └── sites.csv                 # Interface residues within INTERFACE_RADIUS (<= 8.0 A)
├── predict/
│   ├── raw/                      # Raw adapter outputs + metadata JSON
│   ├── selected_mutations.csv    # All stability-filtered mutants ranked by ddG_Bind
│   ├── model_queue.csv           # Top K mutants queued for Stage 3 structural modeling
│   └── predict_stats.json        # Filtering summary statistics
├── tmol/
│   ├── wt/rep.pdb                # WT ensemble medoid representative structure
│   ├── mt/<mut>/rep.pdb          # Mutant ensemble medoid representative structures
│   ├── ensemble/*.npz            # Retained 100-conformation coordinate ensembles
│   ├── dg_bind.csv               # Single-structure & ensemble tmol energies
│   └── rmsd.tsv                  # Interface drift QC relative to input structure
├── plip/
│   ├── counts.csv                # Per-structure counts across all 8 PLIP interaction types
│   └── plip_delta.csv            # Global and site-level interaction changes relative to WT
├── structure/
│   └── summary.txt               # Ensemble contact occupancy, 10-model BSA, and rotamer QC
└── result/
    ├── fusion_scores.csv         # Primary ranked shortlist (composite score + 5 Z-scores)
    ├── fusion_top20.md           # Markdown summary of the Top-20 composite-ranked candidates
    ├── interaction_summary.csv   # Consolidated interaction and structural feature summary
    ├── run_summary.txt           # Human-readable end-to-end execution & ranking summary
    ├── Rerank_Designs.{pdf,png}        # Fig 1: Top-K candidates ranked by 5-term composite score
    ├── Structure_Terms.{pdf,png}       # Fig 2: Per-feature Z-score breakdown (4 structural terms)
    ├── WT_Hotspots.{pdf,png}           # Fig 3: Descriptive WT interface hotspot profile
    ├── Bubble_Heatmap.{pdf,png}        # Fig 4: Full-interface saturation mutagenesis landscape
    ├── Chord_Interaction.{pdf,png}     # Fig 5: WT residue–residue interaction network
    └── Interaction_Analysis.{pdf,png}  # Fig 6: Non-covalent interaction counts across candidates
```

### Interpreting Key Output Tables

- **`result/fusion_scores.csv`**: Primary decision table for selecting experimental candidates. Key columns include `mutant`, `rank_fusion` (final TRIM composite rank), `rank_pythia` (initial Stage 2 rank), `delta_rank` (rank shift from structural re-ranking), `score` (5-term Z-score sum), and the individual standardized terms (`z_py`, `z_iface`, `z_sc`, `z_site`, `z_cres`).
- **`result/interaction_summary.csv`**: Combines predicted binding/stability changes, interface RMSD QC, and per-category PLIP non-covalent interaction profiles across all modeled candidates.
- **`result/run_summary.txt`**: Concise plain-text report summarizing input chains, interface size, stability filtering counts, ensemble QC, and top prioritized mutations.

### Interpreting the Six Visualizations

All figures are exported as editable vector PDFs (Type 42 fonts) alongside 600 dpi PNGs:

1. **`Rerank_Designs`**: Stacked horizontal bars showing Top-`TRIM_TOPK` candidates sorted by composite score with per-term Z-score contributions.
2. **`Structure_Terms`**: Grouped bar chart comparing the four structural Z-scores (`iface`, `sc`, `contact`, `interaction`) across top candidates.
3. **`WT_Hotspots`**: Descriptive WT interface hotspot ranking combining atomic contacts, buried fraction, and specific polar interactions (plus `wt_hotspots.csv`).
4. **`Bubble_Heatmap`**: Full-interface saturation mutagenesis map (color = `ddG_Bind`, bubble size = `|ddG_Stab|`).
5. **`Chord_Interaction`**: WT inter-chain residue–residue interaction network colored by interaction type (hydrophobic, hydrogen bond, salt bridge).
6. **`Interaction_Analysis`**: Non-covalent interaction counts per modeled mutant compared against WT dashed baselines.

---

## Repository Layout

```text
TRIM/
├── pipeline.sh              # Main CLI entry point (--stage design|predict|model|all)
├── config.sh                # Single configuration file for all pipeline parameters
├── status.sh                # Terminal job progress monitor
├── utils.sh                 # Shared shell logging, environment activation, and checkpointing
├── script/
│   ├── predict.sh           # Stage 2 driver (adapter execution, validation, filtering)
│   └── model.sh             # Stage 3 driver (tmol, RMSD QC, PLIP, ensemble analysis, fusion, plots)
├── tools/
│   ├── sites.py             # Stage 1: interface shell selection & mmCIF-to-PDB conversion
│   ├── predictors.py        # Stage 2: predictor registry, adapters (pythia, spurs, dummy), combiner
│   ├── tmol_model.py        # Stage 3: symmetric GPU all-atom relaxation & medoid selection
│   ├── model.py             # Stage 3: rmsd, plip, contacts, summary, fusion, plots, progress
│   └── figures.py           # Plotting suite generating all 6 visualizations
├── web/
│   ├── start_web.sh         # One-command launcher for the local web interface
│   ├── server.py            # Zero-dependency Python 3 HTTP server & single-GPU job manager
│   └── static/index.html    # Interactive browser UI
├── docs/                    # GitHub Pages project website & interactive benchmark demo
│   ├── .nojekyll
│   ├── index.html           # Bilingual (EN/中文) portal + 4-system interactive explorer
│   └── assets/              # Local Web UI screenshots & precomputed Table S3 dataset
├── LICENSE                  # MIT License
└── README.md
```

---

## Practical Guidelines & Applicability Boundaries

- **Shortlist prioritization vs. continuous ΔΔG regression**: TRIM is designed to enrich strongly binding-disruptive mutations at the top of an experimental shortlist (`K = 20–50`), rather than to perform exact regression of continuous thermodynamic binding affinities.
- **Input structure accuracy**: Reliable predictions depend critically on accurate spatial localization of the interaction interface in the input complex. When experimental crystal/cryo-EM structures are unavailable, prefer high-confidence AlphaFold 3 or template-supported models and cross-check the predicted interface against epitope or mutagenesis evidence rather than relying solely on template-free rigid docking.
- **Stability cutoff trade-off**: Keeping the default `ML_STAB_MAX=0.5` kcal/mol maximizes top-candidate enrichment for low-throughput experimental validation; for high-throughput libraries prioritizing broader recall, relax `ML_STAB_MAX` to `1.0` kcal/mol or disable stability filtering.

---

## Citation

If you use TRIM in your research, please cite:

> Lin C, Yan J, Yin Z, Wang X, Hou Z. TRIM: A Pipeline for Binding-Disruptive Mutations of Protein–Protein Interactions by Interface-Guided Design. *Genomics, Proteomics & Bioinformatics* (under revision).

## License

This project is released under the [MIT License](LICENSE).
