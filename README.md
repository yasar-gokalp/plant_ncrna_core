# plant_ncrna_core

**Benchmark and Reference Sequence Profiler for Plant Functional lncRNAs**

This repository provides frozen datasets, leakage-free pair-aware cross-validation pipelines, and verification models supporting the benchmark:
> *"Sequence composition distinguishes experimentally characterized plant lncRNAs from annotation-matched ncRNA controls"*

## Overview
- **Strictly Matched Cohort**: 84 experimentally characterized *Arabidopsis thaliana* functional lncRNAs (84 unique loci) evaluated against 84 uncharacterized official Araport11 ncRNAs (75 unique transcripts; zero overlap with EVLncRNAs 3.0 *Arabidopsis* records), matched on length ($p = 0.92$), GC content ($p = 0.86$), exon count ($p = 0.91$), and isoform count ($p = 1.00$; Mann-Whitney U). Replaced pairs (Pair 36 and Pair 75) were rematched without replacement; the remainder of the cohort retains with-replacement matching and is evaluated using Union-Find merged groups.
- **Bias-Controlled, Leakage-Free Evaluation**: Implements Union-Find merged pair-aware group splitting (`StratifiedGroupKFold` over **75 independent merged groups** from the 84 matched pairs via `utils.merged_groups`) so that matched pairs and any pairs sharing a reused control transcript/locus are strictly constrained to the same fold (0 cross-fold transcript or locus overlaps).
- **Key Findings (75 Merged Groups, 5-Fold CV & 1,000-Iteration Cluster Bootstrap)**:
  - **Residual Covariates-Only**: AUROC `0.4877 ± 0.0754` (within-pair label permutation null, 100 iterations: `0.5007 ± 0.0421`)
  - **Dinucleotide (16 features)**: AUROC `0.7389 ± 0.0527`
  - **3-mer Baseline (64 features)**: AUROC `0.7235 ± 0.0337`
  - **4-mer Baseline (256 features)**: AUROC `0.6999 ± 0.0702`
  - **Dinucleotide + Covariates**: AUROC `0.7388 ± 0.0540`
  - **Sequence Gain over Covariates**: $\Delta\text{AUROC} = +0.2342$ (95% cluster CI `[+0.1379, +0.3241]`, one-sided $p < 0.001$)

## Data Preparation

### 1. Frozen Core (Included — Runs Out of the Box)
The repository includes the frozen 84-pair benchmark files:
- `data/raw/strictly_matched_cohort.csv` (168 rows: 84 positives + 84 matched controls)
- `data/raw/cohort_84_pairs.fa` (168 FASTA sequences)

With Python (`numpy`, `pandas`, `scikit-learn`, `scipy`), the core benchmarks run directly without external downloads:
```bash
python3 run_pair_aware_benchmark.py
python3 evaluate_strictly_matched_signals.py
python3 run_thermo_ablation_strictly_matched.py  # runs sequence vs. covariate ablation; thermodynamic models require Step 2
```

### 2. Optional Local Intermediate Files (Generated from Frozen Core)
- **CD-HIT 80% sequence-identity clustering** (used by `run_final_controls.py`):
  ```bash
  cd-hit-est -i data/raw/cohort_84_pairs.fa -o data/raw/cohort_84_c80 -c 0.80 -n 5 -d 0
  ```
- **Thermodynamic features via Rust `ncrna_core`** (requires ViennaRNA `RNAfold` in `PATH`; used by `run_thermo_ablation_strictly_matched.py`):
  ```bash
  cargo run --release --manifest-path ncrna_core/Cargo.toml -- extract \
    data/raw/cohort_84_pairs.fa data/raw/cohort_84_thermo_features.csv
  ```

### 3. External Reference & Preliminary-Cohort Files (Not Tracked in Git)
The full negative-pool resampling and ascertainment-bias audit scripts (`run_resampling_and_gatekeeper.py`, `run_multi_match_and_discarded_analysis.py`, `run_final_controls.py`, `test_ascertainment_bias.py`) require external reference annotations (excluded via `.gitignore`) and the preliminary 276-transcript feature table:
- `data/raw/Araport11.gff3`: Ensembl Plants **release 63** TAIR10/Araport11 GFF3 annotation (`Arabidopsis_thaliana.TAIR10.63.gff3.gz`; expected attributes: `ID=`, `Parent=`, `biotype=`).
- `data/raw/araport11_tx.fa`: Full Araport11 transcript FASTA from Ensembl Plants **release 63** (combined `Arabidopsis_thaliana.TAIR10.cdna.all.fa.gz` + `Arabidopsis_thaliana.TAIR10.ncrna.fa.gz`, or extracted via `gffread -w data/raw/araport11_tx.fa -g data/raw/TAIR10_genome.fa data/raw/Araport11.gff3`).
- `data/raw/cohort_276_features_v2.csv`: Preliminary 276-transcript cohort (138 EVLncRNAs *Arabidopsis* candidate positives + 138 unmatched generic controls) profiled with `ncrna_core extract` (required for the 54 discarded-candidate breakdown, the 5 excluded `protein_coding` controls, and the ascertainment-bias test).

## Data Sources & Audit Notes
- **EVLncRNAs 3.0:** Plant data retrieved from [EVLncRNAs](https://www.sdklab-biophys.com/EVLncRNAs/) (Nov 2026). Third-party raw files (`.zip`, `.xls`, `lncRNA_plant.csv`) are excluded from tracking; download directly from the source into `data/raw/evlncrnas3_plant/`.
- **Version Note:** Results in tag `v0.1.0` (with-replacement matching) are superseded by the `v0.2.1-audit` release (strictly matched non-replacement cohorts, audited leakage exclusion, 10-fold dinucleotide RF ensemble).
