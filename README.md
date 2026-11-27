# plant_ncrna_core

**Leakage-controlled benchmarking of sequence-based functional lncRNA prediction in plants**

This repository contains the frozen benchmark cohort, evaluation pipelines and audit scripts behind the
claim that *sequence composition distinguishes experimentally characterized plant lncRNAs from
annotation-matched ncRNA controls*, together with the cross-species calibration experiments
(Arabidopsis → tomato, pepper, rice) that motivate a matched-negative, multi-draw ensemble.

Tagged release for this README: **`v0.2.3`** (earlier `v0.1.0` results were superseded; see *Changes since v0.1.0*).

---

## Key results (all numbers reproducible with the commands below)

| Experiment | Script | Result |
|---|---|---|
| Matched cohort (84 pairs, 75 merged groups, 5-fold, seed 42) | `run_pair_aware_benchmark.py` | Covariates only 0.479 ± 0.069; dinucleotide 0.729 ± 0.048; 3-mer 0.717 ± 0.030; 4-mer 0.716 ± 0.057; within-pair permutation null 0.499 ± 0.041 |
| Negative definition (same 84 positives; N1 matched ncRNA / N2a Ensembl HT lncRNA / N2b mRNA) | `run_negative_definition_benchmark.py`, `run_negative_covariate_controls.py` | Length+GC alone: N1 0.479, N2a 0.814, N2b 0.857 → unmatched negatives admit a length/GC shortcut |
| Cross-species calibration of unmatched-negative models | `score_fasta_kmer.py`, `fetch_refseq_lnc.sh` | Arabidopsis-trained models over-call low-GC species (tomato, pepper) and under-call GC-rich rice; Arabidopsis RefSeq lncRNAs called at the in-domain FPR (control) |
| Matching stability (10 without-replacement draws) | `run_matching_stability.py` | Out-of-species calibration depends on the draw (SD 0.15–0.25 in "position" units) |
| **Matched-negative ensemble (3 ensembles × 10 draws)** | `run_matching_ensemble.py` | **Dinucleotide RF ensemble:** in-domain AUROC 0.76 ± 0.01; position (0 = like negatives, 1 = like positives): tomato +0.08, pepper +0.02, rice −0.01 → passed the pre-registered criterion (|position| ≤ 0.3 in 3/3 ensembles). 3-mer SVM ensemble failed (pepper +0.36, 0/3). |

Experiments that retrain or audit EVlncRNA-net itself (gene-level re-split, crop test, cross-species
EVlncRNA-net scoring) live in a separate working copy of the EVlncRNA-net repository and are not part of this repo.

---

## Repository layout

| Path | Role |
|---|---|
| `utils.py` | Shared helpers, merged (Union-Find) groups, **central external-data paths** |
| `run_cross_benchmark_rf_svm.py` | Shared feature extraction (dinucleotide/3-mer), models (RF, RBF-SVM), Set A/Set B loaders |
| `rematch_set_B_clean.py` | Clean negative pool construction + rematching of the two mislabeled controls (already applied to the frozen cohort) |
| `build_set_A_groups.py` | Gene-level groups for the EVlncRNA-net plant set (output tracked: `data/raw/set_A_groups.csv`) |
| `run_pair_aware_benchmark.py` | Core matched-cohort benchmark |
| `run_negative_definition_benchmark.py`, `run_negative_covariate_controls.py` | Negative-definition experiments |
| `cross_species_kmer.py` | Train on Arabidopsis, test on other species (Set A) |
| `fetch_refseq_lnc.sh` | Download RefSeq lncRNAs + background transcripts for a species |
| `score_fasta_kmer.py` | Score any FASTA; call rates, position, GC gradient; optional species normalization (negative result, see notes) |
| `run_matching_stability.py`, `run_matching_ensemble.py` | Draw stability and ensemble experiments |
| `results/` | Reference outputs of the runs reported above |
| `legacy/` | Superseded scripts (with-replacement matching, old controls, outdated Zenodo bundle). **Not maintained; may not run.** |

---

## Environment

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.lock --extra-index-url https://download.pytorch.org/whl/cpu
export PY=$(which python)    # fetch_refseq_lnc.sh uses $PY; set it again in every new terminal
```
`requirements.lock` is the full pip freeze of the environment used (includes `torch`, which only the
separate EVlncRNA-net experiments need). All commands below assume this environment is active.

---

## Data preparation

### 1. Included in the repo (runs out of the box)
- `data/raw/strictly_matched_cohort.csv`, `data/raw/cohort_84_pairs.fa` — frozen 84-pair cohort
- `data/raw/set_A_groups.csv` — gene-level groups for Set A (IDs only)
- `data/raw/evlncrnas3_plant/evlncrnas3_ath.fa` — 178 NCBI sequences of EVLncRNAs 3.0 *Arabidopsis* records (fetched from NCBI)
- `data/raw/evlncrnas3_plant/unresolved_ath.csv` — 59 EVLncRNAs 3.0 *Arabidopsis* records with neither AGI locus nor accession (see Limitations)

```bash
python run_pair_aware_benchmark.py      # needs only the files above
```

### 2. External data (not tracked; place under `data/external/` and `data/raw/`)
All scripts read external paths from `utils.py`; override with environment variables
`PNC_EXTERNAL` (default `data/external`), `SET_A_DIR`, `REFSEQ_DIR` if needed.

**a) Araport11 transcripts and annotation (Ensembl Plants release 63)** → `data/raw/`
```bash
B=https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63
wget $B/gff3/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.63.gff3.gz
wget $B/fasta/arabidopsis_thaliana/cdna/Arabidopsis_thaliana.TAIR10.cdna.all.fa.gz
wget $B/fasta/arabidopsis_thaliana/ncrna/Arabidopsis_thaliana.TAIR10.ncrna.fa.gz
gunzip -c Arabidopsis_thaliana.TAIR10.63.gff3.gz > data/raw/Araport11.gff3
gunzip -c Arabidopsis_thaliana.TAIR10.cdna.all.fa.gz Arabidopsis_thaliana.TAIR10.ncrna.fa.gz > data/raw/araport11_tx.fa
grep -c '>' data/raw/araport11_tx.fa     # expected: 54013
```
Use exactly this method (cDNA + ncRNA concatenation). Other extraction routes (e.g. `gffread`) yield a different transcript set and therefore a different negative pool.

**b) EVLncRNAs 3.0 plant table** → `data/raw/evlncrnas3_plant/`
Download the plant data archive (`EVLncRNAs3_plant_data.zip`) from https://www.sdklab-biophysics-dzu.net/EVLncRNAs3/ (Download page), then:
```bash
unzip EVLncRNAs3_plant_data.zip -d data/raw/evlncrnas3_plant/
python -c "import pandas as pd; pd.read_excel('data/raw/evlncrnas3_plant/lncRNA_plant.xls').to_csv('data/raw/evlncrnas3_plant/lncRNA_plant.csv', index=False)"   # needs python-calamine (in requirements.lock)
```
Not redistributed here; follow the database's terms of use. Record your download date.

**c) Set A: EVlncRNA-net plant dataset** → `data/external/evlncrna_net_plant/`
```bash
git clone --depth 1 https://github.com/rice1ee/EVlncRNA_net /tmp/EVlncRNA_net
mkdir -p data/external && cp -r /tmp/EVlncRNA_net/EVLncRNA-net/dataset/plant data/external/evlncrna_net_plant
```
Expected files: `plant_train.fa`, `plant_train_label`, `plant_test.fa`, `plant_test_label`.

**d) RefSeq lncRNA query sets** → `data/external/refseq/`
```bash
for X in "GCF_000001735.4 ath" "GCF_036512215.1 tomato" "GCF_002878395.1 pepper" \
         "GCF_034140825.1 rice" "GCF_902167145.1 maize"; do
  set -- $X; bash fetch_refseq_lnc.sh $1 data/external/refseq/refseq_$2 1000
done
```
Downloads go to a `.part` file and are checked with `gzip -t` before use, so an interrupted run can simply be restarted.
Each folder gets `lnc_1000.fa` (1000 lncRNAs ≥200 nt, seed 42) and `bg_2000.fa` (2000 background transcripts of all types, seed 7, disjoint from the lncRNA sample).
Assemblies: TAIR10.1, SLM_r2.1, UCD10Xv1.1, ASM3414082v1, Zm-B73-REFERENCE-NAM-5.0.

---

## Running the main experiments
```bash
python run_pair_aware_benchmark.py
python run_matching_stability.py          # ~15–20 min (pool construction parses the GFF)
python run_matching_ensemble.py           # ~15–25 min
python score_fasta_kmer.py --fasta data/external/refseq/refseq_pepper/lnc_1000.fa --label "pepper | Set A"
python score_fasta_kmer.py --fasta data/external/refseq/refseq_pepper/lnc_1000.fa --label "pepper | Set B" --train setB
```
Set `SHOW_WARNINGS=1` to surface library warnings (silenced by default for readable output).

### Reproducibility
- All randomness is seeded (CV seed 42; draw seeds 1000+ for stability, 5000+ for ensembles; RefSeq sampling seeds 42/7). Re-runs should match `results/` exactly.
- Environment: `requirements.lock` (pip freeze of the environment used).
- Verified by a clean-clone reproduction from scratch (fresh clone + all data-preparation steps above):
  `run_pair_aware_benchmark.py`, `run_matching_stability.py` and `run_matching_ensemble.py` reproduce
  `results/` exactly (maximum absolute difference 0); RefSeq query mean GC: Arabidopsis 0.393,
  tomato 0.356, pepper 0.368, rice 0.492.

---

## Limitations
- **EVLncRNAs exclusion is incomplete for 59 records** (e.g. APOLO, ASCO, ELENA1) that have neither an AGI locus nor an accession in EVLncRNAs 3.0; they are excluded only if they overlap Set A positives (12-mer ≥ 0.5). Listed in `unresolved_ath.csv`.
- Homology between different loci (paralogs) below the 12-mer containment threshold is not controlled.
- No functionally validated pepper or Solanaceae lncRNAs are available; out-of-species results measure **calibration** (call rates relative to in-domain FPR/sensitivity), not accuracy. In new species, rank-based use is recommended over a fixed threshold (ensemble FPR at 0.5 is ~0.38).
- A residual low-GC preference remains in pepper for the dinucleotide RF ensemble (GC Q1−Q4 call-rate difference +0.17).
- Query sets come from a single source (RefSeq Gnomon lncRNA models).
- Species-background z-normalization was tested and **rejected** (did not fix calibration, did not flatten the GC gradient, did not improve maize AUROC); kept in `score_fasta_kmer.py --normalize` for transparency.

## Changes since v0.1.0
- Negative matching was with replacement (84 rows, 75 unique controls); evaluation now uses merged groups, and new draws are without replacement.
- Two controls were identical to EVLncRNAs functional lncRNAs (AT2G42388.1, AT4G30975.3); rematched.
- Headline numbers changed accordingly (e.g. dinucleotide 0.739 → 0.729; covariates 0.488 → 0.479). The previously reported ΔAUROC (+0.234) predates the label fix and has not been recomputed.
- Superseded scripts moved to `legacy/`.
- v0.2.3: README environment section and `python-calamine` dependency; interruption-safe downloads in `fetch_refseq_lnc.sh`.
