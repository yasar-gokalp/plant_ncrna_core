# plant_ncrna_core

**A leakage- and shortcut-controlled audit of sequence-based functional lncRNA prediction in plants**

This repository contains the data-preparation, benchmarking and audit code behind three findings about
functional plant lncRNA prediction, plus a pre-registered kill-test suite that was run against our own
positive claim and withdrew it.

Tagged release for this README: **`v0.3.2`** (see *Changes*). Claim ledger: [`docs/CLAIMS.md`](docs/CLAIMS.md).
Kill-test protocol (criteria fixed before running, with all amendments): [`docs/kill_test_protocol.md`](docs/kill_test_protocol.md).

---

## Findings at a glance

| # | Finding | Status | Key numbers |
|---|---|---|---|
| 1 | The EVlncRNA-net plant test set leaks at gene level (isoforms of test genes in training) | stands | ≥ 11/32 test positives share a gene with training; leaked positives 8/8 correct vs 15/24 clean (p = 0.047, post hoc); AUROC 0.920 → 0.895 without leaked items (CIs overlap, drop not demonstrable; sensitivity 0.72 → 0.63, MCC 0.66 → 0.58); retrained on gene-level splits 0.849 |
| 2 | Unmatched negatives admit a length/GC shortcut | stands | length+GC alone: 0.814 (Ensembl lncRNA), 0.857 (mRNA) vs 0.465 (matched); centre-crop to 200 nt: EVlncRNA-net 0.864 → 0.591 |
| 3 | Arabidopsis-trained models mis-calibrate across species; within species the error tracks GC | stands | 3-mer SVM "position" (0 = called like negatives, 1 = like positives): tomato 0.85, pepper 0.92, Arabidopsis control −0.09, rice −0.41 |
| 4 | A matched-negative ensemble carries a sequence signal and fixes cross-species calibration | **withdrawn** | failed kill tests C1, C1b, v2 (V2-1b, V2-4), IV |
| 5 | Whatever the negative design leaves unmatched becomes the shortcut | new | unmatched → length/GC (0.81–0.86); 4-covariate matched → annotation class/context (non-sequence model 0.84); context×biotype matched → length (covariates 0.68 ≈ sequence 0.685) |
| 6 | Sequence composition adds no demonstrable information beyond known confounders | new (not proof of absence) | confounders only 0.845–0.857; + dinucleotides 0.863–0.869; ΔAUROC +0.010 to +0.018, all 95% CIs include 0 (upper bounds ≤ +0.057) |

Details, evidence level and limitations for every row: [`docs/CLAIMS.md`](docs/CLAIMS.md).
Anticipated objections and answers (Turkish): [`docs/DEFENSE_NOTES.md`](docs/DEFENSE_NOTES.md).

### Kill-test summary

The protocol was committed before any test was run. Every result, including failures, is appended to
[`results/kill_tests/summary.csv`](results/kill_tests/summary.csv) with the commit it ran on.

| Block | Tests | Outcome |
|---|---|---|
| A — reproducibility & robustness of inputs | A1 clean clone, A2 fresh env, A4 edge inputs, A5 score invariance, A6 feature correctness | all pass (A4 after a fix: FASTA validation + ACGT-only k-mer normalisation) |
| B — leakage & data integrity | B1 fold overlap, B2 BLAST paralogs, B3 query/positive overlap, B6 duplicates | all pass (B1 after a fix: homology-aware CV groups; effect < 0.005 AUROC) |
| C — shortcuts | C1 non-sequence covariates, C1b biotype strata, C2 genomic context, C3 coding similarity, C4 permutation null, C5 crop | **C1, C1b fail**; C2, C4, C5 pass; C3 passes at threshold (0.2999 < 0.3) |
| v2 — context×biotype matched negatives | V2-1, V2-1b, V2-2, V2-3, V2-4 + B/C re-runs | **V2-1b, V2-4 fail** (length shortcut returns) |
| IV — incremental value of sequence | ΔAUROC (confounders + dinucleotides vs confounders) | **fail** |
| D, E | robustness and cross-species accuracy of claim 4 | not run — claim withdrawn |

---

## Repository layout

| Path | Role |
|---|---|
| `utils.py` | Shared helpers: FASTA loading, merged (Union-Find) CV groups incl. homology, homology-aware KFold, central external-data paths |
| `annotation_context.py` | Araport11 GFF3 → genomic context (intergenic / antisense / intronic / overlapping), biotype, v2 strata |
| `run_cross_benchmark_rf_svm.py` | Shared feature extraction (dinucleotide/3-mer), validated FASTA reader, models (RF, RBF-SVM), Set A/Set B loaders |
| `rematch_set_B_clean.py` | Clean negative pool + rematching of two mislabeled controls (already applied to the frozen cohort) |
| `build_set_A_groups.py` | Gene-level groups for the EVlncRNA-net plant set (`data/raw/set_A_groups.csv`) |
| `run_pair_aware_benchmark.py` | Matched-cohort benchmark (84 pairs) |
| `run_negative_definition_benchmark.py`, `run_negative_covariate_controls.py` | Negative-definition experiments (finding 2) |
| `cross_species_kmer.py`, `score_fasta_kmer.py`, `fetch_refseq_lnc.sh` | Cross-species scoring and RefSeq query sets (finding 3) |
| `run_matching_stability.py`, `run_matching_ensemble.py` | Matched-negative draws and ensembles; `--design v1` (4 covariates) or `v2` (context×biotype strata) |
| `kill_tests/` | Pre-registered kill-test suite — see [`kill_tests/README.md`](kill_tests/README.md) |
| `kill_tests/validation/` | Validation of the audit itself: planted-flaw simulations (`v_planted.py`, `v_context.py`), comparison with coding-potential tools (`v_consensus.py`, `v_pfam.py`) |
| `tests/` | Unit tests (`test_homology.py`: fast homology grouping equals the reference implementation) |
| `slurm/`, `envs/`, [`TRUBA.md`](TRUBA.md) | HPC/SLURM job scripts, conda/Apptainer environments, cluster guide |
| `docs/` | Protocol, claim ledger, defence notes |
| `results/` | Reference outputs — see [`results/README.md`](results/README.md) |
| `logs/` | Logs of every kill-test and re-baselining run |
| `legacy/` | Superseded scripts and an earlier Rust prototype (`legacy/ncrna_core`). Not maintained. |

Experiments that evaluate or retrain EVlncRNA-net itself (leakage audit, gene-level re-split, crop test,
cross-species EVlncRNA-net scoring) are in [`evlncrnanet_audit/`](evlncrnanet_audit/README.md); they run
inside a clone of the upstream EVlncRNA-net repository.

---

## Environment

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.lock --extra-index-url https://download.pytorch.org/whl/cpu
export PY=$(which python)    # used by fetch_refseq_lnc.sh and the kill-test runners; set it in every new terminal
sudo apt install ncbi-blast+ # only for kill test B2
```
`requirements.lock` is the full pip freeze of the environment used (it includes `torch`, which only the
separate EVlncRNA-net experiments need). Python 3.12.

---

## Data preparation

### 1. Included in the repo
- `data/raw/strictly_matched_cohort.csv`, `data/raw/cohort_84_pairs.fa` — frozen 84-pair cohort
- `data/raw/set_A_groups.csv` — gene-level groups for Set A (IDs only)
- `data/raw/evlncrnas3_plant/evlncrnas3_ath.fa` — 178 NCBI sequences of EVLncRNAs 3.0 *Arabidopsis* records
- `data/raw/evlncrnas3_plant/unresolved_ath.csv` — 59 EVLncRNAs 3.0 *Arabidopsis* records with neither AGI locus nor accession

```bash
python run_pair_aware_benchmark.py      # needs only the files above
```

### 2. External data (not tracked)
Paths are read from `utils.py`; override with `PNC_EXTERNAL` (default `data/external`), `SET_A_DIR`, `REFSEQ_DIR`.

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
Use exactly this method (cDNA + ncRNA concatenation); other extraction routes yield a different negative pool.

**b) EVLncRNAs 3.0 plant table** → `data/raw/evlncrnas3_plant/`
Download `EVLncRNAs3_plant_data.zip` from https://www.sdklab-biophysics-dzu.net/EVLncRNAs3/ (Download page), then:
```bash
unzip EVLncRNAs3_plant_data.zip -d data/raw/evlncrnas3_plant/
python -c "import pandas as pd; pd.read_excel('data/raw/evlncrnas3_plant/lncRNA_plant.xls').to_csv('data/raw/evlncrnas3_plant/lncRNA_plant.csv', index=False)"   # needs python-calamine (in requirements.lock)
```
Not redistributed here; follow the database's terms of use.

**c) Set A: EVlncRNA-net plant dataset** → `data/external/evlncrna_net_plant/`
```bash
git clone --depth 1 https://github.com/rice1ee/EVlncRNA_net /tmp/EVlncRNA_net
mkdir -p data/external && cp -r /tmp/EVlncRNA_net/EVLncRNA-net/dataset/plant data/external/evlncrna_net_plant
```

**d) RefSeq lncRNA query sets** → `data/external/refseq/`
```bash
for X in "GCF_000001735.4 ath" "GCF_036512215.1 tomato" "GCF_002878395.1 pepper" \
         "GCF_034140825.1 rice" "GCF_902167145.1 maize"; do
  set -- $X; bash fetch_refseq_lnc.sh $1 data/external/refseq/refseq_$2 1000
done
```
Each folder gets `lnc_1000.fa` (1000 lncRNAs ≥ 200 nt, seed 42) and `bg_2000.fa` (2000 background transcripts,
seed 7). Downloads are verified with `gzip -t`, so an interrupted run can simply be restarted.
Expected mean GC of `lnc_1000.fa`: Arabidopsis 0.393, tomato 0.356, pepper 0.368, rice 0.492.

---

## Running

### Main experiments
```bash
python run_pair_aware_benchmark.py
python run_negative_definition_benchmark.py
python run_negative_covariate_controls.py
python run_cross_benchmark_rf_svm.py
python run_matching_stability.py                 # ~15 min (pool construction parses the GFF)
python run_matching_ensemble.py --design v1      # ~20 min
python run_matching_ensemble.py --design v2      # ~20 min
for sp in ath tomato pepper rice; do
  python score_fasta_kmer.py --fasta data/external/refseq/refseq_$sp/lnc_1000.fa --label "$sp | Set A"
done
```
Scripts write their CSV to the repo root (git-ignored); reference copies are in `results/`.
Set `SHOW_WARNINGS=1` to surface library warnings. FASTA problems (duplicate IDs, empty or short sequences,
non-ACGT characters) are always reported on stderr.

### Kill tests
```bash
bash kill_tests/run_cheap.sh            # A4–A6, B1, B3, B6
bash kill_tests/a2_fresh_env.sh /path/to/clean/clone
python kill_tests/b2_blast_homology.py
bash kill_tests/run_block_c.sh          # C1–C5
python kill_tests/c1b_biotype_strata.py
bash kill_tests/run_v2.sh               # v2 ensemble + v2 criteria + B/C re-runs
python kill_tests/iv_incremental_value.py
```
Each test first checks that its re-implementation reproduces the published ensemble AUROC exactly and stops
otherwise. See [`kill_tests/README.md`](kill_tests/README.md).

### Reproducibility
- All randomness is seeded: CV 42; stability draws 1000+; v1 ensembles 5000+; v2 ensembles 7000+; RefSeq sampling 42/7.
- Verified from a clean clone with all data-preparation steps (A1) and in a fresh environment built from
  `requirements.lock` (A2): maximum absolute difference to `results/` = 0.

---

## Limitations
- 84 functional positives, Arabidopsis only; all confidence intervals are wide.
- 59 EVLncRNAs 3.0 *Arabidopsis* records have neither AGI nor accession; they can be excluded from the negative pool only via 12-mer overlap.
- Biotype ("ncRNA" vs "lncRNA" in Araport11) partly reflects annotation history; the annotation shortcut may mix biology with ascertainment of well-studied loci, which this data cannot separate.
- The N1 comparison EVlncRNA-net vs dinucleotide RF gives Δ +0.012 [−0.053, +0.076] (74 homology-aware groups, `results/audit/n1_evlncrnanet/`): no difference could be shown, which is not evidence of equivalence. The earlier −0.009 was replaced because its source file is lost.
- No validated pepper or Solanaceae lncRNAs; cross-species results measure calibration, not accuracy. Cross-species over-calling persists in query subsets length/GC-matched to the Arabidopsis positives (pepper 0.57 → 0.52), so it is not explained by GC alone; the Arabidopsis RefSeq control is shorter (median 342 nt) than the other species' queries (950–1320 nt).
- The EVlncRNA-net test set is 90% *Arabidopsis*; EVlncRNA-net was retrained with a single seed.
- "Intergenic" means "not overlapping any protein-coding gene", not "far from genes": 76% of intergenic positives lie within 1 kb of a coding gene (median 292 bp). The context classifier (`annotation_context.py`) was spot-checked against ThaleMine/Araport11 descriptions for 3 loci (1 confirmed antisense, 1 consistent intergenic, 1 inconclusive) but not systematically validated; `kill_tests/context_spotcheck.py` lists loci for manual checking.
- No independent external validation yet (protocol block F).

## Changes
**v0.4.0** (4 Dec 2026) — HPC/TRUBA readiness and determinism.
- `utils.homology_groups`: sparse-matrix implementation, identical groups to the original (kept as
  `_homology_groups_reference`, checked by `tests/test_homology.py`); all Araport11 transcripts (52k) in ~1 min, ~3.5 GB.
- Matching now uses `np.argsort(..., kind="stable")`: with tied distances the default sort picked different negatives on
  different CPUs (41/100 seeds affected). Re-baselined stability, v1/v2 ensembles, kill tests and validation: ensemble AUROC
  changed by ≤0.004; one verdict flipped at its threshold (C3 amendment 2: max |ρ| 0.2999 → 0.3054 vs 0.30, PASS → FAIL).
  Rows from this run are stamped `fed90b7+v0.4.0(commitlenmemiş)`; `record()` now appends `-dirty` when tracked .py files
  differ from HEAD. FX rows were not re-run.
- Stability draws and ensembles run in parallel (`PNC_N_JOBS` / `SLURM_CPUS_PER_TASK`); verified byte-identical to serial.
- `slurm/`, `envs/` (conda + Apptainer), [`TRUBA.md`](TRUBA.md); network steps stop with a clear error when `PNC_OFFLINE=1`.
- `kill_tests/validation/`: planted-flaw validation of the audit, context-shortcut simulation, coding-potential comparison.

**v0.3.2** (27 Nov 2026) — EVlncRNA-net audit scripts and evidence added (`evlncrnanet_audit/`); finding 1 restated
with the leak-free AUROC (drop not demonstrable; sensitivity/MCC drop); finding 3 restated (GC tracks the error
within species, not the sole cause).

**v0.3.1** (27 Nov 2026) — final kill-test protocol (all amendments and results) in `docs/`; `results/cross_species_results.csv`
regenerated with the EVlncRNA-net scores included (set `EVNET_SCORES` to the score file from the EVlncRNA-net working copy).

**v0.3.0** (27 Nov 2026)
- Pre-registered kill-test suite (`kill_tests/`, `docs/kill_test_protocol.md`); results in `results/kill_tests/`.
- Fixes found by the kill tests: FASTA validation and ACGT-only k-mer normalisation (A4); homology-aware CV
  groups in `merged_groups` and the ensemble outer folds (B1). Re-baselined all affected analyses. Findings
  1–3 are unchanged; the only shifted number is the matched-negative (N1) length+GC baseline, 0.479 → 0.465
  (74 instead of 75 CV groups; still chance level). Pair-aware dinucleotide AUROC 0.729 → 0.735.
- New: `annotation_context.py`, `run_matching_ensemble.py --design v2`, claim ledger and defence notes.
- Claim 4 (matched-negative ensemble) withdrawn; findings 5 and 6 added.
- Rust prototype moved to `legacy/ncrna_core`.

**v0.2.3** — environment section, `python-calamine`, interruption-safe RefSeq downloads; clean-clone verification.

**since v0.1.0** — negative matching without replacement and merged groups; two mislabeled controls rematched;
superseded scripts moved to `legacy/`.
