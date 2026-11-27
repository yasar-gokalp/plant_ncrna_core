# evlncrnanet_audit/

Scripts and evidence for findings 1 and 2 that evaluate or retrain **EVlncRNA-net** itself
(upstream: https://github.com/rice1ee/EVlncRNA_net). They import the upstream model and data code
(`model.py`, `utilis.py`, `config.py`, `data_pro.py`), which is **not** redistributed here.

## How to run

```bash
git clone https://github.com/rice1ee/EVlncRNA_net
cd EVlncRNA_net/EVLncRNA-net
python3 -m venv venv && source venv/bin/activate && pip install -r requirements.txt
cp /path/to/plant_ncrna_core/evlncrnanet_audit/*.py .
python run_eval.py            # published plant checkpoint on the published test set
python leakage_kmer.py        # 12-mer leakage between test and training positives
```
Checkpoints written by the retraining scripts go to `/data/evlncrnanet_ckpt/` (edit the path in the scripts).
**Warning:** `retrain_negative_definition_evlncrnanet.py` deletes existing checkpoints when it resumes; do not
re-run it on a condition whose checkpoints you need (e.g. N2a for the crop test).

## Scripts ↔ findings

| Script | Purpose | Finding |
|---|---|---|
| `run_eval.py`, `run_eval_human.py` | Published checkpoints on the published test sets (plant AUROC 0.920; human 0.898) | 1 |
| `leakage_kmer.py` | 12-mer containment ≥ 0.5 between test and training positives (8/32) | 1 |
| `test_locus_audit.py`, `full_locus_check.py`, `plant_pos_audit.py` | Gene/locus-level leakage via NCBI GeneID (≥ 11/32) and Ensembl IDs (negatives 0/64) | 1 |
| `homology_check.py` | cd-hit-est-2d check (note: default `-s2` hides short isoforms; superseded by 12-mer/GeneID) | 1 |
| `final_audit.py`, `error_analysis.py`, `gc_and_fn_check.py`, `parse_species.py` | Leak-free metrics, error and taxonomic breakdown (test set 90% *Arabidopsis*; maize 0/4) | 1 |
| `retrain_plant_group_cv.py` | Retraining with gene-level grouped CV on Set A (AUROC 0.849) → `plant_group_cv_oof.csv` | 1 |
| `retrain_negative_definition_evlncrnanet.py` | Retraining on negative definitions N1/N2a/N2b → `negative_definition_evlncrnanet_oof.csv` | 2 |
| `crop_test_n2a.py` | Centre-crop test sequences to 200 nt with the N2a checkpoint (0.864 → 0.591) → `crop_test_n2a_results.csv` | 2 |
| `cross_species_evlncrnanet.py`, `score_fasta_evlncrnanet.py` | Arabidopsis-only model; cross-species scores → `cross_species_evlncrnanet_*.csv` | 3 |

## Evidence

- `evlncrna_net_audit_evidence.txt` — summary of the published-checkpoint evaluation and the leakage audit.
- `evlncrna_audit_log.txt`, `audit_scripts_archive.txt` — working log and archived early audit scripts.
- `*.csv` — out-of-fold and test outputs listed above.

These scripts were run once (single seed) on the machine described in the main README; they are not part of
the A1/A2 reproducibility checks.
