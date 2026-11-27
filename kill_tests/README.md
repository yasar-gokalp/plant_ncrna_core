# Kill tests

Pre-registered tests that try to break the repository's claims. Criteria are defined in
[`../docs/kill_test_protocol.md`](../docs/kill_test_protocol.md) and were committed before the tests ran;
every amendment is recorded there with its reason. Run everything from the repository root.

Every test appends one line per verdict to `results/kill_tests/summary.csv` (test, verdict, detail, commit,
time). Earlier verdicts are never overwritten, so the file is the full history, including the first,
failing runs of A4 and B1.

## Order and scripts

| Block | Script | What it checks | Criterion (short) |
|---|---|---|---|
| A2 | `a2_fresh_env.sh <clean_clone>` | fresh venv from `requirements.lock` reproduces `results/` | max diff = 0 |
| A4 | `a4_edge_inputs.py` | N/IUPAC, short, empty, duplicate IDs, header-less FASTA, lower case, U, CRLF | no silent score, no crash |
| A5 | `a5_score_invariance.py` | scores independent of order, ID, batch; CLI too | max diff ≤ 1e-12 |
| A6 | `a6_feature_check.py` | k-mer vectors vs hand-computed values | exact |
| B1 | `b1_fold_overlap.py` | train/test share no locus and no 12-mer containment ≥ 0.5 (both directions) | 0 |
| B2 | `b2_blast_homology.py` | BLASTN homologs removed from training; AUROC change | drop ≤ 0.05, lower CI > 0.60 |
| B3 | `b3_query_positive_overlap.py` | RefSeq queries vs positives | 0 among scored queries |
| B6 | `b6_duplicates.py` | identical / substring sequences across positives and all negatives | 0 |
| C1 | `c1_covariates.py` | non-sequence covariates alone (context, biotype, distance, …) | CI contains 0.5 |
| C1b | `c1b_biotype_strata.py` | sequence model within biotype strata | lower CI > 0.5 per stratum |
| C2 | `c2_genomic_context.py` | sequence model within intergenic loci only | lower CI > 0.5, drop ≤ 0.08 |
| C3 | `c3_coding_similarity.py` | ORF length / Fickett vs score; ORF- and Fickett-matched subsets | within-class \|ρ\| < 0.3, drops ≤ 0.05 |
| C4 | `c4_permutation_null.py [--n 100]` | within-pair label permutation of the whole ensemble pipeline | observed > 99th percentile |
| C5 | `c5_crop_test.py` | centre-crop to 200 nt (test only; train+test) | drop ≤ 0.10 |
| v2 | `run_v2.sh`, `v2_criteria.py` | context×biotype matched negatives (V2-1…V2-4) + re-runs | see protocol |
| IV | `iv_incremental_value.py` | ΔAUROC of confounders+dinucleotides vs confounders | lower CI > 0 in 3/3 |

Runners: `run_cheap.sh` (A4–A6, B1, B3, B6), `run_block_c.sh` (C1–C5), `run_v2.sh` (v2).
`check_non_acgt.py` counts non-ACGT characters in all datasets (used to confirm the A4 fix changed no result).

## Design switch

`KT_DESIGN=v1` (default) evaluates the published 4-covariate matched ensembles (seeds 5000+);
`KT_DESIGN=v2` evaluates the context×biotype matched ensembles (seeds 7000+). With v2, verdict names are
prefixed `[v2]` in `summary.csv`.

## Safeguards

- **Core validation.** Tests that re-implement the ensemble CV (`_common.ensemble_oof`) first reproduce the
  published Dinük RF E0 AUROC from `results/matching_ensemble_results.csv` (or the v2 file) to 1e-9 and stop
  otherwise.
- **Cache.** The negative pool, the GFF annotation and out-of-fold scores are cached in `cache/`
  (git-ignored). Delete `cache/` if Araport11, Set A or EVLncRNAs inputs change.
- **Raw values.** Threshold decisions use unrounded values (C3 was decided at 0.299912).
