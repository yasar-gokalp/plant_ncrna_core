# results/

Reference outputs. Scripts write their CSV to the repository root (git-ignored); the copies here are the
versions the README and `docs/CLAIMS.md` cite. All were regenerated at v0.3.0 after the A4/B1 fixes.

| File | Produced by | Used for |
|---|---|---|
| `matching_ensemble_results.csv` | `run_matching_ensemble.py --design v1` | withdrawn claim 4; reference for kill-test core validation |
| `matching_ensemble_v2_results.csv` | `run_matching_ensemble.py --design v2` | v2 criteria (V2-3, V2-4) |
| `matching_stability_results.csv` | `run_matching_stability.py` | single-draw variability |
| `negative_definition_benchmark_results.csv` | `run_negative_definition_benchmark.py` | finding 2 |
| `negative_covariate_controls_results.csv` | `run_negative_covariate_controls.py` | finding 2 (length+GC shortcut) |
| `cross_benchmark_results.csv` | `run_cross_benchmark_rf_svm.py` | Set A / Set B within- and cross-set benchmark |
| `cross_species_results.csv` | `cross_species_kmer.py` | Set A train-on-Arabidopsis, test-on-other-species |
| `pre_killtest/` | — | ensemble and stability results before the B1 fix (for comparison) |
| `kill_tests/summary.csv` | every kill test | full verdict history with commits |
| `kill_tests/*.csv` | individual kill tests | per-test details (hits, strata, null distribution, …) |

Cross-species call rates for finding 3 are written next to the query FASTA files
(`data/external/refseq/refseq_<species>/lnc_1000_call_rates.csv`) and logged in `logs/score_*_v2.log`.
