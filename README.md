# Benchmarking clustering workflows for multivariate longitudinal data

Companion materials for *Benchmarking clustering workflows for multivariate longitudinal data using empirical-margin copula resampling* by Cai and colleagues.

The benchmark compares complete workflows that differ in how source records are preprocessed and how synthetic trajectories are clustered. Synthetic participants inherit reference labels from their source group. In the two clinical scenarios, the adjusted Rand index (ARI) measures agreement with those labels at the known cluster count and after selecting the count with the Calinski–Harabasz index (CHI).

## Reproduce the clinical benchmark summaries and figures

Install Python 3 and R with `ggplot2` and `patchwork`. The build was tested with R 4.6.1, ggplot2 4.0.3, and patchwork 1.3.2.

~~~sh
sh scripts/reproduce.sh
~~~

This verifies the released datasets, rebuilds the per-dataset results, reproduces the numerical rows of Table 2 and Tables S2–S3, and renders Figures 1–4 and the supplementary candidate-fit figure in `output/`. It uses saved candidate metrics and timings. It requires neither clinical source-data access nor a new model fit.

| File or directory | Contents |
| --- | --- |
| `data/synthetic/manifest.csv` | Data paths, scenario, preprocessing strategy, seed, and checksums |
| `data/synthetic/SCE2/` | Fifteen complete synthetic trajectory datasets used for the two total-score inputs |
| `data/synthetic/SCE3/` | Forty-nine complete synthetic datasets containing the ten item-derived principal component trajectories |
| `data/results/` | Candidate diagnostics and recovery metrics, elapsed times, and generator fidelity summaries |
| `R/` | Preprocessing, synthesis, PCA, and fitting code |
| `chap/` | CHAP refit scripts and aggregate summaries |

The SCE2 files contain generated total scores and item outcomes. SCE2 fitting uses the two total scores and standardizes them within each dataset. SCE3 fitting uses the supplied visit-level principal component scores. In both scenarios, `subj_num` identifies a synthetic participant, `visit` identifies the scheduled visit, and `condition` is the synthetic reference label. Clustering uses outcome or component trajectories as features. Every dataset contains 400 participants and 14 scheduled visits. SCE2 has three datasets per preprocessing strategy. SCE3 has ten per strategy except MICE-CS, which has nine.

`CC` denotes complete cases. `MICE_CS` and `MICE_L` denote cross-sectional and longitudinal chained equations. `LME_S` and `LME_F` denote selective mixed-model imputation and full mixed-model replacement. Candidate records retain requested and occupied cluster counts. A search is eligible when all four requested counts (2–5) return usable fits with finite ARI and CHI. Selection maximizes CHI within each synthetic dataset, with ties favoring the smaller requested count. ARI at the known count can be reported for a usable fit even when CHI is undefined. SCE3 `BMM` records refer to `mixAK` at the known count. For SCE2 runtime, sum the four candidate times for GBMT and flexmix. KML3D was timed once per joint search.

## Try the workflow

~~~sh
Rscript --vanilla scripts/run_demo.R
~~~

The demo uses independently generated source records. It illustrates preprocessing, eCDF–Gaussian copula resampling, fitting at candidate counts, and evaluation against reference labels. It uses complete cases and visit medians for preprocessing, then base R k-means and Ward clustering. The results go to `output/demo_candidate_metrics.csv`.

To refit a frozen benchmark input with one of the three primary methods, use `scripts/refit_one.R`:

~~~sh
Rscript --vanilla scripts/refit_one.R --scenario=SCE2 --source=CC --seed=1 --method=flexmix --k=2,3,4,5
~~~

Use `--method=GBMT`, `--method=flexmix`, or `--method=KML3D`. The GBMT, flexmix, and KML3D versions recorded for the frozen configurations are 0.1.4, 2.3.21, and 2.4.6.1, respectively. KML3D fits the four-count grid together. Use `REVISION_R_LIB` to point to an existing library when necessary. Checkpoints go to `output/refits/`. The LCMM and mixAK fitting code is included in `R/fits/` for provenance. The original expanded runs could reuse checkpoints and prior fits. Use the included candidate records to reproduce the published LCMM and mixAK summaries.

The source-to-synthetic code requires authorized source-data access. `R/preprocessing.R` contains the preprocessing functions. For the final MICE-CS implementation, `scripts/complete_mice_cs.R` expands the scheduled visit grid before imputation. `scripts/generate_from_completed.R` generates total and item scores from a completed source dataset and prepares the item-derived principal component trajectories. Arguments are documented at the top of each script.

## CHAP and SCE1

The `chap/` directory contains the CHAP Period 2 refit scripts and aggregate summaries. The weekly summaries cover the weeks and measures shown in the manuscript, where both clusters had at least 20 episodes. The refit requires authorized access to the original CHAP data. See [CHAP analysis](chap/README.md).

The article includes the archived SCE1 result for metagenomic trajectories with three or five visits.
