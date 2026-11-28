# Paper I: Bulk RNA-seq simulator benchmark

This directory contains the R code, preprocessed reference datasets,
intermediate benchmark objects, and final result tables used for the manuscript:

"A multidimensional benchmark of bulk RNA-seq simulators for task-specific evaluation of simulation fidelity."

## Benchmark design

Seven bulk RNA-seq simulators were evaluated:

- compcodeR
- powsimR
- seqgendiff
- SimSeq
- SPsimSeq
- Splatter
- SimBU

Five reference datasets were used:

- TEP: 100 samples
- NSCLC: 25 samples
- BRCA: 200 samples
- AD: 150 samples
- LUAD: 100 samples

Count-level analyses use 3000 variance-selected genes.
Network analyses use the top 1000 variance-selected genes as described in the manuscript.

Five evaluation categories are considered:

- Category A: marginal distribution fidelity
- Category B: dependence structure
- Category C: co-expression network topology
- Category D: stability across repeated simulations
- Category E: differential-expression recovery

## Directory structure

```
Paper1_benchmark/
  code/          R analysis scripts
  data/          preprocessed reference matrices and metadata
  intermediate/  simulated matrices and benchmark objects
  results/       result tables and final corrected summaries
  figures/       manuscript and supplementary figures
  run_all.R      execution driver
  README.md      this file
```

## Reference data

The data/ directory contains the preprocessed 3000-gene reference objects
used by the benchmark. Source datasets, accession information, filtering,
sample selection, and preprocessing rules are described in Supplementary
Section S1 of the manuscript.

## Main analysis workflow

Core analysis scripts are located in code/.

Principal stages are:

1. 01_core.R: common functions, simulator wrappers, metrics, and dataset registry.
2. 04_simulation.R: simulation with the seven benchmarked methods.
3. 05_evaluation.R: Categories A, B, C, D, and E metric evaluation.
4. 07_repeated_simulation.R: repeated simulations used for stability analysis.
5. 25_powsimR_stability.R: finalized powsimR stability rerun.
6. 08_statistical_comparisons.R: supporting statistical comparisons.
7. 09_category_ranking.R and 10_dataset_ranking.R: rank summaries.
8. 11_network_threshold_sensitivity.R: network-threshold sensitivity analysis.
9. 12_results_tables.R and 14_supplementary_tables.R: manuscript tables.
10. 15_export_raw_metrics.R: complete metric export.
11. 21_finalize_tables.R: final category-score tables.
12. 18_bootstrap_rank_uncertainty.R: reference-dataset bootstrap rank uncertainty.
13. 19_category_agreement.R: category dissociability analysis.
14. 23_stability_and_ranking_plots.R: corrected Category D and aggregate ranking outputs.
15. 22_manuscript_figures.R and related plotting scripts: final figures.

## Frozen intermediate objects

The intermediate/ directory contains the simulation matrices and benchmark
objects used for the submitted analysis. These allow the evaluation and
summary stages to be reproduced without rerunning every simulator.

Important objects include:

- bench_existing_all.rds
- bench_reps_all.rds
- bench_boot_robustness.rds
- bench_reps_all_powsimR_fixed.rds
- sim_<DATASET>_<SIMULATOR>.rds

## Final corrected results

The results/FINAL directory contains the final corrected category and composite
score tables used in the manuscript. Category C excludes AD from the primary
network analysis, and Category D uses the corrected repeated-simulation
stability analysis.

## Software

R and package versions used for the submitted analysis are reported in
Supplementary Table 19 of the manuscript.

## Reproducibility

Run all commands from the Paper1_benchmark directory.
The supplied run_all.R script is configured to use the included frozen
intermediate objects by default. Full simulator reruns can be enabled
separately because they are substantially more computationally intensive.

All scripts included in code/ were checked for R syntax and for removal of
machine-specific paths and Paper II/CopulaRNAsim dependencies.
