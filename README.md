# T-MAIC

Simulation code and interactive supplement for *Augmenting Matching-Adjusted Indirect Comparisons Under Simple and Covariate-Adaptive Randomization Schemes*.

**[Explore the four studies](https://94enrico.github.io/TMAIC/)** · [Download the interactive supplement](https://github.com/94enrico/TMAIC/raw/refs/heads/main/index.html)

The HTML file works offline in a browser with JavaScript enabled. It contains the reported simulation summaries. The R code generates the simulated samples from the study specifications and seeds. It needs no input datasets or HTML file.

## Run a study

Start a clean R session in the repository root. R 4.4.1 and 4.5.2 were used for the original simulations. The code uses base and recommended R packages, plus `ranger` for Studies 1–3 and `lpSolve` for Study 3. Studies 2 and 3 need `mgcv`. The reference package versions are listed below. To install missing dependencies in a current R installation:

```r
install.packages(c("ranger", "mgcv", "lpSolve"))
```

Source the entry point, then preview a request. Previewing a request lists the intended replications without generating samples or writing results.

```r
source("reproduce.R")
jobs <- reproduce(study = 1, n = 200, scenario = "int", ids = 1:3, preview = TRUE)
print(jobs)
```

Choose an output directory **outside** this repository. A short run checks the installation. Its results are unsuitable for estimating simulation performance.

```r
reproduce(study = 1, n = 200, scenario = "int", ids = 1:3,
          output_dir = "../tmaic-example")
```

The paper uses 5,000 replications per configuration. The complete grid contains 120,000 source–target sample pairs. Allocation ratios, designs and methods reuse the same underlying samples within each replication. A complete run is computationally intensive. Run one study or all four using separate output locations.

```r
# One complete study
reproduce(study = 3, ids = 1:5000, output_dir = "../tmaic-binary")

# All four studies in sequence
reproduce(study = "all", ids = 1:5000, output_dir = "../tmaic-paper",
          workers = 1, resume = TRUE)
```

## From the paper to the code

| Study | Module in `studies/` | Main output | Seed |
| --- | --- | --- | ---: |
| 1 · Allocation imbalance | `01_allocation.R` | `recovery.pdf` and `recovery.csv` | 20260908 |
| 2 · Continuous outcomes | `02_continuous.R` | `sim3_coverage_re.tex` | 20260910 |
| 3 · Binary outcomes | `03_binary.R` | `sim_binary_rd.tex` and `sim_binary_logor.tex` | 20260910 |
| 4 · Randomization | `04_randomization.R` | `sim_randomization.tex` and `universality.pdf` | 20260906 |

Files in `R/` implement calibration, estimation, randomization, augmentation and inference. Files in `reporting/` turn the replication records into tables, figures and numerical summaries. The output folder for each study has the same name as its module without the `.R` extension. The table filenames follow the manuscript. Include the TeX fragments in a document with `graphicx`.

Each study also writes `prose.csv` with numerical comparisons discussed in the text. Studies 2 and 3 write unrounded summaries to `performance.csv` and distinguish comparisons before and after rounding in the prose summaries. Study 3 records arm-specific GAM outcomes in `gam_diagnostics.csv`. The two plots use R's standard PDF device, so typography can differ from the manuscript.

### Selecting configurations

- `study` accepts a paper study number from 1 to 4, a vector of study numbers, or `"all"`. Specify `ids` explicitly using distinct integers in 1–5,000.
- For a single study, select `n` per trial and optionally `scenario`. Omit either argument to include every level of that factor. Study 1 uses 200 or 1,600 and scenarios `"lin"` and `"int"`. The other studies use 100, 200, 400, 800 and 1,600.
- Study 2 uses `"continuous"` and evaluates both target scenarios on the same fitted source data. Study 3 uses `"more_frequent"` and `"less_frequent"`. Study 4 uses `"randomization"` and always generates all six designs. Its Q–Q panels require n = 1,600.
- The full figures and comparisons require the complete settings of the corresponding study. Undefined summaries can occur with very few IDs.

### Checkpoints and parallelism

The default is one worker. A larger `workers` value starts local R workers. Keep the worker count within the available memory and CPU budget. Random streams are assigned by the study design, sample size, replication ID and role. Subsetting IDs preserves those assignments.

Completed blocks are saved locally under `checkpoints/` in each output folder. To continue after an interruption, repeat the same request with `resume = TRUE`. Reuse requires matching sources, settings, R version, platform and checked package versions. Use a fresh output directory for a different configuration. Run only one process per destination.

## Interpreting the results

- **Study 1.** Each recovery ratio uses the common replication IDs with valid estimates of both means and their contrast for MAIC, the method under evaluation and oracle T-MAIC. The intervals reflect paired Monte Carlo uncertainty. The naive Chen estimator applies only to the interaction scenario.
- **Study 2.** To reproduce the printed table, relative efficiency is the squared ratio of marginal empirical standard deviations rounded individually to four decimal places. The interactive supplement uses full-precision variances on common valid replications. Six entries differ by 0.01 between these conventions.
- **Study 3.** Relative efficiency uses the common valid replications for MAIC, the selected method and the oracle. Success is calculated over all attempted replications. Confidence interval coverage is conditional on interval availability. The diagnostics distinguish failures of the learner from losses due to the logit domain.
- **Study 4.** Variance ratios use the theoretical oracle variance for the corresponding randomization family. The Q–Q plots standardize the error relative to the population truth by its empirical standard deviation.

## Reference environments

The original runs used `ranger` 0.18.0, `mgcv` 1.9-1 and `lpSolve` 5.6.23 where applicable. Study 1 used R 4.4.1 for 1,642 sample pairs and R 4.5.2 for 18,358. The R 4.4.1 IDs were 1–400 for int/200, 1–408 for int/1600, 1–410 for lin/200, and 1–418 plus 421–426 for lin/1600. The remaining Study 1 pairs used R 4.5.2 with `Matrix` 1.7-4, `Rcpp` 1.1.2 and `RcppEigen` 0.3.4.0.2. Studies 2–4 used R 4.4.1.

Each invocation uses the active R environment throughout. Package versions, numerical libraries and platforms may affect individual fits, convergence flags and rounded results. Graphics devices can also change the appearance of a PDF.
