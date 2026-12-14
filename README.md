# Replication materials for "R Packages for Optimal Stratified Sampling: A Comparative Review"

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24943250.svg)](https://doi.org/10.5281/zenodo.24943250)

Marco Ballin (Istat) and Giulio Barcaroli (independent consultant)

This repository contains the code, the saved results and the data needed to
reproduce all the results of the paper:

> Ballin M., Barcaroli G. (2026). R Packages for Optimal Stratified Sampling:
> A Comparative Review. arXiv preprint arXiv:2612.11531.
> https://doi.org/10.48550/arXiv.2612.11531

## Contents

| File | Description |
|---|---|
| `code.R` | Standalone replication script for all the results of the paper (Sections 4 and 5: Tables 2-5, Figures 1-6 and the numbers quoted in the text). |
| `code.html` | Output of `knitr::spin("code.R")` in the default mode (`"saved"`). |
| `results/main.rds` | Main run (Section 5.4): results of all the methods, partitions of the genetic algorithm, boundaries of the univariate methods, provenance and `sessionInfo()`. |
| `results/stratbr_n.rds` | Additional runs of stratbr with the nominal sample size set to the final one. |
| `results/replications.rds` | The 20 replications of the genetic algorithm and of the Kozak algorithm (Section 5.5, seeds 1001-1020). |
| `results/cran_downloads.csv` | Daily CRAN downloads (RStudio/Posit mirror) of the four packages, 2024-11-01 to 2026-11-07 (Section 4). |
| `results/cran_downloads_2018.csv` | Daily CRAN downloads of the four packages, 2018-01-01 to 2026-11-05. |

## Requirements

R (>= 4.6.0) and the packages stratification, SamplingStrata (>= 1.6),
stratifyR, stratbr, dplyr, tidyr, ggplot2, GGally and scales, all available
from CRAN; cranlogs is needed only to download the CRAN statistics again.
The results of the paper were computed with R 4.6.0 on Windows 10 (x86_64),
with stratification 2.2-7, SamplingStrata 1.6, stratifyR 2.1-0 and
stratbr 1.2; the complete `sessionInfo()` is saved in `results/main.rds`.

## Usage

Set the working directory to this folder and run

```r
source("code.R")          # or knitr::spin("code.R") to produce code.html
```

The mode is set at the beginning of `code.R`:

* `mode <- "saved"` (default): reads the saved results in `results/` and
  rebuilds all the tables, figures and numbers of the paper; the code shown
  in the paper (Section 5.1 and the example of Section 5.3) is always
  executed. About 15 minutes.
* `mode <- "quick"`: recomputes everything with light settings of the
  algorithms (results similar but not identical to those of the paper, saved
  in `results/` with suffix `_quick`). About 30 minutes.
* `mode <- "full"`: recomputes everything with the settings of the paper:
  about 2.3 hours for the main run, 50 minutes for the additional runs of
  stratbr and 18 hours for the 20 replications (about 21 hours in total).
  The replications are saved after each one; if the computation is
  interrupted, running the script again resumes it from the first missing
  replication. Use a new, empty `results_dir` (set in `code.R`), with a copy
  of the two CSV files, so that the saved results are not mixed with the new
  ones.

The figures are written to `figures/`.

## Reproducibility

All random computations are preceded by `set.seed()`. Four complete
executions of the script gave identical results for the Kozak algorithm and
stratifyR, and the last two gave identical results for all the methods,
including the genetic algorithm and stratbr. stratbr runs on a parallel
cluster and is not exactly reproducible: in earlier executions a few of its
results changed by 1-4% (see Section 5.5 and the Computational details of
the paper).

During the example of Section 5.3, stratifyR may print messages such as
`simpleError in optim(...)`: they come from the fitting of candidate
distributions that fails for some families, are handled inside the package
and do not affect the results.

## License

The code is released under the GNU General Public License, version 3 or
later (see `LICENSE`). The files in `results/` are outputs of `code.R`; the
CRAN download counts were retrieved from the RStudio/Posit CRAN mirror with
the R package cranlogs.

## How to cite

Please cite the paper above and, for the replication materials, the version
archived on Zenodo:

> Ballin M., Barcaroli G. (2026). Replication materials for: R Packages for
> Optimal Stratified Sampling: A Comparative Review (version 1.0) [Software].
> Zenodo. https://doi.org/10.5281/zenodo.24943250

The repository is also available at
https://github.com/barcaroli/StratificationPackagesComparison.
