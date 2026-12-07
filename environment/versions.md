# Software versions

## MATLAB side (model building and Sims)

| Software | Version | Notes |
|---|---|---|
| MATLAB | R2025a | |
| Gurobi | 11.0.1 | |
| COBRA Toolbox | 3 | |
| RAVEN Toolbox | 2 | |
| GECKO | 3.2.5 | |
| yeast-GEM | 9.0.2 | shipped as `models/yeast-GEM.mat`, see `models/README.md` |
| Parallel Computing Toolbox | any | only for `build/step3_calibrate_pool_bounds.m` (`cfg.cal_parallel`) and, optionally, Sim 2 |

Solver settings (`setup.m`): Gurobi through COBRA, LP primal feasibility tolerance `feasTol = 1e-9`.

## R side (figures)

| Software | Version used to check the figures for this release |
|---|---|
| R | 4.6.1 |
| ggplot2 | 4.0.4 |
| dplyr | 1.2.1 |
| tidyr | 1.3.2 |
| readr | 2.2.0 |
| patchwork | 1.3.2 |
| scales | 1.4.0 |

The full `sessionInfo()` is in `R_sessionInfo.txt`. To install the packages:

```r
install.packages(c("ggplot2", "dplyr", "tidyr", "readr", "patchwork", "scales"))
```
