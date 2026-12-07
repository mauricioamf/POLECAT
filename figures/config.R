## config.R ----
## Paths and shared style for the POLECAT figure scripts.
##
## Every figure script sources this file. Run the figure scripts from the
## repository root (Rscript figures/figure2_chemostat_fva.R) or from figures/.
##
## Defines:
##   polecatRoot  repository root (the folder that holds config.m)
##   resultsDir   results/ (CSV files written by the MATLAB Sims, one folder per Sim)
##   figuresDir   figures/ (rendered figures are written here)
##   theme_polecat(), polecatCols   from theme_polecat.R

polecatRoot <- local({
  d <- normalizePath(getwd(), mustWork = TRUE)
  while (!file.exists(file.path(d, "config.m")) && dirname(d) != d) d <- dirname(d)
  if (!file.exists(file.path(d, "config.m"))) {
    stop("POLECAT repository root not found: run the figure scripts from inside the repository.")
  }
  d
})
resultsDir <- file.path(polecatRoot, "results")
figuresDir <- file.path(polecatRoot, "figures")

source(file.path(figuresDir, "theme_polecat.R"))
