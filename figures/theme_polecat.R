## theme_polecat.R ----
## Shared ggplot2 theme and colours of the POLECAT figures.
##
## theme_polecat(): the base every figure starts from (theme_bw, 9 pt, no minor
## grid, compact legend keys). Each script adds its own figure-specific
## elements on top, e.g. theme_set(theme_polecat() + theme(strip.background = ...)).
##
## polecatCols: Okabe-Ito colours with a fixed meaning across figures.

theme_polecat <- function() {
  theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank(),
          legend.key.size  = unit(0.35, "cm"))
}

polecatCols <- c(measured     = "#0072B2",
                 uncalibrated = "#D55E00",
                 calibrated   = "#009E73",
                 massLimit    = "#CC79A7")
