## figureS4_pool_masses.R ----
## Figure S4: enzyme mass per compartment pool, model against measured (Sim 5)
##   A  batch (reference condition)
##   B  glucose-limited chemostat (reference condition)
## Bars per pool: measured mass of the model's enzymes, simulated pool mass E_p of
## the uncalibrated and the calibrated model, and the calibrated mass limit B_p / phi_p.
## Log y-axis (masses span 1e-4 to 400 mg gDW^-1). Layout 1 x 2, patchwork.
##
## Inputs:  results/sim05/<kcats>_sim05_pools.csv
## Outputs: figures/<kcats>_figureS4_pool_masses.{pdf,png}
## Run:     Rscript figures/figureS4_pool_masses.R (from the repository root)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(patchwork)
})

## Settings ----------------------------------------------------------------
source(if (file.exists("figures/config.R")) "figures/config.R" else "config.R")
kcats     <- "relaxed"                   # kcat variant of the Sim outputs (file-name prefix)
filePools <- file.path(resultsDir, "sim05", paste0(kcats, "_sim05_pools.csv"))
outBase   <- paste0(kcats, "_figureS4_pool_masses")

poolOrder <- c("m", "c", "er", "n", "v", "lp")    # mitochondrion first
yMin      <- 1e-4                                 # bottom of the log axis (mg gDW^-1)

theme_set(theme_polecat() +
            theme(panel.grid.major.x = element_blank(),
                  legend.text      = element_text(hjust = 0)))

## Data -----------------------------------------------------------------------
pl <- read_csv(filePools, show_col_types = FALSE)

serLevels <- c("E_p, uncalibrated", "E_p, calibrated", "B_p / phi_p, calibrated")
serLabels <- c("E_p, uncalibrated"       = '"ecaYeast-GEM, uncalibrated"',
               "E_p, calibrated"         = '"ecaYeast, calibrated"',
               "B_p / phi_p, calibrated" = '"Maximal enzyme mass ("*B[c] / phi[c]*", calibrated)"')
serFill   <- c("E_p, uncalibrated"       = polecatCols[["uncalibrated"]],
               "E_p, calibrated"         = polecatCols[["calibrated"]],
               "B_p / phi_p, calibrated" = polecatCols[["massLimit"]])
serLine   <- serFill
measCol   <- polecatCols[["measured"]]     # measured mass, drawn as a dashed line
poolLevels <- c(intersect(poolOrder, pl$pool), setdiff(pl$pool, poolOrder))
compNames <- c(m = "Mitochondrion", c = "Cytosol", er = "Endoplasmic reticulum",
               n = "Nucleus", v = "Vacuole", lp = "Lipid particle")
compLab   <- ifelse(poolLevels %in% names(compNames), compNames[poolLevels], poolLevels)

poolMass <- function(cd) {
  bind_rows(
    tibble(pool = pl$pool, series = "E_p, uncalibrated",
           value = pl[[paste0("E_uncalibratedRelaxed_", cd)]]),
    tibble(pool = pl$pool, series = "E_p, calibrated",
           value = pl[[paste0("E_calibratedRelaxed_", cd)]]),
    tibble(pool = pl$pool, series = "B_p / phi_p, calibrated",
           value = pl$massAllowed_calibrated)) %>%
    filter(is.finite(value), value > 0) %>%
    mutate(pool   = factor(pool, levels = poolLevels),
           series = factor(series, levels = serLevels))
}
measMass <- function(cd) {
  tibble(pool = pl$pool, value = pl[[paste0("measMass_", cd)]]) %>%
    filter(is.finite(value), value > 0) %>%
    mutate(pool = factor(pool, levels = poolLevels))
}
batch <- poolMass("batch");     batchM <- measMass("batch")
chemo <- poolMass("chemostat"); chemoM <- measMass("chemostat")
yMax  <- 10^ceiling(log10(max(batch$value, chemo$value, batchM$value, chemoM$value)))

## Panels -----------------------------------------------------------------------
# Bars drawn as rectangles from the bottom of the log axis (yMin) up to the value:
# geom_col would start them at 10^0 = 1 mg and draw smaller values downward.
nS   <- length(serLevels)
barW <- 0.8 / nS
barX <- function(d) as.numeric(d$pool) + (as.integer(d$series) - (nS + 1) / 2) * barW

massPanel <- function(d, m) {
  d <- d %>% mutate(x = barX(d), top = pmax(value, yMin))
  ggplot(d) +
    geom_rect(aes(xmin = x - 0.46 * barW, xmax = x + 0.46 * barW, ymin = yMin, ymax = top,
                  fill = series, colour = series), linewidth = 0.4) +
    geom_segment(data = m, aes(x = as.numeric(pool) - 0.45, xend = as.numeric(pool) + 0.45,
                               y = value, yend = value, linetype = "Measured"),
                 colour = measCol, linewidth = 0.6) +
    scale_x_continuous(breaks = seq_along(poolLevels), labels = compLab,
                       expand = expansion(add = 0.5)) +
    scale_y_log10(labels = scales::label_math(10^.x, format = log10), expand = c(0, 0)) +
    coord_cartesian(ylim = c(yMin, yMax)) +
    scale_fill_manual(values = serFill, labels = function(x) parse(text = serLabels[x]),
                      drop = FALSE) +
    scale_colour_manual(values = serLine, labels = function(x) parse(text = serLabels[x]),
                        drop = FALSE) +
    scale_linetype_manual(values = c(Measured = "22"), labels = "Measured (model enzymes)") +
    guides(linetype = guide_legend(order = 1, override.aes = list(colour = measCol)),
           fill = guide_legend(order = 2), colour = guide_legend(order = 2)) +
    labs(x = "Compartment",
         y = expression("Enzyme mass, " * Sigma[j] * E[c * "," * j] * " (mg " * gDW^-1 * ")"),
         fill = NULL, colour = NULL, linetype = NULL) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
pA <- massPanel(batch, batchM)
pB <- massPanel(chemo, chemoM)

## Assemble -------------------------------------------------------------------
fig <- (pA | pB) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")

fig

ggsave(file.path(figuresDir, paste0(outBase, ".pdf")),
       fig, width = 18, height = 9, units = "cm")
ggsave(file.path(figuresDir, paste0(outBase, ".png")),
       fig, width = 18, height = 9, units = "cm", dpi = 300)