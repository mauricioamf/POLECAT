## figureS2_vanhoek_fluxes.R ----
## Figure S2: exchange fluxes against van Hoek et al. (1998), Sim 9
##   rows    objective: minimal enzyme usage (minProt), minimal distance to data (minDist)
##   columns glucose, O2, CO2 and ethanol
##   lines   model variants; points: measured
## One ggplot with facets (2 x 4).
##
## Inputs:  results/sim09/<tag>_sim09_vanHoek1998.csv (<tag> = <kcats>_calibrated)
## Outputs: figures/<tag>_figureS2_vanhoek_fluxes.{pdf,png}
## Run:     Rscript figures/figureS2_vanhoek_fluxes.R (from the repository root)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork)
})

## Settings ----------------------------------------------------------------
source(if (file.exists("figures/config.R")) "figures/config.R" else "config.R")
tag      <- "relaxed_calibrated"                 # <kcats>_<version> prefix of the Sim 9 file
fileSim9 <- file.path(resultsDir, "sim09", paste0(tag, "_sim09_vanHoek1998.csv"))
outBase  <- paste0(tag, "_figureS2_vanhoek_fluxes")

# Part of the Sim 9 variant name after the objective -> label in the figure
variantLabels <- c(GECKO        = "ecYeastGEM",
                   noPoolBounds = "ecaYeastGEM, no pool bounds",
                   poolBounds   = "ecaYeastGEM, pool bounds")
objectiveLabels <- c(minProt = "Minimal enzyme usage", minDist = "Minimal distance to data")
fluxes     <- c(qGlucose = "Glucose", qO2 = "O[2]", qCO2 = "CO[2]", qEtOH = "Ethanol")
varCols    <- c("#000000", "#E69F00", "#0072B2")

theme_set(theme_polecat() +
            theme(strip.background = element_rect(fill = "grey95")))

## Data -----------------------------------------------------------------------
# Variant names are '<objective>-<model>'; a name without '-' (e.g. 'GECKO') is minProt
s9 <- read_csv(fileSim9, show_col_types = FALSE) %>%
  mutate(objective = ifelse(grepl("-", variant), sub("-.*$", "", variant), "minProt"),
         modelKey  = sub("^[^-]*-", "", variant),
         modelKey  = ifelse(grepl("GECKO", modelKey), "GECKO", modelKey),
         model     = factor(variantLabels[modelKey], levels = variantLabels),
         objective = factor(objectiveLabels[objective], levels = objectiveLabels))

pred <- s9 %>%
  select(objective, model, mu_exp, all_of(paste0(names(fluxes), "_pred"))) %>%
  pivot_longer(all_of(paste0(names(fluxes), "_pred")), names_to = "flux", values_to = "value") %>%
  mutate(flux = factor(fluxes[sub("_pred$", "", flux)], levels = fluxes))

meas <- s9 %>%
  distinct(mu_exp, .keep_all = TRUE) %>%
  select(mu_exp, all_of(paste0(names(fluxes), "_exp"))) %>%
  pivot_longer(all_of(paste0(names(fluxes), "_exp")), names_to = "flux", values_to = "value") %>%
  mutate(flux = factor(fluxes[sub("_exp$", "", flux)], levels = fluxes)) %>%
  tidyr::crossing(objective = factor(objectiveLabels, levels = objectiveLabels))

## Figure -----------------------------------------------------------------------
# One panel per objective: A minimal enzyme usage, B minimal distance to data
fluxPanel <- function(obj) {
  ggplot(filter(pred, objective == obj), aes(mu_exp, abs(value))) +
    geom_line(aes(colour = model, linetype = model), linewidth = 0.7, na.rm = TRUE) +
    geom_point(data = filter(meas, objective == obj), aes(shape = "Measured"),
               size = 1.6, na.rm = TRUE) +
    scale_colour_manual(values = varCols) +
    scale_linetype_manual(values = c("solid", "dashed", "solid")) +
    scale_shape_manual(values = c(Measured = 16)) +
    facet_wrap(~ flux, nrow = 1, scales = "free_y", labeller = label_parsed) +
    labs(x = expression("Dilution rate D (" * h^-1 * ")"),
         y = expression("Flux (mmol " * gDW^-1 * " " * h^-1 * ")"),
         colour = NULL, linetype = NULL, shape = NULL)
}
pA <- fluxPanel(objectiveLabels[["minProt"]])
pB <- fluxPanel(objectiveLabels[["minDist"]])

fig <- (pA / pB) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")

fig

ggsave(file.path(figuresDir, paste0(outBase, ".pdf")),
       fig, width = 20, height = 11, units = "cm")
ggsave(file.path(figuresDir, paste0(outBase, ".png")),
       fig, width = 20, height = 11, units = "cm", dpi = 300)
