## figure2_chemostat_fva.R ----
## Figure 2: glucose chemostat (Sim 1) and flux variability (Sim 2)
##   A  ecYeastGEM                    exchange fluxes over growth rate
##   B  ecaYeastGEM (uncalibrated)    exchange fluxes over growth rate
##   C  ecaYeastGEM (calibrated)      exchange fluxes over growth rate
##   D  FVA: cumulative distribution of the ranges of variable reactions, all models
## Layout 2 x 2, assembled with patchwork. Glucose only.
##
## Inputs:  results/sim01/<kcats>_{uncalibrated,calibrated}_sim01_chemostat_all_carbon_sources.csv
##          results/sim02/<kcats>_sim02_fva_ranges.csv
## Outputs: figures/<kcats>_figure2_chemostat_fva.{pdf,png}
## Run:     Rscript figures/figure2_chemostat_fva.R (from the repository root)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork)
})

## Settings ----------------------------------------------------------------
source(if (file.exists("figures/config.R")) "figures/config.R" else "config.R")
kcats   <- "relaxed"                  # kcat variant of the Sim outputs (prefix of the file names)
# Sim 1 output of each compartment-model version (each file also holds ecYeastGEM)
fileSim1Uncal <- file.path(resultsDir, "sim01",
                           paste0(kcats, "_uncalibrated_sim01_chemostat_all_carbon_sources.csv"))
fileSim1Calib <- file.path(resultsDir, "sim01",
                           paste0(kcats, "_calibrated_sim01_chemostat_all_carbon_sources.csv"))
# Sim 2, long table of ranges
fileFVA       <- file.path(resultsDir, "sim02", paste0(kcats, "_sim02_fva_ranges.csv"))
outBase       <- paste0(kcats, "_figure2_chemostat_fva")

geckoName    <- paste0("ecYeastGEM", kcats)        # model name of ecYeastGEM in the Sim 1 CSVs
carbonSource <- "glucose"

# Sim 2: models to show (name in the CSV = label) and the condition
fvaModels    <- c(GEM   = "YeastGEM",
                  ecYeastGEM   = "ecYeastGEM",
                  uncalibrated = "ecaYeastGEM (uncalibrated)",
                  calibrated   = "ecaYeastGEM (calibrated)")
fvaCondition <- "D0.10"                            # 'D0.10', 'D0.25', 'D0.35' or 'batch'
zeroTol      <- 1e-9                               # range above this = variable (cfg.s02_zeroTol)

theme_set(theme_polecat() +
            theme(legend.text      = element_text(hjust = 0),
                  legend.background = element_rect(fill = alpha("white", 0.8))))

## A-C: chemostat fluxes (Sim 1) ---------------------------------------------
readSim1 <- function(file) read_csv(file, show_col_types = FALSE) %>%
  filter(condition == carbonSource)
s1u <- readSim1(fileSim1Uncal)
s1c <- readSim1(fileSim1Calib)

chemo <- bind_rows(
  s1c %>% filter(model == geckoName) %>% mutate(panel = "ecYeastGEM"),
  s1u %>% filter(model != geckoName) %>% mutate(panel = "ecaYeastGEM (uncalibrated)"),
  s1c %>% filter(model != geckoName) %>% mutate(panel = "ecaYeastGEM (calibrated)")) %>%
  select(panel, growthRate, carbonFlux, oxygenFlux, co2Flux, ethanolFlux) %>%
  pivot_longer(-c(panel, growthRate), names_to = "flux", values_to = "value") %>%
  mutate(flux = factor(flux, levels = c("carbonFlux", "oxygenFlux", "co2Flux", "ethanolFlux"),
                       labels = c("Glucose", "O2", "CO2", "Ethanol")))
if (nrow(chemo) == 0) {
  stop("No Sim 1 rows for ", carbonSource, ": check the file names and geckoName.")
}

fluxCols <- c(Glucose = "#0072B2", O2 = "#D55E00", CO2 = "#009E73", Ethanol = "#CC79A7")
fluxLabs <- c(Glucose = "Glucose", O2 = expression(O[2]), CO2 = expression(CO[2]),
              Ethanol = "Ethanol")
yMax <- max(chemo$value, na.rm = TRUE)

# flux legend drawn once, inside panel A
chemoPanel <- function(nm, showLegend = FALSE) {
  d <- filter(chemo, panel == nm)
  ggplot(d, aes(growthRate, value, colour = flux)) +
    geom_line(linewidth = 0.8) +
    scale_colour_manual(values = fluxCols, labels = fluxLabs, drop = FALSE) +
    coord_cartesian(xlim = c(0, max(d$growthRate, na.rm = TRUE)), ylim = c(0, yMax)) +
    labs(x = expression("Growth rate " * mu * " (" * h^-1 * ")"),
         y = expression("Flux (mmol " * gDW^-1 * " " * h^-1 * ")"), colour = NULL) +
    theme(legend.position = if (showLegend) c(0.02, 0.98) else "none",
          legend.justification = c(0, 1))
}
pA <- chemoPanel("ecYeastGEM", showLegend = TRUE)
pB <- chemoPanel("ecaYeastGEM (uncalibrated)")
pC <- chemoPanel("ecaYeastGEM (calibrated)")

## D: flux variability (Sim 2) -------------------------------------------------
fva <- read_csv(fileFVA, show_col_types = FALSE) %>%
  filter(condition == fvaCondition, model %in% names(fvaModels),
         is.finite(range), range > zeroTol)
if (nrow(fva) == 0) stop("No Sim 2 rows for condition ", fvaCondition, ".")
fvaMed <- fva %>% group_by(model) %>% summarise(med = median(range), n = n(), .groups = "drop")
fva <- fva %>%
  left_join(fvaMed, by = "model") %>%
  mutate(label = factor(sprintf("%s\nmedian %.3g, n = %d", fvaModels[model], med, n),
                        levels = sprintf("%s\nmedian %.3g, n = %d", fvaModels[fvaMed$model],
                                         fvaMed$med, fvaMed$n)[match(names(fvaModels),
                                                                     fvaMed$model)] %>%
                          na.omit()))

pD <- ggplot(fva, aes(range, colour = label)) +
  stat_ecdf(geom = "step", linewidth = 0.8) +
  scale_x_log10(breaks = 10^seq(-7, 4, 2), labels = scales::label_math(10^.x, format = log10)) +
  scale_colour_manual(values = c("#000000", "#E69F00", "#56B4E9",
                                 "#009E73")[seq_len(nlevels(fva$label))]) +
  coord_cartesian(xlim = c(1e-7, 1e4), ylim = c(0, 1)) +
  labs(x = expression("Variability range (mmol " * gDW^-1 * " " * h^-1 * ")"),
       y = "Cumulative fraction", colour = NULL) +
  theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0),
        legend.key.height = unit(0.6, "cm"))

## Assemble -------------------------------------------------------------------
fig <- ((pA | pB) / (pC | pD)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.title = element_text(size = 9))

fig

ggsave(file.path(figuresDir, paste0(outBase, ".pdf")),
       fig, width = 18, height = 16, units = "cm")
ggsave(file.path(figuresDir, paste0(outBase, ".png")),
       fig, width = 18, height = 16, units = "cm", dpi = 300)
