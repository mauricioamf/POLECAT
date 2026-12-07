## figureS3_vanhoek_protein.R ----
## Figure S3: protein use along the van Hoek et al. (1998) chemostat, Sim 9
##   A  fraction of the protein budget used (E_tot / P_tot), minimal enzyme usage
##   B  mitochondrial share of enzyme mass (m + mm), compartmentalized models
## Layout 1 x 2, assembled with patchwork. Only the minProt variants are shown:
## under minDist the protein use is not minimized, so it is arbitrary.
##
## Inputs:  results/sim09/<tag>_sim09_vanHoek1998.csv (<tag> = <kcats>_calibrated)
## Outputs: figures/<tag>_figureS3_vanhoek_protein.{pdf,png}
## Run:     Rscript figures/figureS3_vanhoek_protein.R (from the repository root)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(patchwork)
})

## Settings ----------------------------------------------------------------
source(if (file.exists("figures/config.R")) "figures/config.R" else "config.R")
tag       <- "relaxed_calibrated"
fileSim9  <- file.path(resultsDir, "sim09", paste0(tag, "_sim09_vanHoek1998.csv"))
outBase   <- paste0(tag, "_figureS3_vanhoek_protein")

variantLabels <- c(GECKO        = "ecYeastGEM",
                   noPoolBounds = "ecaYeastGEM, no pool bounds",
                   poolBounds   = "ecaYeastGEM, pool bounds")
varCols  <- setNames(c("#000000", "#E69F00", "#0072B2"), variantLabels)
varLines <- setNames(c("solid", "dashed", "solid"), variantLabels)

theme_set(theme_polecat())

## Data -----------------------------------------------------------------------
s9 <- read_csv(fileSim9, show_col_types = FALSE) %>%
  mutate(objective = ifelse(grepl("-", variant), sub("-.*$", "", variant), "minProt"),
         modelKey  = sub("^[^-]*-", "", variant),
         modelKey  = ifelse(grepl("GECKO", modelKey), "GECKO", modelKey),
         model     = factor(variantLabels[modelKey], levels = variantLabels)) %>%
  filter(objective == "minProt")

## Panels -----------------------------------------------------------------------
base <- function(d, y) {
  ggplot(d, aes(mu_exp, .data[[y]], colour = model, linetype = model)) +
    geom_line(linewidth = 0.7, na.rm = TRUE) +
    geom_point(size = 1.3, na.rm = TRUE) +
    scale_colour_manual(values = varCols, drop = FALSE) +
    scale_linetype_manual(values = varLines, drop = FALSE) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = expression("Dilution rate (" * h^-1 * ")"), colour = NULL, linetype = NULL)
}
pA <- base(s9, "prot_fraction") +
  labs(y = expression("Protein budget used (" * E[tot] / P[tot] * ")"))
pB <- base(filter(s9, modelKey != "GECKO"), "mito_share") +
  labs(y = "Mitochondrial share (mx + mm)")

## Assemble -------------------------------------------------------------------
fig <- (pA | pB) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", aspect.ratio = 1)

fig

ggsave(file.path(figuresDir, paste0(outBase, ".pdf")),
       fig, width = 16, height = 9, units = "cm")
ggsave(file.path(figuresDir, paste0(outBase, ".png")),
       fig, width = 16, height = 9, units = "cm", dpi = 300)
