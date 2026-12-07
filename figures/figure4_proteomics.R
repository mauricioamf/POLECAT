## figure4_proteomics.R ----
## Figure 4: proteomics integration (Sims 5, 6 and 7)
##   A  Sim 5 PART 3: correlation of predicted and measured abundance of
##      individual enzymes, one value per condition and model
##   B  Sim 6 PART 1: correlation of predicted and measured compartment pool
##      shares, one value per condition and model (compartment models only)
##   C  Sim 7 PART 3: chemostat growth with each condition's measured bounds
## Layout 1 x 3, assembled with patchwork.
##
## Inputs:  results/sim05/<kcats>_sim05_gene_correlations_all.csv
##          results/sim06/<kcats>_sim06_shares.csv
##          results/sim07/<kcats>_sim07_part3_growth.csv
## Outputs: figures/<kcats>_figure4_proteomics.{pdf,png}
## Run:     Rscript figures/figure4_proteomics.R (from the repository root)
## Note:    panel A jitters points horizontally (geom_jitter) without a fixed seed,
##          so the point positions differ slightly between renders.

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(patchwork)
})

## Settings ----------------------------------------------------------------
source(if (file.exists("figures/config.R")) "figures/config.R" else "config.R")
kcats        <- "relaxed"           # kcat variant of the Sim outputs (prefix of the file names)
fileGenes    <- file.path(resultsDir, "sim05", paste0(kcats, "_sim05_gene_correlations_all.csv"))
fileShareTab <- file.path(resultsDir, "sim06", paste0(kcats, "_sim06_shares.csv"))
fileGrowth   <- file.path(resultsDir, "sim07", paste0(kcats, "_sim07_part3_growth.csv"))
outBase      <- paste0(kcats, "_figure4_proteomics")

# Correlation shown in A and B: "spearman" or "pearson"
#   A: spearman -> column 'spearman', pearson -> 'pearsonLog10' (Pearson on log10 abundances)
#   B: spearman -> column 'spearman', pearson -> 'pearson' (Pearson on the shares)
corMeasure   <- "pearson"
# Measured pool shares used in B: "ratio share" (ProMassRatio of all proteins in the
# compartment) or "mass share" (measured mass of the model's enzymes in the pool)
shareMeasure <- "ratio share"

# Model and bound names in the CSVs -> labels in the figure
modelLabels <- c(ecYeastGEMrelaxed   = "ecYeastGEM",
                 uncalibratedRelaxed = "ecaYeastGEM (uncalibrated)",
                 calibratedRelaxed   = "ecaYeastGEM (calibrated)")
boundLabels <- c(none = "no bounds", pools = "pool bounds", enzymes = "enzyme bounds")

theme_set(theme_polecat() +
            theme(legend.text      = element_text(hjust = 0),
                  strip.background = element_rect(fill = "grey95")))

relabel     <- function(x, map) ifelse(x %in% names(map), map[x], x)
modelLevels <- function(m) c(intersect(modelLabels, unique(m)), setdiff(unique(m), modelLabels))
corLab      <- if (corMeasure == "spearman") expression("Spearman " * rho) else "Pearson's r"
modeCols    <- c(batch = "grey60", chemostat = "black")

# One panel of per-condition correlations: box per model, one point per condition
corPanel <- function(d) {
  med <- d %>% group_by(model) %>%
    summarise(med = median(value), n = n(), .groups = "drop")
  ggplot(d, aes(model, value)) +
    geom_boxplot(outlier.shape = NA, width = 0.55, fill = "grey90", colour = "grey30") +
    geom_jitter(aes(colour = growthMode), width = 0.15, height = 0, size = 1.2, alpha = 0.8) +
    geom_text(data = med, aes(y = 1, label = sprintf("median %.2f\nn = %d", med, n)),
              vjust = 1, size = 2.4, lineheight = 0.9) +
    scale_colour_manual(values = modeCols) +
    scale_x_discrete(labels = function(x) sub(" (", "\n(", x, fixed = TRUE)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = corLab, colour = NULL) +
    theme(aspect.ratio = 1)                     # square, like panel C (coord_equal)
}

## A: individual enzymes, per condition (Sim 5 PART 3) ---------------------
genes <- read_csv(fileGenes, show_col_types = FALSE) %>%
  transmute(model = relabel(model, modelLabels), condition, growthMode,
            value = .data[[if (corMeasure == "spearman") "spearman" else "pearsonLog10"]]) %>%
  filter(is.finite(value)) %>%
  mutate(model = factor(model, levels = modelLevels(model)))

pA <- corPanel(genes)

## B: compartment pools, per condition (Sim 6 PART 1) -----------------------
measCol <- if (shareMeasure == "ratio share") "ratioShare" else "massShare"

# Pearson's r on log10 shares per condition and model, as for the enzymes in panel A
shares <- read_csv(fileShareTab, show_col_types = FALSE) %>%
  rename(meas = all_of(measCol)) %>%
  filter(is.finite(meas), is.finite(modelShare), meas > 0, modelShare > 0) %>%
  group_by(model, condition, growthMode) %>%
  summarise(nPools = n(),
            value  = if (n() >= 3) cor(log10(meas), log10(modelShare)) else NA_real_,
            .groups = "drop") %>%
  filter(is.finite(value)) %>%
  transmute(model = relabel(model, modelLabels), condition, growthMode, value) %>%
  mutate(model = factor(model, levels = modelLevels(model)))

pB <- corPanel(shares)

## C: chemostat growth with measured bounds (Sim 7 PART 3) ------------------
gr <- read_csv(fileGrowth, show_col_types = FALSE) %>%
  filter(growthMode == "chemostat") %>%
  mutate(variant  = paste0(relabel(model, modelLabels), ", ", relabel(bounds, boundLabels)),
         variant  = factor(variant, levels = unique(variant)),
         feasible = feasibleAtD == 1,
         fillKey  = ifelse(feasible, as.character(variant), "open"))
nV      <- nlevels(gr$variant)
vCols   <- setNames(rep(c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9"),
                        length.out = nV), levels(gr$variant))
vShapes <- setNames(rep(c(21, 22, 24, 23, 25), length.out = nV), levels(gr$variant))
limC    <- range(0, gr$D, gr$mu, na.rm = TRUE)

pC <- ggplot(gr, aes(D, mu, colour = variant, shape = variant, fill = fillKey)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted") +
  geom_point(size = 2, stroke = 0.8) +
  scale_colour_manual(values = vCols) +
  scale_shape_manual(values = vShapes) +
  scale_fill_manual(values = c(vCols, open = "white"), guide = "none") +
  scale_x_continuous(limits = limC) + scale_y_continuous(limits = limC) +
  coord_equal() +
  labs(x = expression("Measured dilution rate D (" * h^-1 * ")"),
       y = expression(mu[max] * " (" * h^-1 * ")"),
       colour = NULL, shape = NULL) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(fill = unname(vCols))),
         shape  = guide_legend(ncol = 1))

## Assemble -------------------------------------------------------------------
# A and B share the growth-mode legend; C has its own. All legends below the panels.
# C on the left over both rows, A above B on the right. Tags follow the plot order.
design <- "
CA
CB
"
pA2 <- pA + theme(legend.position = "none",   axis.text.x = element_text(size = 6.5))
pB2 <- pB + theme(legend.position = "bottom", axis.text.x = element_text(size = 6.5))
pC2 <- pC + theme(legend.position = "bottom")

fig <- pA2 + pB2 + pC2 +
  plot_layout(design = design, widths = c(1.3, 1)) +
  plot_annotation(tag_levels = "A")

fig

ggsave(file.path(figuresDir, paste0(outBase, ".pdf")),
       fig, width = 24, height = 11, units = "cm")
ggsave(file.path(figuresDir, paste0(outBase, ".png")),
       fig, width = 24, height = 11, units = "cm", dpi = 300)