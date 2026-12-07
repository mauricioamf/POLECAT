## figureS1_kcat_tuning.R ----
## Figure S1: kcat changes by sensitivityTuning, all model variants (Sim 8)
## R port of the MATLAB dumbbell plot in sims/sim08_kcat_tuning.m:
##   one row per reaction tuned in any variant ("name (ID) [enzymes]"),
##   one line per variant from the original kcat (open circle) to the tuned kcat
##   (filled circle), with the fold change written to the right; log kcat axis.
## A variant that needed no tuning has one row with an empty rxn: it is in the
## legend, without lines.
##
## Inputs:  results/sim08/sim08_kcat_tuning_all_variants.csv (written by
##          sims/sim08_kcat_tuning.m; columns variant, rxn, rxnName, enzymes,
##          oldKcat, newKcat)
## Outputs: figures/figureS1_kcat_tuning.{pdf,png}
## Run:     Rscript figures/figureS1_kcat_tuning.R (from the repository root)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr)
})

## Settings ----------------------------------------------------------------
source(if (file.exists("figures/config.R")) "figures/config.R" else "config.R")
fileTuning <- file.path(resultsDir, "sim08", "sim08_kcat_tuning_all_variants.csv")
outBase    <- "figureS1_kcat_tuning"
fontSize  <- 14          # pt; all text in the figure scales from this one value
labelRel  <- 0.9         # fold-change labels, relative to fontSize
theme_set(theme_polecat() +
            theme(text         = element_text(size = fontSize),
                  axis.text    = element_text(size = rel(1)),
                  axis.title   = element_text(size = rel(1)),
                  legend.text  = element_text(size = rel(1))))

## Data -----------------------------------------------------------------------
kt <- read_csv(fileTuning, show_col_types = FALSE)
if (!"rxnName" %in% names(kt)) kt$rxnName <- kt$rxn          # older export without names

variants <- unique(kt$variant)                                # file order, as in MATLAB
nT <- length(variants)
dy <- if (nT == 1) 0 else seq(-0.3, 0.3, length.out = nT)     # one offset per variant
names(dy) <- variants

d <- kt %>%
  filter(!is.na(rxn), rxn != "", is.finite(oldKcat), is.finite(newKcat), oldKcat > 0, newKcat > 0)

rx <- unique(d$rxn)                                           # reactions tuned in any variant
rowLab <- d %>%
  distinct(rxn, .keep_all = TRUE) %>%
  mutate(label = sprintf("%s (%s) [%s]", rxnName, rxn, gsub(";", ", ", enzymes))) %>%
  { setNames(.$label, .$rxn) }

d <- d %>%
  mutate(variant = factor(variant, levels = variants),
         y       = match(rxn, rx) + dy[as.character(variant)],
         fold    = sprintf('"" %%*%% "%.3g"', newKcat / oldKcat))   # "x 3.6" as plotmath

## Figure -----------------------------------------------------------------------
cl <- setNames(c("#0072BD", "#D95319", "#EDB120", "#7E2F8E", "#77AC30", "#4DBEEE", "#A2142F")
               [(seq_len(nT) - 1) %% 7 + 1], variants)        # MATLAB 'lines' colours
xr <- range(c(d$oldKcat, d$newKcat))

fig <- ggplot(d) +
  geom_segment(aes(x = oldKcat, xend = newKcat, y = y, yend = y, colour = variant),
               linewidth = 0.8) +
  geom_point(aes(x = oldKcat, y = y, colour = variant, shape = "original kcat"),
             size = 1.8, stroke = 0.9) +
  geom_point(aes(x = newKcat, y = y, colour = variant, shape = "tuned kcat"), size = 1.8) +
  geom_text(aes(x = pmax(oldKcat, newKcat) * 1.3, y = y, label = fold, colour = variant),
            hjust = 0, size = labelRel * fontSize / .pt, show.legend = FALSE, parse = TRUE) +
  scale_colour_manual(values = cl, drop = FALSE) +
  scale_shape_manual(values = c("original kcat" = 1, "tuned kcat" = 16)) +
  scale_x_log10(limits = c(xr[1], xr[2] * 5),                # room for the fold-change labels
                labels = scales::label_math(10^.x, format = log10)) +
  scale_y_reverse(breaks = seq_along(rx), labels = rowLab[rx],
                  limits = c(length(rx) + 0.5, 0.5), expand = c(0, 0)) +
  guides(colour = guide_legend(order = 1, ncol = 1, override.aes = list(shape = 16, linetype = 0)),
         shape  = guide_legend(order = 2, ncol = 1)) +
  labs(x = expression(k[cat] * " (" * s^-1 * ")"), y = NULL, colour = NULL, shape = NULL) +
  theme(legend.position = "bottom",
        legend.box      = "horizontal")

fig

# height grows with the number of tuned reactions
figHeight <- max(8, 4 + 0.45 * length(rx))
ggsave(file.path(figuresDir, paste0(outBase, ".pdf")),
       fig, width = 18, height = figHeight, units = "cm")
ggsave(file.path(figuresDir, paste0(outBase, ".png")),
       fig, width = 18, height = figHeight, units = "cm", dpi = 300)