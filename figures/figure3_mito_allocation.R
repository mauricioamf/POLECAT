## figure3_mito_allocation.R ----
## Figure 3: enzyme allocation and the mitochondrion (Sims 3 and 4)
##   A  Sim 3 Part A: share of enzyme mass per pool, by carbon source
##   B  Sim 3 Part B: growth sensitivity to the mitochondrial phi
##   C  Sim 4 PART 1: smallest mm and m pool that supports maximal growth,
##      as % of the pool's upper bound
##   D  Sim 4 PART 2: growth sensitivity to the mm pool relative to the m pool
## Layout 2 x 2, assembled with patchwork.
##
## Inputs:  results/sim03/<tag>_sim03a_compartment_burden.csv, <tag>_sim03b_growth_sensitivity.csv
##          results/sim04/<tag>_sim04_reference.csv, <tag>_sim04_sensitivity.csv
##          (<tag> = <kcats>_calibrated)
## Outputs: figures/<tag>_figure3_mito_allocation.{pdf,png}
## Run:     Rscript figures/figure3_mito_allocation.R (from the repository root)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork)
})

## Settings ----------------------------------------------------------------
source(if (file.exists("figures/config.R")) "figures/config.R" else "config.R")
tag      <- "relaxed_calibrated"                   # <kcats>_<version> prefix of the files
fileBurden <- file.path(resultsDir, "sim03", paste0(tag, "_sim03a_compartment_burden.csv"))
fileSens3  <- file.path(resultsDir, "sim03", paste0(tag, "_sim03b_growth_sensitivity.csv"))
fileRef4   <- file.path(resultsDir, "sim04", paste0(tag, "_sim04_reference.csv"))
fileSens4  <- file.path(resultsDir, "sim04", paste0(tag, "_sim04_sensitivity.csv"))
outBase    <- paste0(tag, "_figure3_mito_allocation")

# Carbon sources, in the order of cfg.conditions
conditions <- c("glucose", "galactose", "fructose", "xylose", "malate", "citrate",
                "glycerol", "succinate", "maltose", "mannose", "acetate", "ethanol")

# Compartment -> pool (Step 2, cfg.groups; same as the 'members' column of sim05_pools.csv)
poolOf <- c(c = "c", ce = "c", e = "c", g = "c", gm = "c", p = "c",
            er = "er", erm = "er", lp = "lp", m = "m", mm = "m", n = "n", v = "v", vm = "v")

s3Test   <- "both"     # Sim 3 Part B test to plot ('both' is the only one with grouped m + mm)
s4F     <- 0.25       # Sim 4: f = phi_mm / phi_mito to plot (results do not depend on f)
slopeTol <- 1e-9       # Sim 4: slopes at or below this count as zero

theme_set(theme_polecat() +
            theme(strip.background = element_rect(fill = "grey95")))
xCond <- theme(axis.text.x = element_text(angle = 45, hjust = 1))

## A: share of enzyme mass per pool (Sim 3 Part A) ---------------------------
bu <- read_csv(fileBurden, show_col_types = FALSE)
unmapped <- setdiff(unique(bu$compartment), names(poolOf))
if (length(unmapped) > 0) warning("Compartments without a pool: ", paste(unmapped, collapse = ", "))
poolOrder <- c("c", "m", "er", "n", "v", "lp")
poolNames <- c(c = "Cytosol", m = "Mitochondrion", er = "Endoplasmic reticulum",
               n = "Nucleus", v = "Vacuole", lp = "Lipid particle")

buPool <- bu %>%
  mutate(pool = unname(poolOf[compartment])) %>%
  filter(!is.na(pool)) %>%
  group_by(condition, pool) %>%
  summarise(share = sum(fractionOfTotal, na.rm = TRUE), .groups = "drop") %>%
  mutate(condition = factor(condition, levels = conditions),
         pool      = factor(pool, levels = c(intersect(poolOrder, unique(pool)),
                                             setdiff(unique(pool), poolOrder))),
         pool      = factor(pool, levels = levels(pool),
                            labels = ifelse(levels(pool) %in% names(poolNames),
                                            poolNames[levels(pool)], levels(pool))))

pA <- ggplot(buPool, aes(condition, share, fill = pool)) +
  geom_col(width = 0.8, colour = "grey20", linewidth = 0.15) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = expression(E[c] / sum(E[c], c, "")), fill = "Compartment") +
  xCond

## B: growth sensitivity to the mitochondrial phi (Sim 3 Part B) -------------
sens3 <- read_csv(fileSens3, show_col_types = FALSE) %>%
  filter(test == s3Test) %>%
  mutate(condition = factor(condition, levels = conditions))

condCols <- setNames(c("#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#E31A1C",
                       "#FDBF6F", "#FF7F00", "#CAB2D6", "#6A3D9A", "#B15928", "#4D4D4D"),
                     conditions)

pB <- ggplot(sens3, aes(phi_m_scale, growth_norm, colour = condition)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.2) +
  scale_colour_manual(values = condCols, drop = TRUE) +
  labs(x = expression(phi * " scaling factor"),
       y = expression("Normalized growth (" * mu / mu[scale == 1] * ")"),
       colour = NULL)

## C: smallest pool supporting maximal growth, % of upper bound (Sim 4) ------
ref4 <- read_csv(fileRef4, show_col_types = FALSE) %>%
  filter(abs(f - s4F) < 1e-9) %>%
  transmute(condition,
            mm = 100 * B_mm_ref / B_mm_model,
            mx = 100 * B_m_ref  / B_m_model) %>%
  pivot_longer(c(mm, mx), names_to = "pool", values_to = "pct") %>%
  mutate(condition = factor(condition, levels = conditions),
         pool = factor(pool, levels = c("mm", "mx"),
                       labels = c("Inner mitochondrial membrane", "Mitochondrial matrix (mx)")))

pC <- ggplot(ref4, aes(condition, pct, fill = pool)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "grey20",
           linewidth = 0.15) +
  geom_hline(yintercept = 100, linetype = "dashed") +
  scale_fill_manual(values = c("#D55E00", "#0072B2")) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = expression("Smallest pool at " * mu * "* (% of " * B[p] * ")"), fill = NULL) +
  xCond

## D: sensitivity to the mm pool relative to the mx pool (Sim 4) --------------
# Slopes d(y)/d(frac) near the reference (frac >= 0.75), y = growth or O2 uptake:
# positive = compressing the pool lowers y. Ratio = dy_dmm / dy_dm (dm = matrix,
# mx in the figure). Growth on the left axis, O2 uptake on the right axis.
# Matrix slope zero: no finite ratio (open triangle at the top). Matrix slope
# negative (compressing the matrix raises y): open diamond at the top.
# Inner-membrane slope zero: no ratio ("n.d.").
colMu <- "#D55E00"; colO2 <- "#0072B2"

sens4 <- read_csv(fileSens4, show_col_types = FALSE) %>%
  filter(abs(f - s4F) < 1e-9) %>%
  select(condition, dmu_dmm, dmu_dm, dO2_dmm, dO2_dm) %>%
  pivot_longer(-condition, names_to = c("metric", "pool"),
               names_pattern = "d(mu|O2)_d(mm|m)$", values_to = "slope") %>%
  mutate(metric = tolower(metric)) %>%
  pivot_wider(names_from = pool, values_from = slope) %>%
  mutate(condition = factor(condition, levels = conditions),
         metric    = factor(metric, levels = c("mu", "o2")),
         ratio     = ifelse(mm > slopeTol & m > slopeTol, mm / m, NA_real_),
         infRatio  = mm > slopeTol & abs(m) <= slopeTol,   # matrix slope zero
         oppRatio  = mm > slopeTol & m < -slopeTol,        # matrix compression raises y
         x         = as.numeric(condition) + ifelse(metric == "mu", -0.15, 0.15))

# Right axis = left axis x k (k a power of 10 chosen so that both tops align)
yTop <- 10^ceiling(log10(max(c(sens4$ratio, 100), na.rm = TRUE)))
yBot <- 10^floor(log10(min(c(sens4$ratio, 1), na.rm = TRUE)))

pD <- ggplot(sens4, aes(x, colour = metric)) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey40") +
  geom_point(aes(y = ratio), size = 2.2, na.rm = TRUE) +
  geom_point(data = filter(sens4, infRatio), aes(y = yTop), shape = 2, size = 2.2,
             show.legend = FALSE) +
  geom_point(data = filter(sens4, oppRatio), aes(y = yTop), shape = 5, size = 2.2,
             show.legend = FALSE) +
  geom_text(data = filter(sens4, is.na(ratio) & !infRatio & !oppRatio),
            aes(y = ifelse(metric == "o2", 1 / k, 1), label = "n.d."),
            vjust = -0.8, size = 2.2, show.legend = FALSE) +
  scale_x_continuous(breaks = seq_along(conditions), labels = conditions,
                     expand = expansion(add = 0.5)) +
  scale_y_log10(limits = c(yBot, yTop),
                name = expression(atop("Sensitivity ratio",
                                       (d * y / d * B[mm]) / (d * y / d * B[mx])))) +
  scale_colour_manual(values = c(mu = colMu, o2 = colO2),
                      labels = c(mu = "Growth", o2 = expression(O[2] * " uptake"))) +
  labs(x = NULL, colour = NULL) +
  theme(legend.position = "bottom") +
  xCond

## Assemble -------------------------------------------------------------------
fig <- (pA | pB) / (pC | pD) + plot_annotation(tag_levels = "A")

fig

ggsave(file.path(figuresDir, paste0(outBase, ".pdf")),
       fig, width = 22, height = 16, units = "cm")
ggsave(file.path(figuresDir, paste0(outBase, ".png")),
       fig, width = 22, height = 16, units = "cm", dpi = 300)
