#!/usr/bin/env Rscript
#
# plot_covariates_ggplot.R
#
# Draw the covariate analysis as three small panels, so the reader can see the
# confounding, the model and the collinearity behind it without opening the tables.
#
# Inputs:
#   COVARDIR       results/covariates, holding the tables the Python scripts wrote
#
# Outputs, all PNG:
#   COVARDIR/host_by_country_ggplot.png
#   COVARDIR/mrm_coefficients.png
#   COVARDIR/mrm_collinearity.png
#
# Only ggplot2 is needed, and the tables are read with base R, so nothing else has to
# be installed to run this.

suppressPackageStartupMessages({
  library(ggplot2)
})

# Set the colours + the point a cell's label flips to white
# The high end of the heat scale is the China colour from common/palette.R, so the panels
# sit beside the tree figures without clashing
HEAT_LOW <- "#FFFFFF"
HEAT_HIGH <- "#332288"
EMPTY_COLOUR <- "#F2F2F2"
DARK_LABEL_SHARE <- 0.55

SIGNIFICANT_COLOUR <- "#332288"
NOT_SIGNIFICANT_COLOUR <- "#B0B0B0"
ALPHA <- 0.05

CORRELATION_LOW <- "#FFFFFF"
CORRELATION_HIGH <- "#CC6677"

# Step 1: read the output folder from the command line
args <- commandArgs(trailingOnly = TRUE)
covar_dir <- if (length(args) > 0) args[1] else "results/covariates"

read_table <- function(name) {
  read.delim(file.path(covar_dir, name), sep = "\t", check.names = FALSE,
             stringsAsFactors = FALSE)
}

save_panel <- function(plot, name, width, height) {
  ggsave(file.path(covar_dir, paste0(name, ".png")), plot, width = width, height = height,
         dpi = 200)
}

# Step 2: turn the host x country counts into one row per cell, dropping the totals row
# and the two summary columns, which are labels rather than cells
counts <- read_table("host_by_country.tsv")
counts <- counts[counts$host_species != "total", ]
countries <- setdiff(names(counts), c("host_species", "total", "n_countries"))

cells <- do.call(rbind, lapply(countries, function(country) {
  data.frame(host = counts$host_species, country = country,
             n = as.integer(counts[[country]]), stringsAsFactors = FALSE)
}))
cells$label <- ifelse(cells$n > 0, as.character(cells$n), "")
cells$host <- factor(cells$host, levels = rev(sort(unique(cells$host))))
cells$country <- factor(cells$country, levels = sort(countries))

# Blank cells are shaded flat grey, so a zero does not read as a small count
biggest <- max(cells$n)
cells$fill <- ifelse(cells$n > 0, cells$n, NA)

heatmap <- ggplot(cells, aes(x = country, y = host, fill = fill)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = label,
                colour = n / biggest > DARK_LABEL_SHARE), size = 3, show.legend = FALSE) +
  scale_fill_gradient(low = HEAT_LOW, high = HEAT_HIGH, na.value = EMPTY_COLOUR,
                      name = "genomes") +
  scale_colour_manual(values = c("FALSE" = "#222222", "TRUE" = "white")) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       title = "Genomes per host species per country",
       subtitle = "11 of 13 host taxa occur in a single country") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 0),
        axis.text.y = element_text(face = "italic"),
        panel.grid = element_blank())

save_panel(heatmap, "host_by_country_ggplot", 7.5, 6)

# Step 3: draw the MRM coefficients, the model row left out because it is an R squared
# rather than a coefficient on the same scale
mrm <- read_table("mrm_covariates.tsv")
model_row <- mrm[mrm$term == "model R2", ]
terms <- mrm[mrm$term != "model R2", ]
terms$coefficient <- as.numeric(terms$standardised_coefficient)
terms$p <- as.numeric(terms$p_value)
terms$significant <- terms$p < ALPHA
terms$term <- factor(terms$term, levels = terms$term[order(terms$coefficient)])
terms$annotation <- paste0("p = ", formatC(terms$p, format = "f", digits = 3))

coefficients <- ggplot(terms, aes(x = coefficient, y = term, colour = significant)) +
  geom_vline(xintercept = 0, colour = "#999999", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = coefficient, yend = term), linewidth = 1.2) +
  geom_point(size = 3.4) +
  geom_text(aes(label = annotation), hjust = -0.25, size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c("FALSE" = NOT_SIGNIFICANT_COLOUR,
                                 "TRUE" = SIGNIFICANT_COLOUR),
                      labels = c("FALSE" = paste0("p >= ", ALPHA),
                                 "TRUE" = paste0("p < ", ALPHA)), name = NULL) +
  expand_limits(x = max(terms$coefficient) * 1.35) +
  labs(x = "Standardised coefficient", y = NULL,
       title = "What predicts how related two viruses are",
       subtitle = paste0("Multiple regression on distance matrices, model R2 = ",
                         model_row$standardised_coefficient,
                         ". Geography adds nothing once host is in the model")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.y = element_blank())

save_panel(coefficients, "mrm_coefficients", 7.5, 3.2)

# Step 4: draw how far the covariates track each other, which is the caveat the
# coefficients have to be read with
correlations <- read_table("mrm_predictor_correlations.tsv")
names <- correlations$predictor
pairs <- do.call(rbind, lapply(names, function(other) {
  data.frame(a = correlations$predictor, b = other,
             r = as.numeric(correlations[[other]]), stringsAsFactors = FALSE)
}))
pairs$a <- factor(pairs$a, levels = names)
pairs$b <- factor(pairs$b, levels = rev(names))
pairs$label <- formatC(pairs$r, format = "f", digits = 2)

collinearity <- ggplot(pairs, aes(x = a, y = b, fill = r)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = label, colour = r > DARK_LABEL_SHARE), size = 3,
            show.legend = FALSE) +
  scale_fill_gradient(low = CORRELATION_LOW, high = CORRELATION_HIGH, limits = c(0, 1),
                      name = "r") +
  scale_colour_manual(values = c("FALSE" = "#222222", "TRUE" = "white")) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL,
       title = "How far the covariates track each other",
       subtitle = "Geography, time and BioProject are collinear, so their coefficients cannot be read apart") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 25, hjust = 0), panel.grid = element_blank())

save_panel(collinearity, "mrm_collinearity", 6.5, 5)

cat("wrote three panels into", covar_dir, "\n")
