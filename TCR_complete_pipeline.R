# ==============================================================================
# TCR COMPLETE ANALYSIS PIPELINE
# Clonal analysis of CD8+ TILs: Extended Data Fig. 7d-j, Fig. 3e and Source Data
# ==============================================================================
# One clone definition is used in the whole script:
#   clone      = cells with the same CTaa (CDR3 amino acids of TRA + TRB)
#   clone size = number of cells of that clone, POOLED over the whole object
#                (not counted per sample)
#   category   = Single 1 | Small 2-5 | Medium 6-20 | Large 21-100 | Hyperexpanded >100
# Exceptions: 7j and Fig. 3e use CTstrict (genes + CDR3 nucleotides) and combineTCR with
#             filterMulti = FALSE.
#
# PART A: panels 7d-7j and Fig. 3e, Source Data tables, comparison with the published numbers.
# PART B: additional analyses that are not shown in Extended Data Fig. 7.
# Run from top to bottom. dplyr functions are written with dplyr:: because other
# packages can mask count(), select(), summarise() ...
# ==============================================================================

library(Seurat)
library(scRepertoire)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(ggalluvial)

# ---- Paths: edit only this section ------------------------------------------
tcr_dir <- "path/to/cell_ranger/TCR"   # Cell Ranger output, one folder per sample
# CD8 T cell object with equal WT and KO cell numbers (scRNAseq_complete_pipeline.R,
# PART 5), with the final T1-T9 cluster names in named_cluster
cd8_rds <- "path/to/scRNAseq/Combined_cell/CD8 T cells/CD8_equal/CD8_T_cells_equal_update.rds"
# AUCell scores (scRNAseq_complete_pipeline.R, PART 7), used in PART B only
auc_rds <- "path/to/scRNAseq/AUCell/CD8_T_cells_equal_AUCell_all_scores.rds"
out_dir <- "path/to/output/EDFig7_TCR"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# FALSE: axis text is white, so that it can be typed in the figure layout software.
# TRUE : axis text is shown.
SHOW_TEXT <- FALSE

# ---- Shared names and colours ------------------------------------------------
clusters         <- paste0("T", 1:9)
condition_labels <- c("WT" = "Tet2fl/fl", "KO" = "Tet2KO")
condition_colors <- c("WT" = "#4C7D94", "KO" = "#D5737E")
size_levels      <- c("Hyperexpanded (>100)", "Large (21-100)", "Medium (6-20)",
                      "Small (2-5)", "Single (1)")
clone_colors     <- c("Single (1)"           = "#4B0055",
                      "Small (2-5)"          = "#009B95",
                      "Medium (6-20)"        = "#96D84B",
                      "Large (21-100)"       = "#DF9F0E",
                      "Hyperexpanded (>100)" = "#DF7B7B")

text_col <- if (SHOW_TEXT) "black" else "white"
theme_ed7 <- theme_classic() +
  theme(axis.title        = if (SHOW_TEXT) element_text() else element_blank(),
        axis.text         = element_text(color = text_col, size = 9),
        axis.text.x       = element_text(color = text_col, angle = 45, hjust = 1),
        axis.ticks        = element_line(color = "black"),
        axis.ticks.length = unit(3, "mm"),
        axis.line         = element_line(color = "black"),
        strip.background  = element_rect(fill = "white", color = "black"),
        strip.text        = element_text(color = text_col, face = "bold", size = 10),
        legend.title      = element_blank(),
        legend.text       = if (SHOW_TEXT) element_text() else element_blank())

save_fig <- function(plot, name, width, height) {
  print(plot)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), plot, width = width, height = height)
}
save_csv <- function(df, name) {
  write.csv(df, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE)
}

# ---- Published numbers, used for the comparison ------------------------------
# From the Source Data, sheets "ED Fig. 7f" and "ED Fig. 7g-j".
count_matrix <- function(x) {
  matrix(x, nrow = 5, byrow = TRUE,
         dimnames = list(c("Single (1)", "Small (2-5)", "Medium (6-20)",
                           "Large (21-100)", "Hyperexpanded (>100)"), clusters))
}
paper_7h <- list(
  #                   T1   T2   T3   T4   T5   T6   T7   T8   T9
  WT = count_matrix(c(206, 240,  50,  16,  16,  74,  29,  22,  21,
                        0,   5,   0,   6,   4,  64,  23,  30,   7,
                        0,   0,   0,   0,   1,  25,  13,  14,  12,
                        0,   0,   0,   0,   0,   0,   0,   0,   0,
                        0,   0,   0,   0,   0,  33,  89,  14,  16)),
  KO = count_matrix(c(178,  48, 130,  58,  62,  11,   6,   0,   0,
                        4,   2,   0, 106,  98,   9,   3,   0,   1,
                        0,   0,   1, 138, 132,  10,   4,   0,   0,
                        0,   1,   0,   9,  12,   0,   0,   0,   0,
                        0,   0,   0,   0,   0,   0,   0,   0,   0)))

paper_7f <- data.frame(
  Condition = rep(c("WT", "KO"), c(9, 7)),
  Cluster   = c(clusters, clusters[1:7]),
  Unique_Clones    = c(206, 243, 50, 22, 21, 122, 51, 53, 30,
                       180, 51, 131, 153, 151, 26, 11),
  Shannon_Index    = c(5.3279, 5.4899, 3.912, 3.091, 3.0445, 4.3113, 2.2943, 3.6472, 2.7374, 5.1888, 3.9318, 4.8752, 4.7402, 4.7396, 3.2164, 2.3114),
  Inv_Simpson      = c(206, 241.0643, 50, 22, 21, 27.2068, 2.9556, 21.3333, 7.6863, 178.086, 51, 131, 83.7411, 84.9412, 23.6842, 8.8947),
  Gini_Coefficient = c(0, 0.0081, 0, 0, 0, 0.3471, 0.6364, 0.3019, 0.4345, 0.0109, 0, 0, 0.3834, 0.3771, 0.1128, 0.1399))

# Above the diagonal: Morisita index. Below the diagonal: number of shared clonotypes.
overlap_matrix <- function(x) {
  matrix(x, nrow = 9, byrow = TRUE, dimnames = list(clusters, clusters))
}
paper_7j <- list(
  WT = overlap_matrix(c(
    NA, 0, 0, 0, 0, 0, 0, 0, 0,
    0, NA, 0, 0, 0, 0.001, 0, 0, 0,
    0, 0, NA, 0, 0, 0, 0, 0, 0,
    0, 0, 0, NA, 0, 0.041, 0.003, 0.037, 0,
    0, 0, 0, 0, NA, 0.047, 0.005, 0.038, 0.01,
    0, 1, 0, 5, 5, NA, 0.521, 0.799, 0.64,
    0, 0, 0, 1, 2, 19, NA, 0.545, 0.686,
    0, 0, 0, 2, 2, 24, 14, NA, 0.606,
    0, 0, 0, 0, 1, 7, 4, 6, NA)),
  KO = overlap_matrix(c(
    NA, 0, 0, 0, 0, 0, 0, 0, 0,
    0, NA, 0, 0.045, 0.054, 0, 0, 0, 0,
    0, 0, NA, 0.013, 0.005, 0, 0.01, 0, 0,
    0, 2, 1, NA, 0.674, 0.188, 0.052, 0, 0,
    0, 2, 1, 73, NA, 0.148, 0.033, 0, 0.013,
    0, 0, 0, 12, 10, NA, 0, 0, 0,
    0, 0, 1, 4, 4, 0, NA, 0, 0.138,
    0, 0, 0, 0, 0, 0, 0, NA, 0,
    0, 0, 0, 0, 1, 0, 1, 0, NA)))

check_log <- character(0)
report_check <- function(panel, n_diff) {
  line <- if (n_diff == 0) paste0("MATCH     ", panel)
          else paste0("MISMATCH  ", panel, ": ", n_diff, " values differ from the paper")
  check_log <<- c(check_log, line)
  cat(line, "\n")
}


# ############################################################################
# PART A. Extended Data Fig. 7d-7j
# ############################################################################

# ============================================================================
# A1. Load the Seurat object, rename cells to match the TCR barcodes
# ============================================================================
CD8_T_cells <- readRDS(cd8_rds)

core_bc   <- sub(".*?([ACGT]{10,}-1).*", "\\1", colnames(CD8_T_cells), perl = TRUE)
new_names <- paste0(CD8_T_cells$orig.ident, "_", core_bc)   # e.g. "VAV_04_AAACCTGTCCAGTATG-1"
stopifnot(!any(duplicated(new_names)))
CD8_T_cells <- RenameCells(CD8_T_cells, new.names = new_names)

# Remove TCR columns already in the RDS file, so that old results are not mixed in
old_tcr <- intersect(c("CTgene", "CTnt", "CTaa", "CTstrict", "clonalProportion",
                       "clonalFrequency", "cloneSize"), colnames(CD8_T_cells@meta.data))
for (column in old_tcr) CD8_T_cells[[column]] <- NULL

# ============================================================================
# A2. Load the TCR contigs and add them to the Seurat object
# ============================================================================
contig_files <- c(WT_75 = "WT_75_TCR", WT_89 = "WT_89_TCR",
                  VAV_04 = "KO_04_TCR", VAV_05 = "KO_05_TCR")
contig_list <- lapply(contig_files, function(folder) {
  read.csv(file.path(tcr_dir, folder, "outs/filtered_contig_annotations.csv"))
})

# Two combineTCR settings are tried. The one that reproduces the published cell
# numbers of 7h is kept, and is written to the comparison file.
tcr_settings <- list(
  "removeNA = FALSE, filterMulti = TRUE" = list(removeNA = FALSE, filterMulti = TRUE),
  "removeNA = TRUE, filterMulti = FALSE" = list(removeNA = TRUE,  filterMulti = FALSE))

add_tcr <- function(setting) {
  combined <- combineTCR(contig_list, samples = names(contig_list),
                         removeNA = setting$removeNA, removeMulti = FALSE,
                         filterMulti = setting$filterMulti)
  obj <- combineExpression(combined, CD8_T_cells,
                           cloneCall = "aa", group.by = "sample", proportion = FALSE,
                           cloneSize = c(Single = 1, Small = 5, Medium = 20,
                                         Large = 100, Hyperexpanded = 500))
  # combineExpression counts per sample, so clones are counted again, pooled.
  ct <- as.character(obj$CTaa)
  obj$clone_n <- as.integer(table(ct)[ct])
  obj$Clone_Size_Clean <- factor(
    as.character(cut(obj$clone_n, breaks = c(0, 1, 5, 20, 100, Inf),
                     labels = rev(size_levels))),
    levels = size_levels)
  # Overwrite the two scRepertoire columns, so that every function uses this count
  obj$clonalFrequency <- obj$clone_n
  obj$cloneSize       <- obj$Clone_Size_Clean
  obj$named_cluster <- factor(as.character(obj$named_cluster), levels = clusters)
  obj$Condition     <- factor(as.character(obj$Condition), levels = c("WT", "KO"))
  obj
}

count_7h <- function(meta, cond) {
  keep <- which(meta$Condition == cond & !is.na(meta$CTaa))
  tab  <- table(meta$Clone_Size_Clean[keep], meta$named_cluster[keep])
  tab[rownames(paper_7h[[cond]]), clusters]
}
diff_7h <- function(obj) {
  sum(sapply(c("WT", "KO"), function(cond) {
    sum(count_7h(obj@meta.data, cond) != paper_7h[[cond]])
  }))
}

candidates <- lapply(tcr_settings, add_tcr)
n_diff     <- sapply(candidates, diff_7h)
cat("\nValues of 7h that differ from the paper, for each combineTCR setting:\n")
print(n_diff)
tcr_setting <- names(which.min(n_diff))
cat("=> combineTCR setting used:", tcr_setting, "\n\n")

seurat_obj <- candidates[[tcr_setting]]
metadata   <- seurat_obj@meta.data
report_check("7h (cells per clone size category)", min(n_diff))
report_check("7f, total cell numbers above the bars",
             sum(sapply(c("WT", "KO"), function(cond) {
               sum(colSums(count_7h(metadata, cond)) != colSums(paper_7h[[cond]]))
             })))

cat("Total cells:", nrow(metadata),
    "| with TCR:", sum(!is.na(metadata$CTaa)),
    "| clones:", length(unique(na.omit(metadata$CTaa))), "\n")
shared <- metadata %>%
  dplyr::filter(!is.na(CTaa)) %>%
  dplyr::group_by(CTaa) %>%
  dplyr::summarise(n_condition = dplyr::n_distinct(Condition), .groups = "drop")
cat("CTaa found in both Tet2fl/fl and Tet2KO:", sum(shared$n_condition > 1), "\n")

# ============================================================================
# 7d. UMAP: 50 largest clones
# Clones of equal size can get a different number (and colour) than in the figure.
# ============================================================================
umap <- Embeddings(seurat_obj, reduction = "umap")
metadata$UMAP_1 <- umap[, 1]
metadata$UMAP_2 <- umap[, 2]

top50       <- names(sort(table(metadata$CTaa), decreasing = TRUE))[1:50]
clone_names <- paste0("Clone_", 1:50)
metadata$Top_Clone <- clone_names[match(metadata$CTaa, top50)]
metadata$Top_Clone[is.na(metadata$Top_Clone)] <- "Other"
metadata$Top_Clone[is.na(metadata$CTaa)]      <- "No TCR"
metadata$Top_Clone <- factor(metadata$Top_Clone,
                             levels = c("No TCR", clone_names, "Other"))
top_colors <- c("No TCR" = "grey90",
                setNames(colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(50),
                         clone_names),
                "Other" = "grey70")

fig7d <- ggplot(metadata, aes(UMAP_1, UMAP_2, color = Top_Clone)) +
  geom_point(size = 1.2) +
  scale_color_manual(values = top_colors, name = NULL) +
  guides(color = guide_legend(ncol = 3, override.aes = list(size = 2))) +
  theme_void()
save_fig(fig7d, "EDFig7d_top50_clones", 9, 4.3)
save_csv(metadata %>%
           dplyr::filter(!Top_Clone %in% c("No TCR", "Other")) %>%
           dplyr::group_by(Top_Clone, CTaa) %>%
           dplyr::summarise(n_cells = dplyr::n(), .groups = "drop"),
         "EDFig7d_top50_clones")

# ============================================================================
# 7e. UMAP: clone size. Large clones are drawn last, on top. Grey = no TCR.
# ============================================================================
d7e <- metadata[order(metadata$clone_n, na.last = FALSE), ]

fig7e <- ggplot(d7e, aes(UMAP_1, UMAP_2, color = clone_n)) +
  geom_point(size = 1.2) +
  scale_color_viridis_c(option = "plasma", trans = "log10", breaks = c(1, 20, 100),
                        na.value = "grey80", name = "Clonal frequency\n(log10)") +
  theme_void()
save_fig(fig7e, "EDFig7e_clonal_frequency", 4, 3.5)
save_csv(data.frame(Cell      = rownames(metadata),
                    Genotype  = unname(condition_labels[as.character(metadata$Condition)]),
                    Cluster   = metadata$named_cluster,
                    UMAP_1    = metadata$UMAP_1,
                    UMAP_2    = metadata$UMAP_2,
                    Clone_size = metadata$clone_n),
         "EDFig7e_clonal_frequency")

# ============================================================================
# 7f. Shannon, inverse Simpson, Gini (clusters with at least 5 cells with a TCR)
# Tet2KO T9 has only 1 cell and is not calculated.
# ============================================================================
clone_freq <- function(meta, cond, cluster) {
  keep <- which(meta$Condition == cond & meta$named_cluster == cluster & !is.na(meta$CTaa))
  sort(as.numeric(table(as.character(meta$CTaa[keep]))))
}

diversity_metrics <- function(freq) {
  p <- freq / sum(freq)
  n <- length(freq)
  shannon <- -sum(p * log(p))
  data.frame(Total_Cells        = sum(freq),
             Unique_Clones      = n,
             Shannon_Index      = shannon,
             Shannon_Normalized = shannon / log(n),
             Simpson_Index      = sum(p^2),
             Inv_Simpson        = 1 / sum(p^2),
             Clonal_Dominance   = 1 - shannon / log(n),
             Gini_Coefficient   = 2 * sum(seq_len(n) * freq) / (n * sum(freq)) - (n + 1) / n)
}

diversity_data <- do.call(rbind, lapply(c("WT", "KO"), function(cond) {
  do.call(rbind, lapply(clusters, function(cluster) {
    freq <- clone_freq(metadata, cond, cluster)
    if (sum(freq) < 5) return(NULL)
    cbind(data.frame(Condition = cond, Cluster = cluster), diversity_metrics(freq))
  }))
}))
diversity_data$Condition <- factor(diversity_data$Condition, levels = c("WT", "KO"))
diversity_data$Cluster   <- factor(diversity_data$Cluster, levels = clusters)
print(diversity_data)

m <- merge(diversity_data, paper_7f, by = c("Condition", "Cluster"),
           all = TRUE, suffixes = c("", "_paper"))
report_check("7f (clone number, Shannon, inverse Simpson, Gini)",
             sum(sapply(c("Unique_Clones", "Shannon_Index", "Inv_Simpson", "Gini_Coefficient"),
                        function(v) sum(!(abs(m[[v]] - m[[paste0(v, "_paper")]]) < 0.001) %in% TRUE))))

bar_7f <- function(y, y_max, label, y_breaks = waiver()) {
  ggplot(diversity_data, aes(Cluster, .data[[y]], fill = Condition)) +
    geom_col(position = "dodge", color = "black", linewidth = 0.2) +
    scale_fill_manual(values = condition_colors, labels = condition_labels) +
    scale_y_continuous(limits = c(0, y_max), breaks = y_breaks, expand = c(0, 0)) +
    labs(x = NULL, y = label) +
    theme_ed7
}
fig7f_shannon <- bar_7f("Shannon_Index", 6, "Shannon index", 0:6) +
  geom_text(aes(label = Total_Cells), position = position_dodge(width = 0.9),
            vjust = -0.5, size = 2.5)
fig7f_simpson <- bar_7f("Inv_Simpson", 250, "Inverse Simpson")
fig7f_gini    <- bar_7f("Gini_Coefficient", 0.7, "Gini coefficient")   # T7 = 0.636, the axis must go above 0.64
fig7f <- fig7f_shannon / (fig7f_simpson | fig7f_gini)
save_fig(fig7f, "EDFig7f_diversity", 8, 6)
save_csv(diversity_data %>%
           dplyr::mutate(Genotype = unname(condition_labels[as.character(Condition)]),
                         .before = 1) %>%
           dplyr::select(-Condition),
         "EDFig7f_diversity")

# ============================================================================
# 7g. Lorenz curves
# ============================================================================
lorenz_data <- do.call(rbind, lapply(c("WT", "KO"), function(cond) {
  do.call(rbind, lapply(clusters, function(cluster) {
    freq <- clone_freq(metadata, cond, cluster)
    if (sum(freq) < 5) return(NULL)
    data.frame(Condition = cond, Cluster = cluster,
               Prop_Clones  = seq_along(freq) / length(freq),
               Cumsum_Cells = cumsum(freq) / sum(freq),
               n_clones = length(freq), n_cells = sum(freq))
  }))
}))
lorenz_data$Condition <- factor(lorenz_data$Condition, levels = c("WT", "KO"))

fig7g <- ggplot(lorenz_data, aes(Prop_Clones, Cumsum_Cells, color = Condition)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1) +
  facet_wrap(~Cluster, nrow = 1) +
  scale_color_manual(values = condition_colors, labels = condition_labels) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  labs(x = "Cumulative proportion of clones", y = "Cumulative proportion of cells") +
  theme_ed7
save_fig(fig7g, "EDFig7g_lorenz", 13, 1.9)
save_csv(lorenz_data %>%
           dplyr::mutate(Genotype = unname(condition_labels[as.character(Condition)]),
                         .before = 1) %>%
           dplyr::select(-Condition),
         "EDFig7g_lorenz")

# ============================================================================
# 7h. Proportion of clone size categories
# ============================================================================
clone_dist_data <- metadata %>%
  dplyr::filter(!is.na(Clone_Size_Clean)) %>%
  dplyr::group_by(Condition, named_cluster, Clone_Size_Clean) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(Condition, named_cluster) %>%
  dplyr::mutate(percentage = n / sum(n) * 100, total = sum(n)) %>%
  dplyr::ungroup()

fig7h <- ggplot(clone_dist_data,
                aes(named_cluster, percentage, fill = Clone_Size_Clean)) +
  geom_col(color = "black", linewidth = 0.2) +
  facet_wrap(~Condition, nrow = 2, labeller = labeller(Condition = condition_labels)) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_fill_manual(values = clone_colors, breaks = rev(size_levels)) +
  labs(x = NULL, y = "Percentage of cells (%)") +
  theme_ed7
save_fig(fig7h, "EDFig7h_clone_size_distribution", 5, 5)
save_csv(clone_dist_data %>%
           dplyr::transmute(Genotype = unname(condition_labels[as.character(Condition)]),
                            Cluster = named_cluster,
                            Clone_size_category = Clone_Size_Clean,
                            n_cells = n,
                            Percentage_of_cells = percentage,
                            Total_cells_in_cluster = total),
         "EDFig7h_clone_size_distribution")

# ============================================================================
# 7i. Alluvial plot: clones with more than 5 cells. Same Clone_Size_Clean as 7h.
# ============================================================================
expanded_levels <- c("Hyperexpanded (>100)", "Large (21-100)", "Medium (6-20)")
alluvial_data <- clone_dist_data %>%
  dplyr::filter(Clone_Size_Clean %in% expanded_levels) %>%
  dplyr::transmute(Condition,
                   Genotype = factor(unname(condition_labels[as.character(Condition)]),
                                     levels = unname(condition_labels)),
                   Cluster = named_cluster,
                   Clone_size_category = factor(as.character(Clone_Size_Clean),
                                                levels = expanded_levels),
                   n_cells = n)

strata_colors <- c(condition_colors,
                   setNames(rep("white", 2), unname(condition_labels)),
                   setNames(rep("grey", 9), clusters),
                   clone_colors[expanded_levels])
fig7i <- ggplot(alluvial_data,
                aes(axis1 = Genotype, axis2 = Cluster, axis3 = Clone_size_category,
                    y = n_cells)) +
  geom_alluvium(aes(fill = Condition), width = 1/10, alpha = 0.7) +
  geom_stratum(aes(fill = after_stat(stratum)), width = 1/10,
               color = "black", linewidth = 0.5) +
  scale_fill_manual(values = strata_colors) +
  theme_void() +
  theme(legend.title = element_blank(),
        legend.text  = if (SHOW_TEXT) element_text() else element_blank())
if (SHOW_TEXT) {
  fig7i <- fig7i + geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.5)
}
save_fig(fig7i, "EDFig7i_alluvial", 7.5, 3.7)
save_csv(dplyr::select(alluvial_data, -Condition), "EDFig7i_alluvial")

# ============================================================================
# 7j. TCR overlap between clusters, within each genotype
# Above the diagonal = Morisita index (Frequency)
# Below the diagonal = number of shared clonotypes (Count)
# Same formula as clonalOverlap(method = "morisita") in scRepertoire.
# ============================================================================
overlap_7j <- function(meta, cond, clone_col) {
  keep <- which(meta$Condition == cond & !is.na(meta[[clone_col]]))
  tab  <- unclass(table(as.character(meta[[clone_col]][keep]), meta$named_cluster[keep]))
  out  <- matrix(NA_real_, 9, 9, dimnames = list(clusters, clusters))
  for (i in 1:8) for (j in (i + 1):9) {
    x <- tab[, clusters[i]]
    y <- tab[, clusters[j]]
    out[j, i] <- sum(x > 0 & y > 0)
    out[i, j] <- if (sum(x) == 0 || sum(y) == 0) 0 else
      2 * sum(x * y) / ((sum(x^2) / sum(x)^2 + sum(y^2) / sum(y)^2) * sum(x) * sum(y))
  }
  out
}
# The published 7j was made with filterMulti = FALSE: cells with more than one TRA
# or TRB chain keep all of them. 7j therefore has its own combineTCR call,
# also used for Fig. 3e (the other panels use filterMulti = TRUE).
combined_strict <- do.call(rbind, combineTCR(contig_list, samples = names(contig_list),
                                             removeNA = FALSE, removeMulti = FALSE,
                                             filterMulti = FALSE))
row_strict <- match(rownames(metadata), combined_strict$barcode)
metadata_strict <- metadata
metadata_strict$CTstrict <- combined_strict$CTstrict[row_strict]
metadata_strict$CTaa     <- combined_strict$CTaa[row_strict]

overlap_strict <- lapply(c(WT = "WT", KO = "KO"), overlap_7j, meta = metadata_strict, clone_col = "CTstrict")
overlap_aa     <- lapply(c(WT = "WT", KO = "KO"), overlap_7j, meta = metadata_strict, clone_col = "CTaa")

count_diff <- function(a, b) sum(abs(a - b) > 0.00051, na.rm = TRUE)
report_check("7j (Morisita index and shared clonotypes, CTstrict)",
             count_diff(overlap_strict$WT, paper_7j$WT) + count_diff(overlap_strict$KO, paper_7j$KO))
cat("With CTaa instead of CTstrict in 7j,",
    count_diff(overlap_aa$WT, overlap_strict$WT) + count_diff(overlap_aa$KO, overlap_strict$KO),
    "of 144 values would change.\n")

overlap_long <- function(mat, cond) {
  d <- expand.grid(Cluster_row = clusters, Cluster_column = clusters, stringsAsFactors = FALSE)
  row_i <- match(d$Cluster_row, clusters)
  col_i <- match(d$Cluster_column, clusters)
  data.frame(Genotype       = condition_labels[[cond]],
             Cluster_column = d$Cluster_column,
             Cluster_row    = d$Cluster_row,
             Category       = ifelse(row_i < col_i, "Frequency",
                                     ifelse(row_i > col_i, "Count", NA)),
             Value          = mat[cbind(row_i, col_i)])
}
overlap_data <- rbind(overlap_long(overlap_strict$WT, "WT"),
                      overlap_long(overlap_strict$KO, "KO"))

heatmap_7j <- function(cond) {
  d <- overlap_data[overlap_data$Genotype == condition_labels[[cond]], ]
  d$fill_value <- ifelse(d$Category %in% "Frequency", d$Value, NA)
  d$label      <- ifelse(is.na(d$Value), "NA", as.character(round(d$Value, 3)))
  d$Cluster_row <- factor(d$Cluster_row, levels = rev(clusters))
  ggplot(d, aes(Cluster_column, Cluster_row, fill = fill_value)) +
    geom_tile(color = "black") +
    geom_text(aes(label = label), size = 4) +
    scale_fill_gradientn(colors = c("#A3C8D2", "#FFFFFF", "#D65F39"), na.value = "grey90") +
    labs(title = condition_labels[[cond]], x = NULL, y = NULL) +
    theme_minimal() +
    theme(legend.title = element_blank(), panel.grid = element_blank())
}
save_fig(heatmap_7j("WT") | heatmap_7j("KO"), "EDFig7j_overlap", 14, 4.5)
save_csv(overlap_data, "EDFig7j_overlap")

# ============================================================================
# Fig. 3e. UMAP: clone size with strict clonotypes, same clone definition and
# combineTCR call as 7j (filterMulti = FALSE). No clone is found in two samples, so
# counting per sample or pooled gives the same result. Grey = no TCR.
# ============================================================================
strict_id <- as.character(metadata_strict$CTstrict)
strict_n  <- as.integer(table(strict_id)[strict_id])
d3e <- data.frame(Cell       = rownames(metadata),
                  Genotype   = unname(condition_labels[as.character(metadata$Condition)]),
                  Cluster    = metadata$named_cluster,
                  UMAP_1     = metadata$UMAP_1,
                  UMAP_2     = metadata$UMAP_2,
                  Clone_size = strict_n,
                  Category   = factor(as.character(cut(strict_n, breaks = c(0, 1, 5, 20, 100, Inf),
                                                       labels = rev(size_levels))),
                                      levels = size_levels))
plot_3e <- function(d) {
  ggplot(d, aes(UMAP_1, UMAP_2, color = Category)) +
    geom_point(size = 1.2) +
    scale_color_manual(values = clone_colors, na.value = "grey50", name = NULL) +
    coord_cartesian(xlim = range(d3e$UMAP_1), ylim = range(d3e$UMAP_2)) +
    theme_void()
}
save_fig(plot_3e(d3e), "Fig3e_all", 6.5, 4.8)
save_fig(plot_3e(d3e[d3e$Genotype == condition_labels[["WT"]], ]) + theme(legend.position = "none"),
         "Fig3e_Tet2flfl", 5, 4.8)
save_fig(plot_3e(d3e[d3e$Genotype == condition_labels[["KO"]], ]) + theme(legend.position = "none"),
         "Fig3e_Tet2KO", 5, 4.8)
cat("\nFig. 3e, cells per clone size category:\n")
print(table(d3e$Category, d3e$Genotype, useNA = "ifany"))
save_csv(d3e, "Fig3e_clone_size")

# ============================================================================
# Comparison with the published numbers
# ============================================================================
cat("\n=== COMPARISON WITH THE PUBLISHED NUMBERS ===\n", paste0(check_log, "\n"), sep = "")
writeLines(c(paste("combineTCR (7d-7i):", tcr_setting),
             "combineTCR (7j, Fig. 3e): removeNA = FALSE, filterMulti = FALSE", check_log),
           file.path(out_dir, "comparison_with_published_numbers.txt"))
if (any(grepl("^MISMATCH", check_log))) {
  warning("Some panels do not match the paper. See the MISMATCH lines above.")
}
cat("Figures and tables are in:", out_dir, "\n")


# ############################################################################
# PART B. Additional analyses, NOT shown in Extended Data Fig. 7
# Uses the same clone_n and Clone_Size_Clean as PART A.
# ############################################################################

# ---- B1. Clonal dominance and share of the 10 largest clones -----------------
ratio_data <- do.call(rbind, lapply(c("WT", "KO"), function(cond) {
  do.call(rbind, lapply(clusters, function(cluster) {
    freq <- rev(clone_freq(metadata, cond, cluster))
    if (sum(freq) < 10) return(NULL)
    top_pct <- function(k) sum(head(freq, k)) / sum(freq) * 100
    data.frame(Condition = cond, Cluster = cluster,
               Total_Cells = sum(freq), Unique_Clones = length(freq),
               Top1_Percent     = top_pct(1),
               Top10_Percent    = top_pct(10),
               Top10pct_Clones  = ceiling(length(freq) * 0.1),
               Top10pct_Percent = top_pct(ceiling(length(freq) * 0.1)),
               Top20pct_Percent = top_pct(ceiling(length(freq) * 0.2)))
  }))
}))
ratio_data$Condition <- factor(ratio_data$Condition, levels = c("WT", "KO"))

figB1_dominance <- ggplot(diversity_data, aes(Cluster, Clonal_Dominance, fill = Condition)) +
  geom_col(position = "dodge", color = "black", linewidth = 0.3) +
  scale_fill_manual(values = condition_colors, labels = condition_labels) +
  labs(x = NULL, y = "Clonal dominance (1 - normalized Shannon)") +
  theme_classic()
figB1_top10 <- ggplot(ratio_data, aes(Cluster, Top10_Percent, fill = Condition)) +
  geom_col(position = "dodge", color = "black", linewidth = 0.3) +
  geom_text(aes(label = paste0("n=", Total_Cells)),
            position = position_dodge(width = 0.9), vjust = -0.5, size = 2.5) +
  scale_fill_manual(values = condition_colors, labels = condition_labels) +
  labs(x = NULL, y = "% of cells in top 10 clones") +
  theme_classic()
save_fig(figB1_dominance | figB1_top10, "Supp_dominance_top10", 12, 5)
save_csv(ratio_data, "Supp_ratio_metrics")

# ---- B2. Hyperexpanded clones on the UMAP ------------------------------------
is_hyper <- metadata$Clone_Size_Clean %in% "Hyperexpanded (>100)"
figB2 <- ggplot(metadata, aes(UMAP_1, UMAP_2)) +
  geom_point(data = metadata[!is_hyper, ], color = "grey85", size = 0.5) +
  geom_point(data = metadata[is_hyper, ], aes(color = Condition), size = 1.5, alpha = 0.8) +
  scale_color_manual(values = condition_colors, labels = condition_labels, name = NULL) +
  ggtitle("Hyperexpanded clones (>100 cells)") +
  theme_void()
save_fig(figB2, "Supp_hyperexpanded_UMAP", 5, 4.5)

# ---- B3. Summary tables of clones with more than 5 cells (with 7i) -----------
expanded_by <- function(var) {
  alluvial_data %>%
    dplyr::group_by(.data[[var]], Clone_size_category) %>%
    dplyr::summarise(n = sum(n_cells), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = Clone_size_category, values_from = n, values_fill = 0) %>%
    dplyr::mutate(Total = rowSums(dplyr::pick(dplyr::where(is.numeric))))
}
save_csv(expanded_by("Genotype"), "Supp_expanded_by_genotype")
save_csv(expanded_by("Cluster"),  "Supp_expanded_by_cluster")

group_summary <- alluvial_data %>%
  dplyr::mutate(Group = ifelse(Cluster %in% c("T1", "T2", "T3"),
                               "Stem-like (T1-T3)", "Effector/Exhausted (T4-T9)")) %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(Total_Cells = sum(n_cells), .groups = "drop") %>%
  dplyr::mutate(Percentage = Total_Cells / sum(Total_Cells) * 100)
print(group_summary)
save_csv(group_summary, "Supp_expanded_by_group")

# ---- B4. Overlap between TEFF (T4, T5) and TTEX (T8, T9) ---------------------
get_clones <- function(cond, cl) {
  keep <- which(metadata$Condition == cond & metadata$named_cluster %in% cl & !is.na(metadata$CTaa))
  unique(as.character(metadata$CTaa[keep]))
}
overlap_stats <- do.call(rbind, lapply(c("WT", "KO"), function(cond) {
  eff <- get_clones(cond, c("T4", "T5"))
  tex <- get_clones(cond, c("T8", "T9"))
  shared_n <- length(base::intersect(eff, tex))
  data.frame(Condition = cond, Total_Effector = length(eff), Total_Exhausted = length(tex),
             Shared = shared_n,
             Jaccard_Index = shared_n / (length(eff) + length(tex) - shared_n),
             Overlap_Pct   = shared_n / min(length(eff), length(tex)) * 100)
}))
print(overlap_stats)   # Tet2KO has only 1 cell in T8-T9: do not interpret Overlap_Pct
save_csv(overlap_stats, "Supp_TEFF_TEX_overlap")

# ---- B5. Clone size categories by genotype -----------------------------------
expansion_summary <- clone_dist_data %>%
  dplyr::group_by(Condition, Clone_Size_Clean) %>%
  dplyr::summarise(n = sum(n), .groups = "drop") %>%
  dplyr::group_by(Condition) %>%
  dplyr::mutate(percentage = n / sum(n) * 100, total = sum(n)) %>%
  dplyr::ungroup()
figB5 <- ggplot(expansion_summary, aes(Condition, percentage)) +
  geom_col(aes(fill = Clone_Size_Clean), color = "black", linewidth = 0.3) +
  geom_text(data = dplyr::distinct(expansion_summary, Condition, total),
            aes(y = 102, label = paste0("n=", total)), vjust = 0) +
  scale_fill_manual(values = clone_colors, breaks = rev(size_levels), name = "Clone size") +
  scale_x_discrete(labels = condition_labels) +
  scale_y_continuous(limits = c(0, 110), expand = c(0, 0)) +
  labs(x = NULL, y = "Percentage of cells with TCR (%)") +
  theme_classic()
save_fig(figB5, "Supp_expansion_summary", 4.5, 5)
save_csv(expansion_summary, "Supp_expansion_summary")

# ---- B6. Effector/exhaustion scores by clone size ----------------------------
exhaustion_genes <- c("Plscr1", "Srgap3", "Tox", "Tigit", "Havcr2", "Lag3", "Tnfsf4",
                      "Tnfrsf9", "Tnip3", "Il2rb", "Ctla4", "Pdcd1", "Lgals3", "Entpd1",
                      "Acot7", "Kcnk5", "Csf1", "Klrc1", "Psmb8", "Gzma", "Hmgb2", "Tank",
                      "Etfb", "Sdf2l1", "Psma1", "Fabp5", "Mki67", "Slc43a3", "Pmf1",
                      "Mis18bp1", "Bub1", "Mcm3", "Slc2a8", "Gcnt1", "Nab1", "Sub1",
                      "Psmd9", "Fut8", "Itm2a", "Nedd9", "Ezh2", "Rad21")
DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- AddModuleScore(seurat_obj, features = list(exhaustion_genes),
                             name = "Exhaustion_Score")
# Add only the score column, so that the pooled clone sizes in metadata are kept
metadata$Exhaustion_Score <- seurat_obj$Exhaustion_Score1

# Match AUCell scores by cell name, not by row order
auc_obj  <- readRDS(auc_rds)
auc_name <- paste0(auc_obj$orig.ident, "_",
                   sub(".*?([ACGT]{10,}-1).*", "\\1", colnames(auc_obj), perl = TRUE))
idx <- match(rownames(metadata), auc_name)
cat("Cells not found in the AUCell file:", sum(is.na(idx)), "\n")
metadata$Effector_vs_Exhausted <- auc_obj$Effector_vs_Exhausted[idx]

score_data <- metadata %>%
  dplyr::filter(!is.na(Clone_Size_Clean)) %>%
  dplyr::select(Condition, Clone_Size_Clean, Effector_vs_Exhausted, Exhaustion_Score) %>%
  tidyr::pivot_longer(c(Effector_vs_Exhausted, Exhaustion_Score),
                      names_to = "Score_Type", values_to = "Score")
figB6 <- ggplot(score_data, aes(Clone_Size_Clean, Score, fill = Condition)) +
  geom_violin(alpha = 0.6, scale = "width", position = position_dodge(width = 0.8)) +
  geom_boxplot(width = 0.2, position = position_dodge(width = 0.8),
               outlier.shape = NA, alpha = 0.8) +
  facet_wrap(~Score_Type, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = condition_colors, labels = condition_labels) +
  labs(x = NULL, y = "Score") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(figB6, "Supp_scores_by_clone_size", 8, 6)

score_stats <- metadata %>%
  dplyr::filter(!is.na(Clone_Size_Clean)) %>%
  dplyr::group_by(Condition, Clone_Size_Clean) %>%
  dplyr::summarise(Mean_Effector   = mean(Effector_vs_Exhausted, na.rm = TRUE),
                   Mean_Exhaustion = mean(Exhaustion_Score, na.rm = TRUE),
                   n = dplyr::n(), .groups = "drop")
save_csv(score_stats, "Supp_scores_by_clone_size")

# ---- B7. Correlation between clone size and exhaustion score -----------------
cor_data <- metadata[!is.na(metadata$clone_n), ]
cor_data$Log_Frequency <- log10(cor_data$clone_n + 1)
figB7 <- ggplot(cor_data, aes(Log_Frequency, Exhaustion_Score, color = Condition)) +
  geom_point(alpha = 0.3, size = 0.8) +
  geom_smooth(method = "lm", formula = y ~ x, linewidth = 1.5) +
  scale_color_manual(values = condition_colors, labels = condition_labels) +
  labs(x = "Clone size, log10(n + 1)", y = "Exhaustion score") +
  theme_classic()
save_fig(figB7, "Supp_clone_size_vs_exhaustion", 6, 5)

cor_stats <- do.call(rbind, lapply(c("WT", "KO"), function(cond) {
  d  <- cor_data[which(cor_data$Condition == cond), ]
  ct <- cor.test(d$Log_Frequency, d$Exhaustion_Score, method = "spearman", exact = FALSE)
  data.frame(Condition = cond, Spearman_rho = unname(ct$estimate), P_value = ct$p.value)
}))
print(cor_stats)
save_csv(cor_stats, "Supp_correlations")

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
