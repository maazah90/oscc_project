############################################################
# Pakistani vs Indian vs TCGA OSCC comparison
# Updated:
#   1. Noise-gene filtering applied before TMB.
#   2. TMB calculated on the noise-filtered MAFs, 38 Mb,
#      same logic as the main script.
#   3. Same noise-gene exclusion list across all cohorts.
#   4. Sample manifests retained (optional zero-fill for TMB).
#   5. TMB figure has medians + pairwise Wilcoxon p-values.
############################################################

library(data.table)
library(dplyr)
library(stringr)
library(maftools)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(tidyr)
library(uwot)
library(patchwork)
library(TCGAbiolinks)

output_dir <- "one_final_figures_directory_to_rule_them_all"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

theme_pub <- function(base_size = 14) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      plot.title = element_text(
        face = "bold", size = base_size + 2, hjust = 0.5
      ),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold"),
      legend.position = "right",
      panel.grid.major.y = element_line(color = "grey90"),
      strip.text = element_text(face = "bold")
    )
}

palette_cohort <- c(
  Pakistani = "#D55E00",
  TCGA_EUR = "#0072B2",
  Indian = "#009E73",
  PJL = "#CC79A7"
)

############################################################
# GENE SETS
############################################################

ddr_genes <- toupper(c(
  "ATM", "BRCA1", "BRCA2", "CHEK2", "ATR", "CHEK1"
))

wnt_genes <- toupper(c(
  "CTNNB1", "APC", "AXIN1", "AXIN2",
  "TCF7L2", "LRP5", "LRP6", "DKK1"
))

pi3k_genes <- toupper(c(
  "PIK3CA", "PIK3R1", "AKT1", "AKT2",
  "PTEN", "MTOR", "TSC1", "TSC2"
))

ras_genes <- toupper(c(
  "KRAS", "NRAS", "HRAS", "BRAF",
  "MAP2K1", "MAP2K2", "MAPK1"
))

driver_genes <- unique(toupper(c(
  "TP53", "CDKN2A", "NOTCH1", "FAT1",
  wnt_genes, pi3k_genes, ras_genes, ddr_genes
)))

noise_genes <- toupper(c(
  "TTN", "MUC16", "MUC4", "MUC5AC", "MUC5B",
  "OBSCN", "DST", "FLG", "DNAH1", "DNAH2",
  "DNAH5", "DNAH8", "RYR1", "AHNAK2", "PCLO",
  "UBR4", "LRP1", "HMCN2", "EPPK1", "MUC12",
  "PLEC", "SPTBN5", "APOB", "SBF2", "BLTP1",
  "CSMD2"
))

############################################################
# HELPER FUNCTIONS
############################################################

clean_gene <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- trimws(toupper(sub("[,;].*$", "", x)))
  x[x %in% c("", ".", "NA", "N/A")] <- NA
  x
}

safe_col <- function(df, col, default = NA) {
  if (col %in% names(df)) {
    df[[col]]
  } else {
    rep(default, nrow(df))
  }
}

get_recurrent <- function(maf_df, pct = 5, n_samples = NULL) {
  if (is.null(n_samples)) {
    n_samples <- n_distinct(maf_df$Tumor_Sample_Barcode)
  }
  
  maf_df %>%
    group_by(Hugo_Symbol) %>%
    summarise(
      freq = n_distinct(Tumor_Sample_Barcode),
      .groups = "drop"
    ) %>%
    mutate(freq_pct = freq / n_samples * 100) %>%
    filter(freq_pct >= pct) %>%
    pull(Hugo_Symbol)
}

get_top20 <- function(maf_df) {
  maf_df %>%
    count(Hugo_Symbol, sort = TRUE) %>%
    slice_head(n = 20) %>%
    pull(Hugo_Symbol)
}

jaccard_index <- function(a, b) {
  denom <- length(union(a, b))
  if (denom == 0) return(NA_real_)
  length(intersect(a, b)) / denom
}

# ---------------------------------------------------------
# build_tmb(): replaces the old complete_tmb_manifest().
#   * runs maftools::tmb() on the (noise-filtered) MAF
#   * checks every MAF barcode is in the sample manifest
#   * zero_fill = FALSE -> identical to the main script
#                          (only samples present in the MAF)
#   * zero_fill = TRUE  -> manifest samples with no retained
#                          mutations are added with TMB = 0
# ---------------------------------------------------------
build_tmb <- function(maf_obj, sample_ids, cohort_label,
                      captureSize = 38, zero_fill = FALSE) {
  
  tmb_df <- as.data.frame(tmb(maf_obj, captureSize = captureSize))
  
  if (!all(tmb_df$Tumor_Sample_Barcode %in% sample_ids)) {
    bad <- setdiff(tmb_df$Tumor_Sample_Barcode, sample_ids)
    stop(cohort_label, ": MAF barcodes not found in manifest, e.g. ",
         paste(head(bad, 3), collapse = ", "))
  }
  
  tmb_df$Cohort <- cohort_label
  
  if (zero_fill) {
    missing_ids <- setdiff(sample_ids, tmb_df$Tumor_Sample_Barcode)
    if (length(missing_ids) > 0) {
      zero_rows <- data.frame(
        Tumor_Sample_Barcode = missing_ids,
        total = 0,
        total_perMB = 0,
        Cohort = cohort_label,
        stringsAsFactors = FALSE
      )
      tmb_df <- bind_rows(tmb_df, zero_rows)
    }
  }
  
  if (anyDuplicated(tmb_df$Tumor_Sample_Barcode)) {
    stop("Duplicate barcodes in TMB table for ", cohort_label)
  }
  
  tmb_df
}

############################################################
# CONVERT ANNOVAR OUTPUT TO MAF FORMAT
############################################################

convert_annovar_to_maf <- function(file) {
  
  df <- fread(file, data.table = FALSE)
  
  required <- c(
    "Chr", "Start", "End", "Ref", "Alt",
    "Gene.ensGene", "ExonicFunc.ensGene"
  )
  
  stopifnot(all(required %in% names(df)))
  
  df$Chr <- as.character(df$Chr)
  df$Start <- as.numeric(df$Start)
  df$End <- as.numeric(df$End)
  df$Ref <- as.character(df$Ref)
  df$Alt <- as.character(df$Alt)
  
  df <- df[
    !is.na(df$Gene.ensGene) &
      df$Gene.ensGene != "" &
      !is.na(df$Chr) &
      !is.na(df$Start) &
      !is.na(df$Ref) &
      !is.na(df$Alt),
  ]
  
  maf <- data.frame(
    Hugo_Symbol = clean_gene(df$Gene.ensGene),
    Chromosome = gsub("^chr", "", df$Chr),
    Start_Position = df$Start,
    End_Position = df$End,
    Reference_Allele = toupper(df$Ref),
    Tumor_Seq_Allele2 = toupper(df$Alt),
    Variant_Classification = ifelse(df$Func.ensGene == "splicing",
                                    "splicing", df$ExonicFunc.ensGene),
    
    Variant_Type = ifelse(
      nchar(df$Ref) == 1 & nchar(df$Alt) == 1,
      "SNP",
      "INDEL"
    ),
    
    Tumor_Sample_Barcode = sub(
      "\\.hg38_multianno$",
      "",
      tools::file_path_sans_ext(basename(file))
    ),
    
    HGVSp_Short = if (
      "AAChange.ensGene" %in% names(df)
    ) {
      sapply(
        strsplit(as.character(df$AAChange.ensGene), ":"),
        function(x) tail(x, 1)
      )
    } else {
      NA_character_
    },
    
    CADD = suppressWarnings(
      as.numeric(safe_col(df, "CADD_phred"))
    ),
    
    SIFT = safe_col(df, "SIFT_pred"),
    PolyPhen = safe_col(df, "Polyphen2_HDIV_pred"),
    
    SAS_AF = suppressWarnings(
      as.numeric(safe_col(df, "1000g2015aug_sas"))
    ),
    
    ALL_AF = suppressWarnings(
      as.numeric(safe_col(df, "1000g2015aug_all"))
    ),
    
    Cytoband = safe_col(df, "cytoBand"),
    COSMIC = safe_col(df, "cosmic70"),
    Func = safe_col(df, "Func.ensGene"),
    
    stringsAsFactors = FALSE
  )
  
  maf <- maf[
    !is.na(maf$Hugo_Symbol) &
      maf$Hugo_Symbol != "NA" &
      maf$Hugo_Symbol != "",
  ]
  
  maf$Variant_Classification <- case_when(
    maf$Variant_Classification %in%
      c("nonsynonymous SNV", "nonsynonymous_SNV") ~
      "Missense_Mutation",
    
    maf$Variant_Classification == "stopgain" ~
      "Nonsense_Mutation",
    
    maf$Variant_Classification == "stoploss" ~
      "Nonstop_Mutation",
    
    maf$Variant_Classification %in%
      c("frameshift deletion", "frameshift_deletion") ~
      "Frame_Shift_Del",
    
    maf$Variant_Classification %in%
      c("frameshift insertion", "frameshift_insertion") ~
      "Frame_Shift_Ins",
    
    maf$Variant_Classification %in%
      c("nonframeshift deletion", "nonframeshift_deletion") ~
      "In_Frame_Del",
    
    maf$Variant_Classification %in%
      c("nonframeshift insertion", "nonframeshift_insertion") ~
      "In_Frame_Ins",
    
    maf$Variant_Classification == "splicing" ~
      "Splice_Site",
    
    TRUE ~ NA_character_
  )
  
  maf[!is.na(maf$Variant_Classification), ]
}

annovar_files <- function(path) {
  list.files(
    path,
    pattern = "\\.hg38_multianno\\.txt$",
    full.names = TRUE
  )
}

sample_ids_from_files <- function(files) {
  sub(
    "\\.hg38_multianno$",
    "",
    tools::file_path_sans_ext(basename(files))
  )
}

load_annovar_cohort <- function(path) {
  
  files <- annovar_files(path)
  
  if (!length(files)) {
    stop(paste("No ANNOVAR files found in:", path))
  }
  
  bind_rows(lapply(files, convert_annovar_to_maf)) %>%
    filter(
      !is.na(Hugo_Symbol),
      Hugo_Symbol != "NA",
      Hugo_Symbol != ""
    )
}

############################################################
# SAMPLE MANIFESTS AND QC
############################################################

qc_excluded <- c("SRR31443534_vs_SRR31443531")

indian_files <- annovar_files("annovar_indian_cohort")
pakistani_files <- annovar_files("annovar_detailed")

if (length(indian_files) != 24) {
  stop(paste0(
    "Expected 24 Indian ANNOVAR files, found ",
    length(indian_files),
    ". Check annovar_indian_cohort."
  ))
}

if (
  anyDuplicated(basename(indian_files)) ||
  anyDuplicated(basename(pakistani_files))
) {
  stop("Duplicate ANNOVAR filenames detected.")
}

if (!any(grepl(
  "^SRR31443534_vs_SRR31443531(\\.|$)",
  basename(pakistani_files)
))) {
  warning(
    "SRR31443534 was not found among Pakistani ANNOVAR filenames; verify QC exclusion."
  )
}

indian_sample_ids <- unique(
  sample_ids_from_files(indian_files)
)

pakistani_sample_ids_all <- unique(
  sample_ids_from_files(pakistani_files)
)

pakistani_sample_ids <- setdiff(
  pakistani_sample_ids_all,
  qc_excluded
)

total_ind <- length(indian_sample_ids)
total_pk <- length(pakistani_sample_ids)

cat(
  "Indian source samples retained:",
  total_ind,
  "(expected 24)\n"
)

cat(
  "Pakistani source samples after QC exclusion:",
  total_pk,
  "\n"
)

############################################################
# LOAD PAKISTANI AND INDIAN MAF OBJECTS
############################################################

maf_df_indian <- load_annovar_cohort(
  "annovar_indian_cohort"
)

maf_ind_raw <- maftools::read.maf(
  maf = maf_df_indian,
  isTCGA = FALSE,
  verbose = FALSE
)

maf_df_pakistani <- load_annovar_cohort(
  "annovar_detailed"
) %>%
  filter(
    !grepl(
      paste0("^(", paste(qc_excluded, collapse = "|"), ")"),
      Tumor_Sample_Barcode
    )
  )

maf_pk_raw <- maftools::read.maf(
  maf = maf_df_pakistani,
  isTCGA = FALSE,
  verbose = FALSE
)

############################################################
# LOAD TCGA AND APPLY CLINICAL FILTER
############################################################

options(timeout = 360)

tcga <- tcgaLoad("HNSC", source = "MC3")

oral_sites <- c(
  "Oral Tongue",
  "Base of tongue",
  "Floor of mouth",
  "Buccal Mucosa",
  "Alveolar Ridge",
  "Hard Palate",
  "Oral Cavity",
  "Lip"
)

keep_samples <- tcga@clinical.data %>%
  filter(
    tolower(race) == "white",
    anatomic_neoplasm_subdivision %in% oral_sites
  ) %>%
  pull(Tumor_Sample_Barcode) %>%
  unique()

total_tcga <- length(keep_samples)

tcga_eur_raw <- subsetMaf(
  tcga,
  tsb = keep_samples
)

tcga_eur_raw@data <- data.table::as.data.table(
  tcga_eur_raw@data
)

tcga_eur_raw@data <- tcga_eur_raw@data[
  ,
  !duplicated(names(tcga_eur_raw@data)),
  with = FALSE
]

tcga_eur_raw@data[
  ,
  Hugo_Symbol := toupper(as.character(Hugo_Symbol))
]

tcga_eur_raw@data <- tcga_eur_raw@data[
  !is.na(Hugo_Symbol) &
    Hugo_Symbol != "" &
    Hugo_Symbol != "NA"
]

valid_classes <- c(
  "Missense_Mutation",
  "Nonsense_Mutation",
  "Frame_Shift_Del",
  "Frame_Shift_Ins",
  "In_Frame_Del",
  "In_Frame_Ins",
  "Splice_Site",
  "Nonstop_Mutation"
)

tcga_eur_raw@data <- tcga_eur_raw@data[
  Variant_Classification %in% valid_classes
]

cat(
  "TCGA clinically eligible samples:",
  total_tcga,
  "\n"
)

############################################################
# NOISE-GENE FILTERING
# Apply the same predefined exclusion list to all cohorts.
############################################################

noise_filter_query <- paste0(
  "!Hugo_Symbol %in% c('",
  paste(noise_genes, collapse = "','"),
  "')"
)

maf_pk_full <- subsetMaf(
  maf = maf_pk_raw,
  query = noise_filter_query
)

maf_ind_full <- subsetMaf(
  maf = maf_ind_raw,
  query = noise_filter_query
)

tcga_eur_full <- subsetMaf(
  maf = tcga_eur_raw,
  query = noise_filter_query
)

############################################################
# DRIVER-GENE SUBSETS
############################################################

maf_pk <- subsetMaf(
  maf = maf_pk_full,
  genes = driver_genes
)

maf_ind <- subsetMaf(
  maf = maf_ind_full,
  genes = driver_genes
)

tcga_eur <- subsetMaf(
  maf = tcga_eur_full,
  genes = driver_genes
)

maf_pk_full@data[, Cohort := "Pakistani"]
maf_pk@data[, Cohort := "Pakistani"]

maf_ind_full@data[, Cohort := "Indian"]
maf_ind@data[, Cohort := "Indian"]

tcga_eur_full@data[, Cohort := "TCGA_EUR"]
tcga_eur@data[, Cohort := "TCGA_EUR"]

cat(
  "Pakistani samples represented in raw MAF:",
  length(unique(maf_pk_raw@data$Tumor_Sample_Barcode)),
  "\n"
)

cat(
  "Pakistani samples represented in noise-filtered MAF:",
  length(unique(maf_pk_full@data$Tumor_Sample_Barcode)),
  "\n"
)

cat(
  "Pakistani samples represented in driver MAF:",
  length(unique(maf_pk@data$Tumor_Sample_Barcode)),
  "\n"
)

cat(
  "Indian samples represented in noise-filtered MAF:",
  length(unique(maf_ind_full@data$Tumor_Sample_Barcode)),
  "\n"
)

cat(
  "TCGA samples represented in noise-filtered MAF:",
  length(unique(tcga_eur_full@data$Tumor_Sample_Barcode)),
  "\n"
)

############################################################
# TMB — SAME LOGIC AS MAIN SCRIPT
#   * tmb() on the NOISE-FILTERED (not driver) MAFs, 38 Mb
#   * total_perMB is already mut/Mb (no rescaling)
#   * violin + box + jitter + median diamond/label, like main
#   * pairwise Wilcoxon p-values drawn on the figure
############################################################

capture_size <- 38

# FALSE = identical to main script (only samples present in the MAF).
# TRUE  = also add manifest samples with zero retained mutations (TMB = 0).
#         If you use TRUE, make the same change in the main script,
#         otherwise the two will not align.
tmb_zero_fill <- FALSE

# "BH" because there are 3 pairwise tests; use "none" for raw p-values
# (with "none", Pakistani vs TCGA matches the main script exactly)
tmb_p_adjust <- "BH"

tmb_pk   <- build_tmb(maf_pk_full,    pakistani_sample_ids, "Pakistani",
                      capture_size, tmb_zero_fill)
tmb_ind  <- build_tmb(maf_ind_full,   indian_sample_ids,    "Indian",
                      capture_size, tmb_zero_fill)
tmb_tcga <- build_tmb(tcga_eur_full,  keep_samples,         "TCGA_EUR",
                      capture_size, tmb_zero_fill)

common_cols <- Reduce(intersect,
                      list(names(tmb_pk), names(tmb_ind), names(tmb_tcga)))

tmb_combined <- rbind(
  tmb_pk[,   common_cols],
  tmb_ind[,  common_cols],
  tmb_tcga[, common_cols]
)

tmb_combined$Cohort <- factor(
  tmb_combined$Cohort,
  levels = c("Pakistani", "Indian", "TCGA_EUR")
)

# ---- QC / reconciliation with the main script ----
cat("\n=== TMB QC ===\n")
cat("Rows in TMB table:\n"); print(table(tmb_combined$Cohort))
cat("Manifest sizes  : Pakistani", length(pakistani_sample_ids),
    "| Indian", length(indian_sample_ids),
    "| TCGA", length(keep_samples), "\n")
cat("Samples in MAF  : Pakistani", n_distinct(maf_pk_full@data$Tumor_Sample_Barcode),
    "| Indian", n_distinct(maf_ind_full@data$Tumor_Sample_Barcode),
    "| TCGA", n_distinct(tcga_eur_full@data$Tumor_Sample_Barcode), "\n")
cat("(main script expects Pakistani 30 / TCGA 294 in the MAF)\n")

# direct row-count check, as in main script
chk <- tmb_pk %>%
  mutate(row_count = vapply(
    Tumor_Sample_Barcode,
    function(s) sum(maf_pk_full@data$Tumor_Sample_Barcode == s) / capture_size,
    numeric(1)))
cat("Max |tmb() - row_count/38| (Pakistani):",
    max(abs(chk$total_perMB - chk$row_count), na.rm = TRUE), "\n")

median_df <- tmb_combined %>%
  group_by(Cohort) %>%
  summarise(n = n(),
            MedianTMB = median(total_perMB, na.rm = TRUE),
            .groups = "drop")
print(median_df)

n_clipped <- sum(tmb_combined$total_perMB > 50, na.rm = TRUE)
if (n_clipped > 0) {
  message(n_clipped, " sample(s) above 50 mut/Mb are clipped from the plot view.")
}

# ---- pairwise Wilcoxon tests ----
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001",
                            paste0("p = ", formatC(p, digits = 2, format = "g")))

tmb_pairs <- list(c("Pakistani", "Indian"),
                  c("Pakistani", "TCGA_EUR"),
                  c("Indian",    "TCGA_EUR"))

tmb_stats <- bind_rows(lapply(tmb_pairs, function(p) {
  x <- tmb_combined$total_perMB[tmb_combined$Cohort == p[1]]
  y <- tmb_combined$total_perMB[tmb_combined$Cohort == p[2]]
  data.frame(group1 = p[1], group2 = p[2],
             n1 = length(x), n2 = length(y),
             p  = suppressWarnings(wilcox.test(x, y)$p.value))
})) %>%
  mutate(p.adj      = p.adjust(p, method = tmb_p_adjust),
         label      = fmt_p(p.adj),
         y.position = c(40, 44, 48))

cat("\nPairwise Wilcoxon (", tmb_p_adjust, "-adjusted):\n", sep = "")
print(tmb_stats)

write.table(tmb_stats,
            file.path(output_dir, "Table_TMB_pairwise_stats.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ---- plot ----
x_labels <- setNames(
  paste0(median_df$Cohort, "\n(n = ", median_df$n, ")"),
  as.character(median_df$Cohort)
)

p_tmb <- ggplot(tmb_combined,
                aes(x = Cohort, y = total_perMB, fill = Cohort)) +
  geom_violin(trim = FALSE, alpha = 0.4, width = 0.8) +
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.5) +
  geom_point(data = median_df,
             aes(x = Cohort, y = MedianTMB),
             shape = 23, size = 3, fill = "white",
             inherit.aes = FALSE) +
  geom_text(data = median_df,
            aes(x = Cohort, y = MedianTMB, label = round(MedianTMB, 2)),
            vjust = -1.2, size = 4, inherit.aes = FALSE) +
  stat_pvalue_manual(tmb_stats, label = "label",
                     y.position = "y.position",
                     tip.length = 0.01, size = 4,
                     inherit.aes = FALSE) +
  coord_cartesian(ylim = c(0, 50)) +
  scale_x_discrete(labels = x_labels) +
  scale_fill_manual(values = palette_cohort) +
  theme_pub() +
  labs(title   = "Tumor Mutation Burden Comparison",
       y       = "Mutations per Mb",
       x       = NULL,
       caption = paste0("Pairwise Wilcoxon rank-sum",
                        if (tmb_p_adjust != "none") paste0(", ", tmb_p_adjust, "-adjusted") else "",
                        "; diamonds/labels = medians"))

ggsave(file.path(output_dir, "Fig_TMB_3_cohort.pdf"),
       p_tmb, width = 7.5, height = 5.5)

############################################################
# MERGE DRIVER MAFS; COHORT MANIFEST
############################################################

maf_combined_df <- data.table::rbindlist(
  list(
    maf_pk@data,
    maf_ind@data,
    tcga_eur@data
  ),
  fill = TRUE
)

maf_combined <- maftools::read.maf(
  maf = maf_combined_df
)

cohort_map <- bind_rows(
  data.frame(
    Tumor_Sample_Barcode = pakistani_sample_ids,
    Cohort = "Pakistani"
  ),
  data.frame(
    Tumor_Sample_Barcode = indian_sample_ids,
    Cohort = "Indian"
  ),
  data.frame(
    Tumor_Sample_Barcode = keep_samples,
    Cohort = "TCGA_EUR"
  )
) %>%
  distinct(Tumor_Sample_Barcode, .keep_all = TRUE)

############################################################
# MUTATION SPECTRUM
############################################################

mut_prop <- maf_combined@data %>%
  filter(!is.na(Variant_Classification)) %>%
  group_by(Cohort, Variant_Classification) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(Cohort) %>%
  mutate(Proportion = Count / sum(Count))

mutation_colors <- c(
  Missense_Mutation = "#4DBBD5",
  Nonsense_Mutation = "#E64B35",
  Frame_Shift_Del = "#00A087",
  Frame_Shift_Ins = "#3C5488",
  In_Frame_Del = "#F39B7F",
  In_Frame_Ins = "#8491B4",
  Splice_Site = "#91D1C2",
  Nonstop_Mutation = "#DC0000"
)

p_mut <- ggplot(
  mut_prop,
  aes(Cohort, Proportion, fill = Variant_Classification)
) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = mutation_colors) +
  theme_pub() +
  labs(
    title = "Mutation Spectrum by Cohort",
    y = "Proportion of Mutations",
    fill = "Variant Type"
  )

ggsave(
  file.path(output_dir, "Fig_MutationSpectrum_3_cohort.pdf"),
  p_mut,
  width = 7,
  height = 5
)

############################################################
# DRIVER GENE PANEL — PERCENT OF ELIGIBLE SAMPLES
############################################################

cohort_denominators <- c(
  Pakistani = total_pk,
  Indian = total_ind,
  TCGA_EUR = total_tcga
)

cohort_levels <- names(cohort_denominators)

observed_driver_counts <- maf_combined@data %>%
  filter(
    Hugo_Symbol %in% driver_genes,
    Cohort %in% cohort_levels
  ) %>%
  group_by(Hugo_Symbol, Cohort) %>%
  summarise(
    MutatedSamples = n_distinct(Tumor_Sample_Barcode),
    .groups = "drop"
  )

driver_genes_for_plot <- unique(driver_genes)

driver_table <- expand_grid(
  Hugo_Symbol = driver_genes_for_plot,
  Cohort = cohort_levels
) %>%
  left_join(
    observed_driver_counts,
    by = c("Hugo_Symbol", "Cohort")
  ) %>%
  mutate(
    MutatedSamples = replace_na(MutatedSamples, 0L),
    CohortN = unname(cohort_denominators[Cohort]),
    MutatedPercent = 100 * MutatedSamples / CohortN
  ) %>%
  group_by(Hugo_Symbol) %>%
  filter(max(MutatedSamples) >= 2) %>%
  ungroup()

gene_order <- driver_table %>%
  group_by(Hugo_Symbol) %>%
  summarise(
    total_percent = sum(MutatedPercent),
    .groups = "drop"
  ) %>%
  arrange(total_percent) %>%
  pull(Hugo_Symbol)

driver_table$Hugo_Symbol <- factor(
  driver_table$Hugo_Symbol,
  levels = gene_order
)

driver_table$Cohort <- factor(
  driver_table$Cohort,
  levels = cohort_levels
)

p_driver <- ggplot(
  driver_table,
  aes(Hugo_Symbol, MutatedPercent, fill = Cohort)
) +
  geom_bar(
    stat = "identity",
    position = position_dodge(0.75),
    width = 0.7
  ) +
  coord_flip() +
  scale_y_continuous(
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.05))
  ) +
  scale_fill_manual(
    values = palette_cohort,
    drop = FALSE
  ) +
  theme_pub(15) +
  theme(
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(size = 11),
    plot.margin = margin(10, 20, 10, 10)
  ) +
  labs(
    title = "Driver Gene Mutation Prevalence",
    y = "Mutated samples (%)",
    x = NULL
  )

p_multi <- ggarrange(
  p_tmb,
  p_driver,
  ncol = 2,
  widths = c(1, 2),
  common.legend = TRUE,
  legend = "top"
)

ggsave(
  file.path(output_dir, "Fig_TMB_Driver_Panel_3_cohort.pdf"),
  p_multi,
  width = 14,
  height = 8
)

############################################################
# ONCOPLOTS
############################################################

top_genes <- getGeneSummary(maf_combined) %>%
  arrange(desc(MutatedSamples)) %>%
  slice_head(n = 20) %>%
  pull(Hugo_Symbol)

pdf(
  file.path(output_dir, "Fig_Oncoplot_Pakistani.pdf"),
  10, 7
)
oncoplot(
  maf_pk_full,
  genes = top_genes,
  removeNonMutated = FALSE
)
dev.off()

pdf(
  file.path(output_dir, "Fig_Oncoplot_Indian.pdf"),
  10, 7
)
oncoplot(
  maf_ind_full,
  genes = top_genes,
  removeNonMutated = FALSE
)
dev.off()

pdf(
  file.path(output_dir, "Fig_Oncoplot_TCGA.pdf"),
  12, 7
)
oncoplot(
  tcga_eur_full,
  genes = top_genes,
  removeNonMutated = FALSE
)
dev.off()

############################################################
# FISHER TESTS — PAIRWISE
############################################################

run_fisher_pair <- function(
    data_a, data_b, total_a, total_b,
    label_a, label_b
) {
  
  bind_rows(
    data_a %>%
      filter(Hugo_Symbol %in% driver_genes) %>%
      group_by(Hugo_Symbol) %>%
      summarise(
        n = n_distinct(Tumor_Sample_Barcode),
        .groups = "drop"
      ) %>%
      mutate(Cohort = label_a),
    
    data_b %>%
      filter(Hugo_Symbol %in% driver_genes) %>%
      group_by(Hugo_Symbol) %>%
      summarise(
        n = n_distinct(Tumor_Sample_Barcode),
        .groups = "drop"
      ) %>%
      mutate(Cohort = label_b)
  ) %>%
    pivot_wider(
      names_from = Cohort,
      values_from = n,
      values_fill = 0
    ) %>%
    rowwise() %>%
    mutate(
      fisher_out = list(
        fisher.test(
          matrix(
            c(
              .data[[label_a]],
              total_a - .data[[label_a]],
              .data[[label_b]],
              total_b - .data[[label_b]]
            ),
            nrow = 2
          )
        )
      ),
      OR = fisher_out$estimate,
      p.value = fisher_out$p.value
    ) %>%
    select(-fisher_out) %>%
    ungroup() %>%
    mutate(
      FDR = p.adjust(p.value, method = "BH"),
      Comparison = paste(label_a, "vs", label_b)
    ) %>%
    arrange(p.value)
}

fisher_pk_ind <- run_fisher_pair(
  as.data.frame(maf_pk@data),
  as.data.frame(maf_ind@data),
  total_pk, total_ind,
  "Pakistani", "Indian"
)

fisher_pk_tcga <- run_fisher_pair(
  as.data.frame(maf_pk@data),
  as.data.frame(tcga_eur@data),
  total_pk, total_tcga,
  "Pakistani", "TCGA_EUR"
)

fisher_ind_tcga <- run_fisher_pair(
  as.data.frame(maf_ind@data),
  as.data.frame(tcga_eur@data),
  total_ind, total_tcga,
  "Indian", "TCGA_EUR"
)

fisher_all <- bind_rows(
  fisher_pk_ind,
  fisher_pk_tcga,
  fisher_ind_tcga
)

write.table(
  fisher_all,
  file.path(output_dir, "Table_Fisher_3way.tsv"),
  sep = "\t",
  row.names = FALSE
)

############################################################
# VOLCANO — PAKISTANI VS TCGA
############################################################

plot_df <- fisher_pk_tcga %>%
  filter(
    !is.na(OR),
    OR > 0,
    Pakistani >= 2 | TCGA_EUR >= 2
  ) %>%
  mutate(
    log2OR = log2(OR),
    neglog10p = -log10(p.value)
  )

label_df <- plot_df %>%
  filter(FDR < 0.05 | abs(log2OR) > 1) %>%
  arrange(p.value) %>%
  slice_head(n = 15)

p_volcano <- ggplot(
  plot_df,
  aes(log2OR, neglog10p)
) +
  geom_point(
    aes(color = FDR < 0.05),
    size = 3
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  scale_color_manual(
    values = c("grey70", "red")
  ) +
  geom_text_repel(
    data = label_df,
    aes(label = Hugo_Symbol),
    size = 3,
    max.overlaps = 100,
    box.padding = 0.3
  ) +
  theme_pub() +
  labs(
    title = "Driver Gene Enrichment: Pakistani vs TCGA",
    x = "log2 Odds Ratio",
    y = "-log10(p-value)"
  ) +
  theme(legend.position = "none")

ggsave(
  file.path(output_dir, "Fig_Volcano_PK_TCGA.pdf"),
  p_volcano,
  width = 7,
  height = 5
)

############################################################
# JACCARD INDICES
############################################################

pk_df <- as.data.frame(maf_pk_full@data)
ind_df <- as.data.frame(maf_ind_full@data)
tcga_df <- as.data.frame(tcga_eur_full@data)

pk_genes_all <- unique(pk_df$Hugo_Symbol)
ind_genes_all <- unique(ind_df$Hugo_Symbol)
tcga_genes_all <- unique(tcga_df$Hugo_Symbol)

pk_recurrent <- get_recurrent(
  pk_df,
  n_samples = total_pk
)

ind_recurrent <- get_recurrent(
  ind_df,
  n_samples = total_ind
)

tcga_recurrent <- get_recurrent(
  tcga_df,
  n_samples = total_tcga
)

pk_top20 <- get_top20(pk_df)
ind_top20 <- get_top20(ind_df)
tcga_top20 <- get_top20(tcga_df)

pk_driver <- intersect(pk_genes_all, driver_genes)
ind_driver <- intersect(ind_genes_all, driver_genes)
tcga_driver <- intersect(tcga_genes_all, driver_genes)

jaccard_3way <- data.frame(
  Comparison = c(
    "Pakistan vs India",
    "Pakistan vs TCGA",
    "India vs TCGA"
  ),
  
  All_Genes = c(
    jaccard_index(pk_genes_all, ind_genes_all),
    jaccard_index(pk_genes_all, tcga_genes_all),
    jaccard_index(ind_genes_all, tcga_genes_all)
  ),
  
  Recurrent_5pct = c(
    jaccard_index(pk_recurrent, ind_recurrent),
    jaccard_index(pk_recurrent, tcga_recurrent),
    jaccard_index(ind_recurrent, tcga_recurrent)
  ),
  
  Top20 = c(
    jaccard_index(pk_top20, ind_top20),
    jaccard_index(pk_top20, tcga_top20),
    jaccard_index(ind_top20, tcga_top20)
  ),
  
  Driver = c(
    jaccard_index(pk_driver, ind_driver),
    jaccard_index(pk_driver, tcga_driver),
    jaccard_index(ind_driver, tcga_driver)
  )
)

print(jaccard_3way)

write.table(
  jaccard_3way,
  file.path(output_dir, "Table_Jaccard_3way.tsv"),
  sep = "\t",
  row.names = FALSE
)

############################################################
# LOLLIPOP PLOTS — PAKISTANI + INDIAN
############################################################

lolli_dir <- file.path(output_dir, "Lollipop_Plots")
dir.create(lolli_dir, showWarnings = FALSE)

make_lollipop <- function(
    maf_obj, gene, cohort_label,
    width = 12, height = 5
) {
  
  pdf(
    file.path(
      lolli_dir,
      paste0(gene, "_", cohort_label, "_lollipop.pdf")
    ),
    width = width,
    height = height
  )
  
  par(mar = c(5, 4, 5, 2), xpd = TRUE)
  
  tryCatch(
    {
      lollipopPlot(
        maf = maf_obj,
        gene = gene,
        AACol = "HGVSp_Short",
        showMutationRate = TRUE,
        showDomainLabel = TRUE,
        labelPos = "all",
        repel = TRUE,
        labPosAngle = 60,
        labPosSize = 0.7
      )
      
      title(
        main = paste0(
          gene, " — ", cohort_label, " OSCC Cohort"
        ),
        font.main = 2,
        cex.main = 1.4,
        line = 2
      )
    },
    error = function(e) {
      message("Skipping ", gene, ": ", e$message)
    }
  )
  
  dev.off()
}

for (gene in c("TP53", "FAT1", "NOTCH1", "MTOR")) {
  make_lollipop(maf_pk_full, gene, "Pakistani")
  make_lollipop(maf_ind_full, gene, "Indian")
}

############################################################
# UMAP — DRIVER GENE MUTATIONAL PROFILES
############################################################

mut_mat_observed <- maf_combined@data %>%
  filter(Hugo_Symbol %in% driver_genes) %>%
  distinct(Tumor_Sample_Barcode, Hugo_Symbol) %>%
  mutate(value = 1) %>%
  pivot_wider(
    names_from = Hugo_Symbol,
    values_from = value,
    values_fill = list(value = 0)
  )

observed_genes <- setdiff(
  names(mut_mat_observed),
  "Tumor_Sample_Barcode"
)

mut_mat <- data.frame(
  Tumor_Sample_Barcode = cohort_map$Tumor_Sample_Barcode
) %>%
  left_join(
    mut_mat_observed,
    by = "Tumor_Sample_Barcode"
  )

for (gene in observed_genes) {
  mut_mat[[gene]][is.na(mut_mat[[gene]])] <- 0
}

mut_mat <- mut_mat %>%
  arrange(Tumor_Sample_Barcode)

sample_ids <- mut_mat$Tumor_Sample_Barcode

mut_mat_num <- mut_mat %>%
  select(-Tumor_Sample_Barcode) %>%
  lapply(as.numeric) %>%
  as.data.frame()

if (ncol(mut_mat_num) == 0) {
  stop("No driver genes are available for UMAP.")
}

set.seed(42)

umap_res <- uwot::umap(
  mut_mat_num,
  n_neighbors = 10,
  min_dist = 0.3,
  metric = "hamming"
)

umap_df <- data.frame(
  UMAP1 = umap_res[, 1],
  UMAP2 = umap_res[, 2],
  Sample = sample_ids
) %>%
  merge(
    cohort_map,
    by.x = "Sample",
    by.y = "Tumor_Sample_Barcode"
  )

p_umap <- ggplot(
  umap_df,
  aes(UMAP1, UMAP2, color = Cohort)
) +
  geom_point(size = 3) +
  stat_ellipse(level = 0.5) +
  scale_color_manual(values = palette_cohort) +
  theme_pub() +
  labs(
    title = "UMAP — Driver Gene Mutational Profiles (3 Cohorts)"
  )

ggsave(
  file.path(output_dir, "Fig_UMAP_3_cohort.pdf"),
  p_umap,
  width = 7,
  height = 5.5
)

############################################################
# HIGH-CONFIDENCE FUNCTIONAL VARIANTS
############################################################

high_conf <- maf_combined@data %>%
  filter(
    Func %in% c("exonic", "splicing"),
    Variant_Classification != "Silent",
    !is.na(CADD),
    CADD >= 20,
    SIFT %in% "D",
    PolyPhen %in% c("D", "P"),
    is.na(SAS_AF) | SAS_AF < 0.01
  ) %>%
  arrange(desc(CADD))

write.table(
  high_conf,
  file.path(output_dir, "Table_HighConfidenceVariants.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

p_cadd <- ggplot(
  high_conf,
  aes(CADD, fill = Cohort)
) +
  geom_histogram(
    bins = 30,
    alpha = 0.6,
    position = "identity"
  ) +
  scale_fill_manual(values = palette_cohort) +
  theme_pub() +
  labs(
    title = "Distribution of Predicted Deleteriousness",
    x = "CADD Phred Score",
    y = "Variant Count"
  )

ggsave(
  file.path(output_dir, "Fig_CADD_Distribution.pdf"),
  p_cadd,
  width = 7,
  height = 5
)

############################################################
# EXPORT TABLES AND AUDIT
############################################################

write.table(
  getGeneSummary(maf_combined),
  file.path(output_dir, "Table_TopGenes.tsv"),
  sep = "\t",
  row.names = FALSE
)

write.table(
  driver_table,
  file.path(output_dir, "Table_DriverGenes.tsv"),
  sep = "\t",
  row.names = FALSE
)

write.table(
  tmb_combined,
  file.path(output_dir, "Table_TMB.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("\n=== FINAL SAMPLE AUDIT ===\n")

cat(
  "Indian source samples:",
  length(indian_sample_ids),
  "(expected 24)\n"
)

cat(
  "Pakistani source samples after QC:",
  length(pakistani_sample_ids),
  "\n"
)

cat(
  "TCGA clinically eligible samples:",
  length(keep_samples),
  "\n"
)

cat(
  "TMB rows — Indian:",
  sum(tmb_combined$Cohort == "Indian"),
  "| Pakistani:",
  sum(tmb_combined$Cohort == "Pakistani"),
  "| TCGA_EUR:",
  sum(tmb_combined$Cohort == "TCGA_EUR"),
  "\n"
)

cat(
  "Done. Figures saved to:",
  output_dir,
  "\n"
)

############################################################
# DRIVER GENE FREQUENCY CORRELATION — PAKISTANI VS INDIAN
############################################################

freq_pk_driver <- as.data.frame(maf_pk_full@data) %>%
  filter(Hugo_Symbol %in% driver_genes) %>%
  group_by(Hugo_Symbol) %>%
  summarise(
    freq_pk = n_distinct(Tumor_Sample_Barcode) / total_pk * 100,
    .groups = "drop"
  )

freq_ind_driver <- as.data.frame(maf_ind_full@data) %>%
  filter(Hugo_Symbol %in% driver_genes) %>%
  group_by(Hugo_Symbol) %>%
  summarise(
    freq_ind = n_distinct(Tumor_Sample_Barcode) / total_ind * 100,
    .groups = "drop"
  )

freq_corr <- full_join(
  freq_pk_driver,
  freq_ind_driver,
  by = "Hugo_Symbol"
) %>%
  replace_na(
    list(freq_pk = 0, freq_ind = 0)
  )

cor_test <- cor.test(
  freq_corr$freq_pk,
  freq_corr$freq_ind,
  method = "spearman"
)

r_val <- round(cor_test$estimate, 3)
p_val <- signif(cor_test$p.value, 3)

cat(
  "Spearman r:", r_val,
  "\np-value:", p_val,
  "\n"
)

label_genes <- freq_corr %>%
  filter(freq_pk >= 10 | freq_ind >= 10)

p_corr <- ggplot(
  freq_corr,
  aes(freq_pk, freq_ind)
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "grey60",
    linewidth = 0.5
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    color = "#D55E00",
    fill = "#D55E0033",
    linewidth = 0.8
  ) +
  geom_point(
    aes(size = (freq_pk + freq_ind) / 2),
    color = "#333333",
    alpha = 0.75
  ) +
  geom_text_repel(
    data = label_genes,
    aes(label = Hugo_Symbol),
    size = 3.5,
    fontface = "bold.italic",
    box.padding = 0.4,
    max.overlaps = 20
  ) +
  annotate(
    "text",
    x = max(freq_corr$freq_pk) * 0.05,
    y = max(freq_corr$freq_ind) * 0.95,
    label = paste0(
      "Spearman r = ", r_val,
      "\np = ", p_val
    ),
    hjust = 0,
    size = 4.5,
    fontface = "bold"
  ) +
  scale_size_continuous(
    range = c(2, 6),
    guide = "none"
  ) +
  theme_pub() +
  labs(
    title = "Driver Gene Mutation Frequency Correlation",
    subtitle = "Pakistani vs Indian OSCC Cohorts",
    x = "Pakistani Cohort — Mutation Frequency (%)",
    y = "Indian Cohort — Mutation Frequency (%)"
  )

ggsave(
  file.path(output_dir, "Fig_FreqCorrelation_PK_IND.pdf"),
  p_corr,
  width = 7,
  height = 6
)