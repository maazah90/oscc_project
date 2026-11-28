############################################################
# OSCC Comparative Genomics — Main Analysis Pipeline (FIXED)
#
# Study: Comparative Genomic Analysis Reveals Distinct
#        Mutational Landscapes and Increased Actionable
#        Alterations in Pakistani Oral Squamous Cell Carcinoma
#
# Input:  ANNOVAR multianno.txt files in annovar_detailed/
# Output: Publication figures/tables in output_dir
#
# Data sources:
#   Pakistani cohort: PRJNA1189482
#   TCGA HNSC: GDC portal (MC3 dataset)
#
# CHANGES vs previous version
#   1. clean_gene() cuts at "(" so splicing gene strings like
#      NOTCH1(ENST...:exon3:c.123+1G>A) become NOTCH1
#   2. ONE shared classify_variant() used by converter AND diagnostic
#   3. HGVSp_Short parsing is robust (vapply)
#   4. High-confidence table: splice variants skip SIFT/PolyPhen
#   5. Safeguards against silent runs (stale sink/graphics devices,
#      stage logging, empty-input check, output check at the end)
############################################################


############################################################
# 0. SILENT-RUN SAFEGUARDS
############################################################

# A leftover sink() or open pdf() device from a crashed run can swallow
# console output and plots. Reset both before doing anything.
while(sink.number() > 0) sink()
while(!is.null(dev.list())) dev.off()
options(warn = 1)   # print warnings as they happen

step <- function(msg){
  cat(sprintf("\n[%s] %s\n", format(Sys.time(), "%H:%M:%S"), msg))
  flush.console()
}

step("Starting pipeline")
cat("Working directory:", getwd(), "\n")


############################################################
# LIBRARIES
############################################################

library(here)
library(data.table)
library(stringr)
library(maftools)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(tidyr)
library(uwot)
library(patchwork)
library(TCGAbiolinks)
library(dplyr)

output_dir <- "figures_directory"
dir.create(output_dir, showWarnings = FALSE)

############################################################
# PUBLICATION THEME
############################################################

theme_pub <- function(base_size = 14){
  theme_classic(base_size = base_size) %+replace%
    theme(
      plot.title   = element_text(face = "bold", size = base_size + 2, hjust = 0.5),
      axis.title   = element_text(face = "bold"),
      axis.text    = element_text(color = "black"),
      legend.title = element_text(face = "bold"),
      legend.position   = "right",
      panel.grid.major.y = element_line(color = "grey90"),
      strip.text   = element_text(face = "bold")
    )
}

palette_cohort <- c(
  "Pakistani" = "#D55E00",
  "TCGA_EUR"  = "#0072B2",
  "PJL"       = "#009E73"
)

############################################################
# GENE SETS
############################################################

ddr_genes  <- toupper(c("ATM","BRCA1","BRCA2","CHEK2","ATR","CHEK1"))
wnt_genes  <- toupper(c("CTNNB1","APC","AXIN1","AXIN2","TCF7L2","LRP5","LRP6","DKK1"))
pi3k_genes <- toupper(c("PIK3CA","PIK3R1","AKT1","AKT2","PTEN","MTOR","TSC1","TSC2"))
ras_genes  <- toupper(c("KRAS","NRAS","HRAS","BRAF","MAP2K1","MAP2K2","MAPK1"))

driver_genes <- unique(toupper(c(
  "TP53","CDKN2A","NOTCH1","FAT1",
  wnt_genes, pi3k_genes, ras_genes, ddr_genes
)))

noise_genes <- toupper(c(
  "TTN","MUC16","MUC4","MUC5AC","MUC5B",
  "OBSCN","DST","FLG","DNAH1","DNAH2",
  "DNAH5","DNAH8","RYR1","AHNAK2",
  "PCLO","UBR4","LRP1","HMCN2",
  "EPPK1","MUC12","PLEC","SPTBN5",
  "APOB","SBF2","BLTP1","CSMD2"
))

############################################################
# HELPER FUNCTIONS
############################################################

# FIX 1: also cut at "(" — splicing rows look like GENE(ENST...:exonN:c.xxx)
clean_gene <- function(x){
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- sub("[,;(].*$", "", x)
  x <- trimws(toupper(x))
  x[x %in% c("", ".", "NA", "N/A")] <- NA
  return(x)
}

safe_col <- function(df, col, default = NA){
  if(col %in% colnames(df)) df[[col]] else rep(default, nrow(df))
}

# FIX 2: single classification function used everywhere.
# Splice_Site = Func.ensGene contains "splicing" (ANNOVAR default +/-2 bp)
# and the row was not already classified as an exonic protein-altering type.
classify_variant <- function(exonic_func, func){
  exonic_func <- as.character(exonic_func)
  func        <- as.character(func)
  func[is.na(func)] <- ""
  dplyr::case_when(
    exonic_func %in% c("nonsynonymous SNV","nonsynonymous_SNV")             ~ "Missense_Mutation",
    exonic_func == "stopgain"                                                ~ "Nonsense_Mutation",
    exonic_func == "stoploss"                                                ~ "Nonstop_Mutation",
    exonic_func %in% c("frameshift deletion","frameshift_deletion")         ~ "Frame_Shift_Del",
    exonic_func %in% c("frameshift insertion","frameshift_insertion")       ~ "Frame_Shift_Ins",
    exonic_func %in% c("nonframeshift deletion","nonframeshift_deletion")   ~ "In_Frame_Del",
    exonic_func %in% c("nonframeshift insertion","nonframeshift_insertion") ~ "In_Frame_Ins",
    grepl("splicing", func, ignore.case = TRUE)                              ~ "Splice_Site",
    TRUE ~ NA_character_
  )
}

############################################################
# ANNOVAR → MAF
############################################################

convert_annovar_to_maf <- function(file){
  
  df <- fread(file, data.table = FALSE)
  
  required <- c("Chr","Start","End","Ref","Alt",
                "Gene.ensGene","ExonicFunc.ensGene")
  stopifnot(all(required %in% colnames(df)))
  
  df$Chr   <- as.character(df$Chr)
  df$Start <- as.numeric(df$Start)
  df$End   <- as.numeric(df$End)
  df$Ref   <- as.character(df$Ref)
  df$Alt   <- as.character(df$Alt)
  
  df <- df[
    !is.na(df$Gene.ensGene) & df$Gene.ensGene != "" &
      !is.na(df$Chr) & !is.na(df$Start) &
      !is.na(df$Ref) & !is.na(df$Alt), ]
  
  if(nrow(df) == 0) return(NULL)
  
  gene <- clean_gene(df$Gene.ensGene)
  
  # FIX 3: robust HGVSp parsing (never returns a list)
  aa <- as.character(safe_col(df, "AAChange.ensGene", ""))
  aa[is.na(aa)] <- ""
  hgvsp <- vapply(strsplit(aa, ":"),
                  function(x) if(length(x)) tail(x, 1) else NA_character_,
                  character(1))
  
  maf <- data.frame(
    Hugo_Symbol          = gene,
    Chromosome           = gsub("^chr", "", df$Chr),
    Start_Position       = df$Start,
    End_Position         = df$End,
    Reference_Allele     = toupper(df$Ref),
    Tumor_Seq_Allele2    = toupper(df$Alt),
    Variant_Classification = classify_variant(df$ExonicFunc.ensGene,
                                              safe_col(df, "Func.ensGene", "")),
    Variant_Type         = ifelse(nchar(df$Ref)==1 & nchar(df$Alt)==1, "SNP", "INDEL"),
    Tumor_Sample_Barcode = tools::file_path_sans_ext(basename(file)),
    HGVSp_Short          = hgvsp,
    CADD     = suppressWarnings(as.numeric(safe_col(df, "CADD_phred"))),
    SIFT     = safe_col(df, "SIFT_pred"),
    PolyPhen = safe_col(df, "Polyphen2_HDIV_pred"),
    SAS_AF   = suppressWarnings(as.numeric(safe_col(df, "1000g2015aug_sas"))),
    ALL_AF   = suppressWarnings(as.numeric(safe_col(df, "1000g2015aug_all"))),
    Cytoband = safe_col(df, "cytoBand"),
    COSMIC   = safe_col(df, "cosmic70"),
    Func     = safe_col(df, "Func.ensGene"),
    stringsAsFactors = FALSE
  )
  
  maf <- maf[!is.na(maf$Hugo_Symbol) &
               maf$Hugo_Symbol != "NA" &
               maf$Hugo_Symbol != "" &
               !is.na(maf$Variant_Classification), ]
  
  # guard against exact duplicate rows (e.g. multi-transcript splicing lines)
  maf <- maf[!duplicated(maf[, c("Hugo_Symbol","Chromosome","Start_Position",
                                 "End_Position","Reference_Allele",
                                 "Tumor_Seq_Allele2","Tumor_Sample_Barcode")]), ]
  return(maf)
}

############################################################
# LOAD + MERGE ANNOVAR FILES
############################################################

step("Locating ANNOVAR files")

files <- list.files("annovar_detailed",
                    pattern = "\\.hg38_multianno\\.txt$",
                    full.names = TRUE)

if(length(files) == 0){
  stop("No ANNOVAR files found in 'annovar_detailed/' relative to: ", getwd(),
       "\nCheck setwd() / the folder name / the file pattern.")
}
cat("ANNOVAR files found:", length(files), "\n")

############################################################
# SAMPLE RETENTION DIAGNOSTIC (uses the SAME classifier)
############################################################

diagnose_annovar_file <- function(file){
  df <- fread(file, data.table = FALSE)
  sample_id <- tools::file_path_sans_ext(basename(file))
  n_raw <- nrow(df)
  
  required <- c("Chr","Start","End","Ref","Alt",
                "Gene.ensGene","ExonicFunc.ensGene")
  missing_required <- setdiff(required, colnames(df))
  if(length(missing_required) > 0){
    stop("Missing required columns in ", basename(file), ": ",
         paste(missing_required, collapse = ", "))
  }
  
  df$Chr   <- as.character(df$Chr)
  df$Start <- as.numeric(df$Start)
  df$Ref   <- as.character(df$Ref)
  df$Alt   <- as.character(df$Alt)
  
  df_basic <- df[
    !is.na(df$Gene.ensGene) & df$Gene.ensGene != "" &
      !is.na(df$Chr) & !is.na(df$Start) &
      !is.na(df$Ref) & !is.na(df$Alt), ]
  n_basic <- nrow(df_basic)
  
  maf <- data.frame(
    Hugo_Symbol = clean_gene(df_basic$Gene.ensGene),
    Variant_Classification = classify_variant(df_basic$ExonicFunc.ensGene,
                                              safe_col(df_basic, "Func.ensGene", "")),
    stringsAsFactors = FALSE
  )
  
  maf <- maf[!is.na(maf$Hugo_Symbol) &
               maf$Hugo_Symbol != "NA" &
               maf$Hugo_Symbol != "", ]
  n_gene <- nrow(maf)
  
  maf <- maf[!is.na(maf$Variant_Classification), ]
  n_classified <- nrow(maf)
  
  n_noise  <- sum(maf$Hugo_Symbol %in% noise_genes)
  maf_full <- maf[!(maf$Hugo_Symbol %in% noise_genes), ]
  n_full   <- nrow(maf_full)
  n_driver <- sum(maf_full$Hugo_Symbol %in% driver_genes)
  
  data.frame(
    Sample = sample_id,
    RawRows = n_raw,
    AfterBasicFilter = n_basic,
    AfterValidGene = n_gene,
    AfterVariantClassification = n_classified,
    NoiseGeneRowsRemoved = n_noise,
    AfterNoiseFilter = n_full,
    DriverRows = n_driver,
    RetainedInFullMAF = n_full > 0,
    RetainedInDriverMAF = n_driver > 0,
    stringsAsFactors = FALSE
  )
}

step("Running sample retention diagnostic")
sample_diagnostic <- dplyr::bind_rows(lapply(files, diagnose_annovar_file))

cat("\n=== SAMPLE RETENTION DIAGNOSTIC ===\n")
cat("ANNOVAR files found:", length(files), "\n")
cat("Samples with >=1 row after conversion + noise filtering:",
    sum(sample_diagnostic$RetainedInFullMAF), "\n")
cat("Samples with >=1 driver-gene row:",
    sum(sample_diagnostic$RetainedInDriverMAF), "\n")

cat("\nSamples lost before the full analytical MAF (if any):\n")
print(sample_diagnostic %>% dplyr::filter(!RetainedInFullMAF))

cat("\nSamples retained in full MAF but lost after driver filtering (if any):\n")
print(sample_diagnostic %>% dplyr::filter(RetainedInFullMAF & !RetainedInDriverMAF))

step("Converting ANNOVAR files to MAF")
maf_df <- dplyr::bind_rows(lapply(files, convert_annovar_to_maf)) %>%
  as.data.frame() %>%
  dplyr::filter(!is.na(Hugo_Symbol), Hugo_Symbol != "NA", Hugo_Symbol != "")

cat("Rows in combined Pakistani MAF:", nrow(maf_df), "\n")
cat("Variant classes:\n"); print(table(maf_df$Variant_Classification))
cat("Splice_Site rows:", sum(maf_df$Variant_Classification == "Splice_Site"), "\n")
if(nrow(maf_df) == 0) stop("maf_df is empty after conversion — check ANNOVAR column names.")

############################################################
# QC EXCLUSION
############################################################

qc_excluded <- c("SRR31443534")   # 2 retained paired variants; low depth. Excluded from ALL analyses.
qc_pattern  <- paste0("^(", paste(qc_excluded, collapse = "|"), ")")

cat("\nQC exclusion: removing", sum(grepl(qc_pattern, maf_df$Tumor_Sample_Barcode)),
    "variant rows from:", paste(qc_excluded, collapse = ", "), "\n")

maf_df <- maf_df %>%
  dplyr::filter(!grepl(qc_pattern, Tumor_Sample_Barcode))

sample_diagnostic$QC_excluded <- grepl(qc_pattern, sample_diagnostic$Sample)
write.table(sample_diagnostic,
            file.path(output_dir, "Table_Pakistani_Sample_Retention_Diagnostic.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

############################################################
# BUILD MAF OBJECTS
#   maf_pk_raw  = read.maf of everything
#   maf_pk_full = noise filtered (TMB + lollipops)
#   maf_pk      = noise + driver filtered (comparisons)
############################################################

step("Building maftools objects")

maf_pk_raw  <- read.maf(maf = maf_df)

maf_pk_full <- subsetMaf(
  maf   = maf_pk_raw,
  query = paste0("!Hugo_Symbol %in% c('",
                 paste(noise_genes, collapse = "','"), "')")
)

maf_pk <- subsetMaf(maf = maf_pk_full, genes = driver_genes)

maf_pk_full@data[, Cohort := "Pakistani"]
maf_pk@data[,      Cohort := "Pakistani"]

n_pk_full   <- length(unique(maf_pk_full@data$Tumor_Sample_Barcode))
n_pk_driver <- length(unique(maf_pk@data$Tumor_Sample_Barcode))

cat("Pakistani samples (full):", n_pk_full, "\n")
cat("Pakistani samples (driver):", n_pk_driver, "\n")
cat("Pakistani ANNOVAR files:", nrow(sample_diagnostic), "\n")

maf_full_ids   <- sort(unique(maf_pk_full@data$Tumor_Sample_Barcode))
maf_driver_ids <- sort(unique(maf_pk@data$Tumor_Sample_Barcode))
file_ids       <- sort(sample_diagnostic$Sample)

cat("\nFiles absent from maf_pk_full (QC-excluded sample is expected here):\n")
print(setdiff(file_ids, maf_full_ids))
cat("\nFiles absent from maf_pk (driver-filtered):\n")
print(setdiff(file_ids, maf_driver_ids))

print(getGeneSummary(maf_pk_full)[1:15, ])

############################################################
# TCGA — LOAD, FILTER, CLEAN
############################################################

step("Loading TCGA HNSC (MC3) — this can take a while")
options(timeout = 300)
tcga <- tcgaLoad("HNSC", source = "MC3")

oral_sites <- c(
  "Oral Tongue","Base of tongue","Floor of mouth",
  "Buccal Mucosa","Alveolar Ridge","Hard Palate",
  "Oral Cavity","Lip"
)

keep_samples <- tcga@clinical.data %>%
  dplyr::filter(
    tolower(race) == "white",
    anatomic_neoplasm_subdivision %in% oral_sites
  ) %>%
  dplyr::pull(Tumor_Sample_Barcode)

tcga_eur <- subsetMaf(tcga, tsb = keep_samples)

tcga_eur@data <- data.table::as.data.table(tcga_eur@data)
tcga_eur@data <- tcga_eur@data[, !duplicated(names(tcga_eur@data)), with = FALSE]
tcga_eur@data[, Hugo_Symbol := toupper(as.character(Hugo_Symbol))]
tcga_eur@data <- tcga_eur@data[
  !is.na(Hugo_Symbol) & Hugo_Symbol != "" & Hugo_Symbol != "NA"
]

valid_classes <- c(
  "Missense_Mutation","Nonsense_Mutation",
  "Frame_Shift_Del","Frame_Shift_Ins",
  "In_Frame_Del","In_Frame_Ins",
  "Splice_Site","Nonstop_Mutation"
)
tcga_eur@data <- tcga_eur@data[Variant_Classification %in% valid_classes]

tcga_eur_full <- subsetMaf(
  maf   = tcga_eur,
  query = paste0("!Hugo_Symbol %in% c('",
                 paste(noise_genes, collapse = "','"), "')")
)
tcga_eur_full@data[, Cohort := "TCGA_EUR"]

tcga_eur <- subsetMaf(tcga_eur_full, genes = driver_genes)
tcga_eur@data[, Cohort := "TCGA_EUR"]

cat("\nTCGA samples (full):",
    length(unique(tcga_eur_full@data$Tumor_Sample_Barcode)), "\n")
print(getGeneSummary(tcga_eur)[1:15, ])

############################################################
# MERGE
############################################################

step("Merging cohorts")

maf_combined_df <- data.table::rbindlist(
  list(maf_pk@data, tcga_eur@data),
  fill = TRUE
)

maf_combined <- maftools::read.maf(maf = maf_combined_df)
cohort_map   <- unique(maf_combined@data[, .(Tumor_Sample_Barcode, Cohort)])

cat("\n=== COHORT DISTRIBUTION ===\n")
print(table(maf_combined@data$Cohort))

############################################################
# TMB
# Uses maf_pk_full and tcga_eur_full (NOT driver-filtered)
# total_perMB is already mut/Mb
############################################################

step("TMB analysis")

capture_size <- 38

tmb_pk   <- tmb(maf_pk_full,   captureSize = capture_size)
tmb_pk$Cohort <- "Pakistani"

tmb_tcga <- tmb(tcga_eur_full, captureSize = capture_size)
tmb_tcga$Cohort <- "TCGA_EUR"

tmb_combined <- rbind(tmb_pk, tmb_tcga)

cat("\nPakistani TMB summary:\n"); print(summary(tmb_pk$total_perMB))
cat("\nTCGA TMB summary:\n");      print(summary(tmb_tcga$total_perMB))

median_df <- tmb_combined %>%
  dplyr::group_by(Cohort) %>%
  dplyr::summarise(MedianTMB = median(total_perMB, na.rm = TRUE))

p_tmb <- ggplot(tmb_combined,
                aes(x = Cohort, y = total_perMB, fill = Cohort)) +
  geom_violin(trim = FALSE, alpha = 0.4, width = 0.8) +
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.5) +
  geom_point(data = median_df,
             aes(x = Cohort, y = MedianTMB),
             shape = 23, size = 3, fill = "white") +
  geom_text(data = median_df,
            aes(x = Cohort, y = MedianTMB,
                label = round(MedianTMB, 2)),
            vjust = -1.2, size = 4) +
  coord_cartesian(ylim = c(0, 50)) +
  stat_compare_means(method = "wilcox.test", label = "p.format",
                     label.x = 1.5, label.y = 47) +
  scale_fill_manual(values = palette_cohort) +
  theme_pub() +
  labs(title = "Tumor Mutation Burden Comparison",
       y = "Mutations per Mb", x = NULL)

ggsave(file.path(output_dir, "Fig_TMB_Final.pdf"), p_tmb, width = 6, height = 5)

# Sanity check: maftools TMB vs direct row-count
tmb_pk_all <- tmb(maf_pk_full, captureSize = capture_size)
main_tmb_check <- data.frame(
  Sample       = tmb_pk_all$Tumor_Sample_Barcode,
  TMB_maftools = tmb_pk_all$total_perMB
)
main_tmb_check$TMB_row_count <- vapply(
  main_tmb_check$Sample,
  function(sid) nrow(maf_pk_full@data[maf_pk_full@data$Tumor_Sample_Barcode == sid]) / capture_size,
  numeric(1)
)
main_tmb_check$Difference <- main_tmb_check$TMB_maftools - main_tmb_check$TMB_row_count
print(head(main_tmb_check, 10))
print(summary(main_tmb_check$Difference))

############################################################
# MUTATION SPECTRUM
############################################################

step("Mutation spectrum")

mut_prop <- maf_combined@data %>%
  dplyr::filter(!is.na(Variant_Classification)) %>%
  dplyr::group_by(Cohort, Variant_Classification) %>%
  dplyr::summarise(Count = n(), .groups = "drop") %>%
  dplyr::group_by(Cohort) %>%
  dplyr::mutate(Proportion = Count / sum(Count))

mutation_colors <- c(
  "Missense_Mutation" = "#4DBBD5",
  "Nonsense_Mutation" = "#E64B35",
  "Frame_Shift_Del"   = "#00A087",
  "Frame_Shift_Ins"   = "#3C5488",
  "In_Frame_Del"      = "#F39B7F",
  "In_Frame_Ins"      = "#8491B4",
  "Splice_Site"       = "#91D1C2",
  "Nonstop_Mutation"  = "#DC0000"
)

p_mut <- ggplot(mut_prop,
                aes(x = Cohort, y = Proportion, fill = Variant_Classification)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = mutation_colors) +
  theme_pub() +
  labs(title = "Mutation Spectrum by Cohort",
       y = "Proportion of Mutations", fill = "Variant Type")

ggsave(file.path(output_dir, "Fig_MutationSpectrum.pdf"), p_mut, width = 6, height = 5)

############################################################
# DRIVER GENE PANEL
############################################################

step("Driver gene panel")

driver_table <- maf_combined@data %>%
  dplyr::filter(Hugo_Symbol %in% driver_genes) %>%
  dplyr::group_by(Hugo_Symbol, Cohort) %>%
  dplyr::summarise(MutatedSamples = n_distinct(Tumor_Sample_Barcode), .groups = "drop") %>%
  dplyr::group_by(Hugo_Symbol) %>%
  dplyr::filter(max(MutatedSamples) >= 2) %>%
  dplyr::ungroup()

gene_order <- driver_table %>%
  dplyr::group_by(Hugo_Symbol) %>%
  dplyr::summarise(total = sum(MutatedSamples)) %>%
  dplyr::arrange(total) %>%
  dplyr::pull(Hugo_Symbol)

driver_table$Hugo_Symbol <- factor(driver_table$Hugo_Symbol, levels = gene_order)

p_driver <- ggplot(driver_table,
                   aes(x = Hugo_Symbol, y = MutatedSamples, fill = Cohort)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.75), width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = palette_cohort) +
  theme_pub(base_size = 15) +
  theme(axis.text.y = element_text(size = 12, face = "bold"),
        axis.text.x = element_text(size = 11),
        plot.margin = margin(10, 20, 10, 10)) +
  labs(title = "Driver Gene Mutations", y = "Mutated Samples", x = NULL)

p_multi <- ggarrange(p_tmb, p_driver, ncol = 2, widths = c(1, 2),
                     common.legend = TRUE, legend = "top")

ggsave(file.path(output_dir, "Fig_TMB_Driver_Panel.pdf"), p_multi, width = 12, height = 8)

############################################################
# ONCOPLOTS
############################################################

step("Oncoplots")

top_genes <- getGeneSummary(maf_combined) %>%
  dplyr::arrange(desc(MutatedSamples)) %>%
  dplyr::slice_head(n = 20) %>%
  dplyr::pull(Hugo_Symbol)

pdf(file.path(output_dir, "Fig_Oncoplot_Pakistani.pdf"), 10, 7)
tryCatch(oncoplot(maf_pk_full, genes = top_genes, removeNonMutated = FALSE),
         error = function(e) message("Oncoplot (Pakistani) failed: ", e$message),
         finally = dev.off())

pdf(file.path(output_dir, "Fig_Oncoplot_TCGA.pdf"), 12, 7)
tryCatch(oncoplot(tcga_eur_full, genes = top_genes, removeNonMutated = FALSE),
         error = function(e) message("Oncoplot (TCGA) failed: ", e$message),
         finally = dev.off())

############################################################
# FISHER TEST + VOLCANO + FOREST
############################################################

step("Gene-level Fisher tests")

total_pk   <- length(unique(maf_pk_full@data$Tumor_Sample_Barcode))
total_tcga <- length(unique(tcga_eur_full@data$Tumor_Sample_Barcode))

gene_table <- maf_combined@data %>%
  dplyr::filter(Hugo_Symbol %in% driver_genes) %>%
  dplyr::group_by(Hugo_Symbol, Cohort) %>%
  dplyr::summarise(n = n_distinct(Tumor_Sample_Barcode), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Cohort, values_from = n, values_fill = 0) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    fisher_out = list(fisher.test(matrix(
      c(Pakistani, total_pk   - Pakistani,
        TCGA_EUR,  total_tcga - TCGA_EUR), nrow = 2))),
    OR      = fisher_out$estimate,
    p.value = fisher_out$p.value
  ) %>%
  dplyr::select(-fisher_out) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(FDR = p.adjust(p.value, method = "BH")) %>%
  dplyr::arrange(p.value)

write.table(gene_table, file.path(output_dir, "Table_Fisher.tsv"),
            sep = "\t", row.names = FALSE)

plot_df <- gene_table %>%
  dplyr::filter(!is.na(OR), OR > 0, Pakistani >= 2 | TCGA_EUR >= 2) %>%
  dplyr::mutate(log2OR = log2(OR), neglog10p = -log10(p.value))

label_df <- plot_df %>%
  dplyr::filter(FDR < 0.05 | abs(log2OR) > 1) %>%
  dplyr::arrange(p.value) %>%
  dplyr::slice_head(n = 15)

p_volcano <- ggplot(plot_df, aes(x = log2OR, y = neglog10p)) +
  geom_point(aes(color = FDR < 0.05), size = 3) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_color_manual(values = c("grey70","red")) +
  geom_text_repel(data = label_df, aes(label = Hugo_Symbol),
                  size = 3, max.overlaps = 100, box.padding = 0.3) +
  theme_pub() +
  labs(title = "Driver Gene Enrichment",
       x = "log2 Odds Ratio", y = "-log10(p-value)") +
  theme(legend.position = "none")

forest_df <- plot_df %>%
  dplyr::arrange(FDR) %>%
  dplyr::slice_head(n = 12) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    SE      = sqrt(1/Pakistani + 1/(total_pk   - Pakistani) +
                     1/TCGA_EUR  + 1/(total_tcga - TCGA_EUR)),
    CI_low  = exp(log(OR) - 1.96*SE),
    CI_high = exp(log(OR) + 1.96*SE)
  )

p_forest <- ggplot(forest_df, aes(reorder(Hugo_Symbol, OR), OR)) +
  geom_point() +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high)) +
  coord_flip() + scale_y_log10() +
  theme_pub() + labs(title = "Forest Plot")

ggsave(file.path(output_dir, "Fig_Volcano_Forest.pdf"),
       p_volcano + p_forest, width = 12, height = 5)

############################################################
# JACCARD
############################################################

step("Jaccard similarity")

n_pk   <- length(unique(maf_pk_full@data$Tumor_Sample_Barcode))
n_tcga <- length(unique(tcga_eur_full@data$Tumor_Sample_Barcode))

freq_pk <- maf_pk@data %>%
  dplyr::group_by(Hugo_Symbol) %>%
  dplyr::summarise(pct = n_distinct(Tumor_Sample_Barcode) / n_pk * 100)

freq_tcga <- tcga_eur@data %>%
  dplyr::group_by(Hugo_Symbol) %>%
  dplyr::summarise(pct = n_distinct(Tumor_Sample_Barcode) / n_tcga * 100)

genes_pk_5   <- freq_pk   %>% dplyr::filter(pct >= 5) %>% dplyr::pull(Hugo_Symbol)
genes_tcga_5 <- freq_tcga %>% dplyr::filter(pct >= 5) %>% dplyr::pull(Hugo_Symbol)
top20_pk     <- freq_pk   %>% dplyr::arrange(desc(pct)) %>% dplyr::slice_head(n=20) %>% dplyr::pull(Hugo_Symbol)
top20_tcga   <- freq_tcga %>% dplyr::arrange(desc(pct)) %>% dplyr::slice_head(n=20) %>% dplyr::pull(Hugo_Symbol)

jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

jaccard_5pct  <- jaccard(genes_pk_5, genes_tcga_5)
jaccard_top20 <- jaccard(top20_pk, top20_tcga)

# Hard-coded driver lists as in the manuscript (RE-CHECK after adding splice variants)
jaccard_driver <- jaccard(c("TP53","FAT1","CDKN2A","NOTCH1","PIK3CA"),
                          c("TP53","FAT1","CDKN2A","NOTCH1","CASP8","PIK3CA"))
# Data-driven equivalent for comparison
jaccard_driver_computed <- jaccard(intersect(genes_pk_5, driver_genes),
                                   intersect(genes_tcga_5, driver_genes))

cat("Jaccard (>=5%):", jaccard_5pct, "\n")
cat("Jaccard (top20):", jaccard_top20, "\n")
cat("Jaccard (drivers, hard-coded):", jaccard_driver, "\n")
cat("Jaccard (drivers, computed from data):", jaccard_driver_computed, "\n")
cat("Pakistani genes >=5%:", paste(genes_pk_5, collapse = ", "), "\n")
cat("TCGA genes >=5%:", paste(genes_tcga_5, collapse = ", "), "\n")

############################################################
# LOLLIPOP PLOTS
############################################################

step("Lollipop plots")

lolli_dir <- file.path(output_dir, "Lollipop_Plots")
dir.create(lolli_dir, showWarnings = FALSE)

make_lollipop <- function(maf_obj, gene, width = 12, height = 5){
  pdf(file.path(lolli_dir, paste0(gene, "_lollipop.pdf")),
      width = width, height = height)
  on.exit(dev.off(), add = TRUE)   # always close the device, even on error
  par(mar = c(5,4,5,2), xpd = TRUE)
  
  tryCatch({
    lollipopPlot(
      maf              = maf_obj,
      gene             = gene,
      AACol            = "HGVSp_Short",
      showMutationRate = TRUE,
      showDomainLabel  = TRUE,
      labelPos         = "all",
      repel            = TRUE,
      labPosAngle      = 60,
      labPosSize       = 0.7
    )
    title(main = paste0(gene, " \u2014 Pakistani OSCC Cohort"),
          font.main = 2, cex.main = 1.4, line = 2)
  }, error = function(e){
    message("Skipping ", gene, ": ", e$message)
  })
}

for(gene in c("TP53","FAT1","NOTCH1","MTOR")){
  make_lollipop(maf_pk_full, gene)
}

############################################################
# UMAP
############################################################

step("UMAP")

mut_mat <- maf_combined@data %>%
  dplyr::filter(Hugo_Symbol %in% driver_genes) %>%
  dplyr::distinct(Tumor_Sample_Barcode, Hugo_Symbol) %>%
  dplyr::mutate(value = 1) %>%
  tidyr::pivot_wider(names_from  = Hugo_Symbol,
                     values_from = value,
                     values_fill = list(value = 0)) %>%
  dplyr::arrange(Tumor_Sample_Barcode)

sample_ids  <- mut_mat$Tumor_Sample_Barcode
mut_mat_num <- mut_mat %>% dplyr::select(-Tumor_Sample_Barcode)
mut_mat_num[is.na(mut_mat_num)] <- 0
mut_mat_num <- data.frame(lapply(mut_mat_num, as.numeric))

set.seed(42)
umap_res <- uwot::umap(mut_mat_num, n_neighbors = 10,
                       min_dist = 0.3, metric = "hamming")

umap_df <- data.frame(UMAP1 = umap_res[,1],
                      UMAP2 = umap_res[,2],
                      Sample = sample_ids) %>%
  merge(cohort_map, by.x = "Sample", by.y = "Tumor_Sample_Barcode")

p_umap <- ggplot(umap_df, aes(UMAP1, UMAP2, color = Cohort)) +
  geom_point(size = 3) +
  stat_ellipse(level = 0.5) +
  scale_color_manual(values = palette_cohort) +
  theme_pub() + labs(title = "UMAP \u2014 Driver Gene Mutational Profiles")

ggsave(file.path(output_dir, "Fig_UMAP.pdf"), p_umap, width = 6.5, height = 5.5)

############################################################
# HIGH-CONFIDENCE FUNCTIONAL VARIANTS
# FIX 4: splice variants have no SIFT/PolyPhen, so they bypass
#        those filters; exonic variants keep the original rules.
############################################################

step("High-confidence variants")

high_conf <- maf_combined@data %>%
  dplyr::filter(
    Func %in% c("exonic","splicing","exonic;splicing"),
    !is.na(CADD), CADD >= 20,
    is.na(SAS_AF) | SAS_AF < 0.01,
    Variant_Classification == "Splice_Site" |
      (SIFT %in% c("D") & PolyPhen %in% c("D","P"))
  ) %>%
  dplyr::arrange(desc(CADD))

cat("High-confidence variants:", nrow(high_conf), "\n")

write.table(high_conf,
            file.path(output_dir, "Table_HighConfidenceVariants.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

p_cadd <- ggplot(high_conf, aes(x = CADD, fill = Cohort)) +
  geom_histogram(bins = 30, alpha = 0.6, position = "identity") +
  scale_fill_manual(values = palette_cohort) +
  theme_pub() +
  labs(title = "Distribution of Predicted Deleteriousness",
       x = "CADD Phred Score", y = "Variant Count")

ggsave(file.path(output_dir, "Fig_CADD_Distribution.pdf"), p_cadd, width = 7, height = 5)

############################################################
# TABLE EXPORTS
############################################################

write.table(getGeneSummary(maf_combined),
            file.path(output_dir, "Table_TopGenes.tsv"),
            sep = "\t", row.names = FALSE)

write.table(driver_table,
            file.path(output_dir, "Table_DriverGenes.tsv"),
            sep = "\t", row.names = FALSE)

write.table(getSampleSummary(maf_combined) %>%
              merge(cohort_map, by = "Tumor_Sample_Barcode"),
            file.path(output_dir, "Table_TMB.tsv"),
            sep = "\t", row.names = FALSE)

cat("\n=== FINAL ANALYTICAL SAMPLE COUNTS ===\n")
cat("Pakistani ANNOVAR files:", nrow(sample_diagnostic), "\n")
cat("Pakistani full mutation-level cohort:", n_pk_full, "\n")
cat("Pakistani driver-filtered cohort:", n_pk_driver, "\n")
cat("TCGA full mutation-level cohort:", length(unique(tcga_eur_full@data$Tumor_Sample_Barcode)), "\n")
cat("TCGA driver-filtered cohort:", length(unique(tcga_eur@data$Tumor_Sample_Barcode)), "\n")

############################################################
# RAW COUNT + TMB CHECKS
############################################################

cat("\n=== RAW MUTATION COUNTS ===\n")
cat("Pakistani total mutations:", nrow(maf_pk_full@data), "\n")
cat("Pakistani samples:", length(unique(maf_pk_full@data$Tumor_Sample_Barcode)), "\n")
cat("Pakistani mutations per sample (raw):\n")
print(summary(as.numeric(table(maf_pk_full@data$Tumor_Sample_Barcode))))

cat("\nTCGA total mutations:", nrow(tcga_eur_full@data), "\n")
cat("TCGA samples:", length(unique(tcga_eur_full@data$Tumor_Sample_Barcode)), "\n")
cat("TCGA mutations per sample (raw):\n")
print(summary(as.numeric(table(tcga_eur_full@data$Tumor_Sample_Barcode))))

cat("\n=== RAW TMB() OUTPUT ===\n")
cat("Pakistani total_perMB range:\n"); print(summary(tmb_pk$total_perMB))
cat("\nTCGA total_perMB range:\n");     print(summary(tmb_tcga$total_perMB))
cat("\nTMB column names:\n");           print(colnames(tmb_pk))

# Figure 1 — overall TMB (all genes, noise filtered only)
tmb_pk_all   <- tmb(maf_pk_full,   captureSize = capture_size)
tmb_tcga_all <- tmb(tcga_eur_full, captureSize = capture_size)

# Figure 2A — driver gene TMB
tmb_pk_driver   <- tmb(maf_pk,   captureSize = capture_size)
tmb_tcga_driver <- tmb(tcga_eur, captureSize = capture_size)

cat("Overall Pakistani median:", median(tmb_pk_all$total_perMB), "\n")
cat("Overall TCGA median:",      median(tmb_tcga_all$total_perMB), "\n")
cat("Driver Pakistani median:",  median(tmb_pk_driver$total_perMB), "\n")
cat("Driver TCGA median:",       median(tmb_tcga_driver$total_perMB), "\n")

############################################################
# DRIVER GENE MUTATION BURDEN (mutated driver genes per sample)
############################################################

step("Driver burden")

make_driver_burden <- function(full_maf, driver_maf, cohort_label){
  data.frame(
    Tumor_Sample_Barcode = unique(full_maf@data$Tumor_Sample_Barcode),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::left_join(
      driver_maf@data %>%
        dplyr::group_by(Tumor_Sample_Barcode) %>%
        dplyr::summarise(driver_muts = n_distinct(Hugo_Symbol), .groups = "drop"),
      by = "Tumor_Sample_Barcode"
    ) %>%
    dplyr::mutate(
      driver_muts = dplyr::coalesce(as.integer(driver_muts), 0L),
      Cohort = cohort_label
    )
}

driver_burden_pk   <- make_driver_burden(maf_pk_full,   maf_pk,   "Pakistani")
driver_burden_tcga <- make_driver_burden(tcga_eur_full, tcga_eur, "TCGA_EUR")
driver_burden      <- rbind(driver_burden_pk, driver_burden_tcga)

cat("Driver Pakistani median:", median(driver_burden_pk$driver_muts), "\n")
cat("Driver TCGA median:",      median(driver_burden_tcga$driver_muts), "\n")

wt <- wilcox.test(driver_burden_pk$driver_muts, driver_burden_tcga$driver_muts)
cat("Driver burden p-value:", format(wt$p.value, scientific = TRUE), "\n")

############################################################
# FIGURE 2: TMB MULTI-PANEL
############################################################

step("Figure 2")

# --- Panel A ---
tmb_all <- rbind(
  tmb_pk_all   %>% dplyr::mutate(Cohort = "Pakistani"),
  tmb_tcga_all %>% dplyr::mutate(Cohort = "TCGA_EUR")
)

median_all <- tmb_all %>%
  dplyr::group_by(Cohort) %>%
  dplyr::summarise(MedianTMB = median(total_perMB, na.rm = TRUE))

p_tmb_overall <- ggplot(tmb_all,
                        aes(x = Cohort, y = total_perMB, fill = Cohort)) +
  geom_violin(trim = FALSE, alpha = 0.4, width = 0.8) +
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.5) +
  geom_point(data = median_all,
             aes(x = Cohort, y = MedianTMB),
             shape = 23, size = 3, fill = "white") +
  geom_text(data = median_all,
            aes(x = Cohort, y = MedianTMB, label = round(MedianTMB, 2)),
            vjust = -1.2, size = 4) +
  coord_cartesian(ylim = c(0, 50)) +
  stat_compare_means(method = "wilcox.test", label = "p.format",
                     label.x = 1.5, label.y = 47) +
  scale_fill_manual(values = palette_cohort) +
  theme_pub() +
  labs(title = "A: Tumor Mutation Burden", y = "Mutations per Mb", x = NULL)

# --- Panel B ---
median_driver <- driver_burden %>%
  dplyr::group_by(Cohort) %>%
  dplyr::summarise(MedianDriver = median(driver_muts, na.rm = TRUE))

p_tmb_driver <- ggplot(driver_burden,
                       aes(x = Cohort, y = driver_muts, fill = Cohort)) +
  geom_boxplot(width = 0.4, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.5) +
  geom_point(data = median_driver,
             aes(x = Cohort, y = MedianDriver),
             shape = 23, size = 3, fill = "white") +
  geom_text(data = median_driver,
            aes(x = Cohort, y = MedianDriver, label = round(MedianDriver, 1)),
            vjust = -1.2, size = 4) +
  stat_compare_means(method = "wilcox.test", label = "p.format",
                     label.x = 1.5,
                     label.y = max(driver_burden$driver_muts) * 0.95) +
  scale_fill_manual(values = palette_cohort) +
  theme_pub() +
  theme(plot.margin = margin(10, 20, 10, 10)) +
  labs(title = "B: Driver Gene Mutations per Tumour",
       y = "Mutated Driver Genes per Sample", x = NULL)

# --- Panel C: top genes by max cohort-specific frequency ---
driver_freq_all <- maf_combined@data %>%
  dplyr::filter(Hugo_Symbol %in% driver_genes) %>%
  dplyr::group_by(Hugo_Symbol, Cohort) %>%
  dplyr::summarise(MutatedSamples = n_distinct(Tumor_Sample_Barcode), .groups = "drop") %>%
  dplyr::mutate(
    Cohort_N = dplyr::case_when(
      Cohort == "Pakistani" ~ as.numeric(n_pk),
      Cohort == "TCGA_EUR"  ~ as.numeric(n_tcga),
      TRUE ~ NA_real_
    ),
    MutationFrequency = 100 * MutatedSamples / Cohort_N
  )

top_genes_combined <- driver_freq_all %>%
  dplyr::group_by(Hugo_Symbol) %>%
  dplyr::summarise(MaxFrequency = max(MutationFrequency), .groups = "drop") %>%
  dplyr::arrange(desc(MaxFrequency)) %>%
  dplyr::slice_head(n = 20) %>%
  dplyr::pull(Hugo_Symbol)

driver_freq <- driver_freq_all %>%
  dplyr::filter(Hugo_Symbol %in% top_genes_combined) %>%
  tidyr::complete(Hugo_Symbol, Cohort = c("Pakistani", "TCGA_EUR"),
                  fill = list(MutatedSamples = 0)) %>%
  dplyr::mutate(
    Cohort_N = dplyr::case_when(
      Cohort == "Pakistani" ~ as.numeric(n_pk),
      Cohort == "TCGA_EUR"  ~ as.numeric(n_tcga),
      TRUE ~ NA_real_
    ),
    MutationFrequency = 100 * MutatedSamples / Cohort_N
  )

gene_order <- driver_freq %>%
  dplyr::filter(Cohort == "Pakistani") %>%
  dplyr::arrange(MutationFrequency) %>%
  dplyr::pull(Hugo_Symbol)

driver_freq$Hugo_Symbol <- factor(driver_freq$Hugo_Symbol, levels = gene_order)

p_genes <- ggplot(driver_freq,
                  aes(x = Hugo_Symbol, y = MutationFrequency, fill = Cohort)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.75), width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = palette_cohort) +
  theme_pub(base_size = 13) +
  theme(axis.text.y = element_text(size = 11, face = "bold.italic"),
        axis.text.x = element_text(size = 10),
        plot.margin = margin(10, 20, 10, 10)) +
  labs(title = "C: Top Mutated Driver Genes",
       y = "Tumours with Mutation (%)", x = NULL)

p_fig2 <- ggarrange(p_tmb_overall, p_tmb_driver, p_genes,
                    ncol = 3, nrow = 1, widths = c(1, 1, 1.8),
                    common.legend = TRUE, legend = "top")

ggsave(file.path(output_dir, "Fig2_TMB_Driver_Combined.pdf"),
       p_fig2, width = 17, height = 6)

############################################################
# PATHWAY-LEVEL FISHER'S EXACT TEST
############################################################

step("Pathway-level Fisher tests")

# correct denominators: every analysed tumour
n_pak  <- length(unique(maf_pk_full@data$Tumor_Sample_Barcode))
n_tcga <- length(unique(tcga_eur_full@data$Tumor_Sample_Barcode))

# previous driver-filtered denominators, kept for before/after comparison only
n_pak_old  <- length(unique(maf_pk@data$Tumor_Sample_Barcode))
n_tcga_old <- length(unique(tcga_eur@data$Tumor_Sample_Barcode))

cat("\nPathway-test denominators\n")
cat("  corrected : Pakistani", n_pak, "| TCGA", n_tcga, "\n")
cat("  previous  : Pakistani", n_pak_old, "| TCGA", n_tcga_old, "\n")

pathway_list <- list(DDR = ddr_genes, PI3K = pi3k_genes, RAS = ras_genes, WNT = wnt_genes)

count_pathway_samples <- function(maf_data, pathway_genes){
  maf_data %>%
    as.data.frame() %>%
    dplyr::filter(Hugo_Symbol %in% pathway_genes) %>%
    dplyr::summarise(n = dplyr::n_distinct(Tumor_Sample_Barcode)) %>%
    dplyr::pull(n)
}

run_pathway_fisher <- function(n_pak, n_tcga){
  rows <- lapply(names(pathway_list), function(pw){
    genes      <- pathway_list[[pw]]
    n_mut_pak  <- count_pathway_samples(maf_pk@data,  genes)
    n_mut_tcga <- count_pathway_samples(tcga_eur@data, genes)
    
    mat <- matrix(c(n_mut_pak,  n_pak  - n_mut_pak,
                    n_mut_tcga, n_tcga - n_mut_tcga), nrow = 2,
                  dimnames = list(c("Mutated","Not mutated"), c("Pakistani","TCGA_EUR")))
    ft <- fisher.test(mat, alternative = "two.sided")
    
    data.frame(
      Pathway       = pw,
      Pakistani_n   = n_mut_pak,
      Pakistani_pct = round(n_mut_pak  / n_pak  * 100, 1),
      TCGA_n        = n_mut_tcga,
      TCGA_pct      = round(n_mut_tcga / n_tcga * 100, 1),
      OR            = round(unname(ft$estimate), 3),
      CI_low        = round(ft$conf.int[1], 3),
      CI_high       = round(ft$conf.int[2], 3),
      p.value       = ft$p.value,
      stringsAsFactors = FALSE
    )
  })
  dplyr::bind_rows(rows) %>%
    dplyr::mutate(FDR = p.adjust(p.value, method = "BH")) %>%
    dplyr::arrange(p.value)
}

pathway_fisher_df  <- run_pathway_fisher(n_pak, n_tcga)
pathway_fisher_old <- run_pathway_fisher(n_pak_old, n_tcga_old) %>%
  dplyr::mutate(Denominators = paste0("driver-filtered (", n_pak_old, " / ", n_tcga_old, ")"))

cat("\n=== PATHWAY-LEVEL FISHER'S EXACT TEST (corrected denominators",
    n_pak, "/", n_tcga, ") ===\n")
print(pathway_fisher_df)
cat("\n=== for comparison: previous driver-filtered denominators ===\n")
print(pathway_fisher_old)

write.table(pathway_fisher_df,
            file.path(output_dir, "Table_Pathway_Fisher.tsv"),
            sep = "\t", row.names = FALSE)
write.table(pathway_fisher_old,
            file.path(output_dir, "Table_Pathway_Fisher_previous_denominators.tsv"),
            sep = "\t", row.names = FALSE)

############################################################
# ENHANCED PATHWAY PLOT
############################################################

sig_fun <- function(fdr){
  dplyr::case_when(fdr < 0.001 ~ "***", fdr < 0.01 ~ "**", fdr < 0.05 ~ "*", TRUE ~ "ns")
}

pathway_plot_df <- pathway_fisher_df %>%
  tidyr::pivot_longer(cols = c(Pakistani_pct, TCGA_pct),
                      names_to = "Cohort", values_to = "Percentage") %>%
  dplyr::mutate(Cohort = ifelse(Cohort == "Pakistani_pct", "Pakistani", "TCGA_EUR"))

sig_df <- pathway_fisher_df %>%
  dplyr::mutate(y_pos = pmax(Pakistani_pct, TCGA_pct) + 3,
                sig_label = sig_fun(FDR))

p_pathway <- ggplot(pathway_plot_df,
                    aes(x = Pathway, y = Percentage, fill = Cohort)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(data = sig_df,
            aes(x = Pathway, y = y_pos, label = sig_label),
            inherit.aes = FALSE, size = 5, fontface = "bold") +
  scale_fill_manual(values = palette_cohort) +
  theme_pub() +
  labs(title = "Pathway-Level Mutation Burden",
       subtitle = "Proportion of samples with \u2265 1 mutation in pathway",
       x = NULL, y = "Mutated Samples (%)")

ggsave(file.path(output_dir, "Fig_Pathway_Fisher.pdf"), p_pathway, width = 7, height = 5)

cat("\n=== PROPORTIONS FOR MANUSCRIPT ===\n")
for(i in seq_len(nrow(pathway_fisher_df))){
  cat(sprintf("%s: Pakistani %d/%d (%.1f%%) vs TCGA %d/%d (%.1f%%) | OR=%.2f | FDR=%.4f\n",
              pathway_fisher_df$Pathway[i],
              pathway_fisher_df$Pakistani_n[i], n_pak,
              pathway_fisher_df$Pakistani_pct[i],
              pathway_fisher_df$TCGA_n[i], n_tcga,
              pathway_fisher_df$TCGA_pct[i],
              pathway_fisher_df$OR[i],
              pathway_fisher_df$FDR[i]))
}

############################################################
# FINAL SAMPLE RETENTION CHECK
############################################################

cat("\n=== FINAL SAMPLE RETENTION CHECK ===\n")
cat("ANNOVAR files:", length(files), "\n")

full_ids   <- sort(unique(maf_pk_full@data$Tumor_Sample_Barcode))
driver_ids <- sort(unique(maf_pk@data$Tumor_Sample_Barcode))

cat("Full MAF samples:", length(full_ids), "\n")
cat("Driver MAF samples:", length(driver_ids), "\n")

cat("\nSRR31443522 in full MAF:",   "SRR31443522" %in% full_ids, "\n")
cat("SRR31443522 in driver MAF:",   "SRR31443522" %in% driver_ids, "\n")
cat("SRR31443534 in full MAF (should be FALSE, QC-excluded):",
    "SRR31443534" %in% full_ids, "\n")

cat("\nSamples in overall Pakistani TMB output:",
    length(unique(tmb_pk_all$Tumor_Sample_Barcode)), "\n")
cat("Samples in Pakistani driver-burden table:",
    length(unique(driver_burden_pk$Tumor_Sample_Barcode)), "\n")

cat("\nInput samples absent from final full MAF:\n")
print(setdiff(tools::file_path_sans_ext(basename(files)), full_ids))

cat("\nSRR31443522 input file(s):\n")
print(basename(files)[grepl("SRR31443522", basename(files))])
cat("\nSRR31443522 diagnostic row:\n")
print(sample_diagnostic %>% dplyr::filter(grepl("SRR31443522", Sample, fixed = TRUE)))

############################################################
# OUTPUT CHECK
############################################################

expected_outputs <- c(
  "Fig_TMB_Final.pdf","Fig_MutationSpectrum.pdf","Fig_TMB_Driver_Panel.pdf",
  "Fig_Oncoplot_Pakistani.pdf","Fig_Oncoplot_TCGA.pdf","Fig_Volcano_Forest.pdf",
  "Fig_UMAP.pdf","Fig_CADD_Distribution.pdf","Fig2_TMB_Driver_Combined.pdf",
  "Fig_Pathway_Fisher.pdf","Table_Fisher.tsv","Table_HighConfidenceVariants.tsv",
  "Table_TopGenes.tsv","Table_DriverGenes.tsv","Table_TMB.tsv",
  "Table_Pathway_Fisher.tsv","Table_Pakistani_Sample_Retention_Diagnostic.tsv"
)
missing_out <- expected_outputs[!file.exists(file.path(output_dir, expected_outputs))]

step("Done")
cat("Output directory:", normalizePath(output_dir), "\n")
if(length(missing_out) > 0){
  cat("MISSING outputs:\n"); print(missing_out)
} else {
  cat("All expected outputs were written.\n")
}