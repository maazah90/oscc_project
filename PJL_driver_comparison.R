###############################################################################
# PJL (1000 Genomes high-coverage) vs Pakistani OSCC: driver-gene comparison
#
# Requirements:
#   - R packages: data.table, dplyr, tidyr, ggplot2, biomaRt, GenomicRanges,
#     VariantAnnotation, Rsamtools, ggrepel
#   - ANNOVAR installed locally, with table_annovar.pl and hg38 ensGene database
#   - Pakistani analysis objects loaded in R: maf_pk (MAF object) and n_pk_full
#
# This script retrieves PJL variants across the defined driver-gene regions,
# annotates them with ANNOVAR ensGene, then performs descriptive gene/pathway
# frequency comparisons. The tumour and population variant definitions differ;
# interpret tests and plots accordingly.
###############################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(biomaRt)
  library(GenomicRanges)
  library(VariantAnnotation)
  library(Rsamtools)
})
if (!requireNamespace("ggrepel", quietly = TRUE)) {
  stop("Install ggrepel first with install.packages('ggrepel')")
}

# ------------------------------- 0. USER SETTINGS -----------------------------
# Set this to your ANNOVAR installation directory (contains table_annovar.pl).
annovar_dir <- path.expand("annovar")
perl_bin <- "perl"
output_dir <- "PJL_results"

# Set TRUE to force retrieval again from the 1000 Genomes VCFs.
force_refresh_cache <- FALSE

nygc_base <- paste0(
  "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/",
  "1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
)
panel_url <- paste0(
  "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/",
  "integrated_call_samples_v3.20130502.ALL.panel"
)
vcf_url <- function(chr) paste0(
  nygc_base, "1kGP_high_coverage_Illumina.", chr,
  ".filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
)

if (!exists("maf_pk") || !exists("n_pk_full")) {
  stop("Load the Pakistani analysis objects first: maf_pk and n_pk_full.")
}
if (!dir.exists(annovar_dir) || !file.exists(file.path(annovar_dir, "table_annovar.pl"))) {
  stop("annovar_dir must point to a directory containing table_annovar.pl. Update annovar_dir in section 0.")
}
humandb_dir <- file.path(annovar_dir, "humandb")
if (!dir.exists(humandb_dir)) stop("ANNOVAR humandb directory not found: ", humandb_dir)
if (!file.exists(file.path(humandb_dir, "hg38_ensGene.txt"))) {
  stop("Missing hg38_ensGene.txt in ANNOVAR humandb. Install/download the ensGene hg38 database first.")
}
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------- 1. gene sets --------------------------------
pathway_list <- list(
  "DNA damage response" = toupper(c("ATM", "BRCA1", "BRCA2", "CHEK2", "ATR", "CHEK1")),
  "WNT" = toupper(c("CTNNB1", "APC", "AXIN1", "AXIN2", "TCF7L2", "LRP5", "LRP6", "DKK1")),
  "PI3K / mTOR" = toupper(c("PIK3CA", "PIK3R1", "AKT1", "AKT2", "PTEN", "MTOR", "TSC1", "TSC2")),
  "RTK / RAS" = toupper(c("KRAS", "NRAS", "HRAS", "BRAF", "MAP2K1", "MAP2K2", "MAPK1"))
)
driver_genes <- unique(toupper(c(
  "TP53", "CDKN2A", "NOTCH1", "FAT1",
  unlist(pathway_list, use.names = FALSE)
)))
cat("Driver genes:", length(driver_genes), "\n")

# ------------------------------- 2. helpers ----------------------------------
with_retry <- function(fun, tries = 5, what = "request") {
  for (i in seq_len(tries)) {
    result <- tryCatch(fun(), error = function(e) {
      message(what, " failed (attempt ", i, "/", tries, "): ", conditionMessage(e))
      NULL
    })
    if (!is.null(result)) return(result)
    if (i < tries) Sys.sleep(5 * i)
  }
  stop(what, " failed after ", tries, " attempts")
}
q <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
theme_pub <- function() theme_classic(base_size = 12)
empty_sites <- function() data.table(CHROM = character(), POS = integer(), ID = character(), REF = character(), ALT = character())
empty_carriers <- function() data.table(sample = character(), vkey = character(), gt = character())

# ------------------------------- 3. PJL sample list --------------------------
panel <- with_retry(function() fread(panel_url, select = 1:4), what = "1000G population panel")
setnames(panel, c("sample", "pop", "super_pop", "gender"))
pjl_samples <- panel[pop == "PJL", sample]
vcf_samples <- with_retry(function() samples(scanVcfHeader(TabixFile(vcf_url("chr1")))), what = "reading VCF header")
cat("PJL in panel:", length(pjl_samples), "| present in VCF:", sum(pjl_samples %in% vcf_samples), "\n")
pjl_samples <- intersect(pjl_samples, vcf_samples)
if (!length(pjl_samples)) stop("No PJL samples were found in the VCF header.")
n_pjl <- length(pjl_samples)

# ------------------------------- 4. gene coordinates -------------------------
get_mart <- function() {
  for (mirror in c(NA, "useast", "uswest", "asia")) {
    mart <- tryCatch(
      if (is.na(mirror)) useEnsembl("genes", "hsapiens_gene_ensembl") else useEnsembl("genes", "hsapiens_gene_ensembl", mirror = mirror),
      error = function(e) NULL
    )
    if (!is.null(mart)) return(mart)
  }
  stop("Could not connect to Ensembl BioMart to retrieve gene coordinates.")
}
coords_file <- file.path(output_dir, "driver_gene_coords_hg38.tsv")
if (file.exists(coords_file)) {
  g <- fread(coords_file)
} else {
  mart <- get_mart()
  g <- as.data.table(with_retry(function() getBM(
    attributes = c("chromosome_name", "start_position", "end_position", "hgnc_symbol"),
    filters = "hgnc_symbol", values = driver_genes, mart = mart
  ), what = "Ensembl gene-coordinate query"))
  fwrite(g, coords_file, sep = "\t")
}
g <- g[chromosome_name %in% as.character(1:22) & hgnc_symbol %in% driver_genes]
if (!nrow(g)) stop("No driver-gene coordinates were retrieved.")
# Merge all transcript intervals for each gene/chromosome into a gene-wide span.
g <- g[, .(start_position = min(start_position), end_position = max(end_position)),
        by = .(chromosome_name, hgnc_symbol)]
missing_genes <- setdiff(driver_genes, g$hgnc_symbol)
cat("Genes without retrieved coordinates:", if (length(missing_genes)) paste(missing_genes, collapse = ", ") else "none", "\n")
g <- g[order(chromosome_name, start_position)]
gr <- GRanges(seqnames = paste0("chr", g$chromosome_name),
              ranges = IRanges(start = g$start_position, end = g$end_position))

# ------------------------------- 5. retrieve PJL genotypes -------------------
fetch_chr <- function(chr) {
  chr_ranges <- reduce(gr[as.character(seqnames(gr)) == chr])
  if (!length(chr_ranges)) return(list(sites = empty_sites(), carriers = empty_carriers()))
  vcf <- with_retry(function() readVcf(
    TabixFile(vcf_url(chr)), genome = "hg38",
    param = ScanVcfParam(which = chr_ranges, geno = "GT", info = NA, samples = pjl_samples)
  ), what = paste("VCF chromosome", chr))
  if (!nrow(vcf)) return(list(sites = empty_sites(), carriers = empty_carriers()))
  vcf <- vcf[lengths(alt(vcf)) == 1]
  if (!nrow(vcf)) return(list(sites = empty_sites(), carriers = empty_carriers()))
  alts <- as.character(unlist(alt(vcf)))
  vcf <- vcf[!grepl("^<|\\*", alts)] # exclude symbolic and spanning-deletion alleles
  if (!nrow(vcf)) return(list(sites = empty_sites(), carriers = empty_carriers()))
  alts <- as.character(unlist(alt(vcf)))
  rr <- rowRanges(vcf)
  refs <- as.character(ref(vcf))
  vkey <- paste(as.character(seqnames(rr)), start(rr), refs, alts, sep = ":")
  gt <- geno(vcf)$GT
  # A carrier is any genotype containing ALT allele 1; ignore missing genotypes.
  hit <- !is.na(gt) & grepl("(^|[/|])1($|[/|])", gt)
  w <- which(hit, arr.ind = TRUE)
  carriers <- if (!nrow(w)) empty_carriers() else data.table(
    sample = colnames(gt)[w[, 2]], vkey = vkey[w[, 1]], gt = gt[cbind(w[, 1], w[, 2])]
  )
  list(
    sites = data.table(CHROM = as.character(seqnames(rr)), POS = start(rr), ID = vkey, REF = refs, ALT = alts),
    carriers = carriers
  )
}
cache_file <- file.path(output_dir, "PJL_fetch_cache.rds")
if (file.exists(cache_file) && !force_refresh_cache) {
  message("Using cached PJL variant retrieval: ", cache_file, " (set force_refresh_cache=TRUE to refresh)")
  res <- readRDS(cache_file)
} else {
  chromosomes <- unique(as.character(seqnames(gr)))
  res <- lapply(chromosomes, function(chr) { message("Fetching ", chr); fetch_chr(chr) })
  saveRDS(res, cache_file)
}
sites <- unique(rbindlist(lapply(res, `[[`, "sites"), fill = TRUE))
carriers <- unique(rbindlist(lapply(res, `[[`, "carriers"), fill = TRUE))
if (!nrow(sites)) stop("No PJL variants retrieved in the target gene regions.")
cat("PJL variant sites:", nrow(sites), "| carrier records:", nrow(carriers), "\n")
fwrite(carriers, file.path(output_dir, "PJL_carriers.tsv"), sep = "\t", col.names = FALSE)

# ------------------------------- 6. create VCF for ANNOVAR -------------------
vcf_file <- file.path(output_dir, "PJL_sites.vcf")
writeLines(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"), vcf_file)
vcf_sites <- data.table(sites[, .(CHROM, POS, ID, REF, ALT)], QUAL = ".", FILTER = ".", INFO = ".")
fwrite(vcf_sites, vcf_file, sep = "\t", col.names = FALSE, append = TRUE)

# ------------------------------- 7. ANNOVAR annotation -----------------------
# This pipeline uses only ensGene functional annotation; other ANNOVAR databases
# are not needed for classifying the variant types retained below.
tbl <- file.path(annovar_dir, "table_annovar.pl")
anno_prefix <- file.path(output_dir, "PJL_driver")
anno_out <- paste0(anno_prefix, ".hg38_multianno.txt")
if (!file.exists(anno_out)) {
  args <- c(q(tbl), q(vcf_file), q(humandb_dir), "-buildver", "hg38", "-vcfinput",
            "-out", q(anno_prefix), "-protocol", "ensGene", "-operation", "g", "-nastring", ".")
  log <- system2(perl_bin, args, stdout = TRUE, stderr = TRUE)
  cat(log, sep = "\n")
}
if (!file.exists(anno_out)) stop("ANNOVAR did not produce ", anno_out)
ann <- fread(anno_out, sep = "\t", quote = "", fill = TRUE, data.table = TRUE)

pick_col <- function(prefix) {
  cols <- grep(paste0("^", prefix, "\\."), names(ann), value = TRUE)
  if (!length(cols)) stop("Missing ANNOVAR column matching: ", prefix)
  cols[1]
}
func_col <- pick_col("Func")
gene_col <- pick_col("Gene")
exonic_col <- pick_col("ExonicFunc")
key_pat <- "^chr[0-9XYM]+:[0-9]+:[ACGTN]+:[ACGTN]+$"
key_cols <- names(ann)[vapply(ann, function(x) any(grepl(key_pat, head(as.character(x), 500), perl = TRUE)), logical(1))]
if (!length(key_cols)) stop("Could not locate the CHROM:POS:REF:ALT variant key in ANNOVAR output.")
ann[, vkey := as.character(get(key_cols[1]))]

clean_gene <- function(x) {
  vapply(strsplit(gsub("\\([^)]*\\)", "", as.character(x)), "[,;]"), function(s) {
    s <- trimws(s); s <- s[nzchar(s)]
    hits <- s[s %in% driver_genes]
    if (length(hits)) hits[1] else NA_character_
  }, character(1))
}
ann[, gene := clean_gene(ann[[gene_col]])]
ef <- as.character(ann[[exonic_col]])
fn <- as.character(ann[[func_col]])
ann[, class := dplyr::case_when(
  ef %in% c("nonsynonymous SNV", "nonsynonymous_SNV") ~ "Missense_Mutation",
  ef == "stopgain" ~ "Nonsense_Mutation",
  ef == "stoploss" ~ "Nonstop_Mutation",
  ef %in% c("frameshift deletion", "frameshift_deletion") ~ "Frame_Shift_Del",
  ef %in% c("frameshift insertion", "frameshift_insertion") ~ "Frame_Shift_Ins",
  ef %in% c("nonframeshift deletion", "nonframeshift_deletion") ~ "In_Frame_Del",
  ef %in% c("nonframeshift insertion", "nonframeshift_insertion") ~ "In_Frame_Ins",
  grepl("splicing", fn, ignore.case = TRUE) | grepl("splicing", ef, ignore.case = TRUE) ~ "Splice_Site",
  TRUE ~ NA_character_
)]
ann_hits <- unique(ann[!is.na(class) & gene %in% driver_genes, .(vkey, gene, class)])
cat("Annotated qualifying driver variants:", nrow(ann_hits), "\n")
fwrite(ann_hits, file.path(output_dir, "PJL_annotated_driver_variants.tsv"), sep = "\t")

# ------------------------------- 8. sample-level hits ------------------------
carriers <- fread(file.path(output_dir, "PJL_carriers.tsv"), header = FALSE,
                  col.names = c("sample", "vkey", "gt"))
carriers <- carriers[sample %in% pjl_samples]
pjl_hits <- unique(merge(carriers, ann_hits, by = "vkey", allow.cartesian = TRUE)[, .(sample, gene)])
if (!nrow(pjl_hits)) pjl_hits <- data.table(sample = character(), gene = character())
cat("PJL individuals with >=1 qualifying driver-gene variant:", uniqueN(pjl_hits$sample), "of", n_pjl, "\n")
fwrite(pjl_hits, file.path(output_dir, "PJL_sample_gene_hits.tsv"), sep = "\t")

# ------------------------------- 9. Pakistani cohort -------------------------
n_pak <- as.numeric(n_pk_full)
if (!is.finite(n_pak) || n_pak <= 0) stop("n_pk_full must be a positive numeric denominator.")
if (!inherits(maf_pk, "MAF")) warning("maf_pk does not appear to be a maftools MAF object; checking its data slot anyway.")
pak_data <- as.data.table(maf_pk@data)
if (!all(c("Tumor_Sample_Barcode", "Hugo_Symbol") %in% names(pak_data))) stop("maf_pk@data must contain Tumor_Sample_Barcode and Hugo_Symbol.")
pak_hits <- unique(pak_data[, .(sample = as.character(Tumor_Sample_Barcode), gene = toupper(as.character(Hugo_Symbol)))])
pjl_hits[, gene := toupper(gene)]

n_with <- function(hits, genes) length(unique(hits$sample[hits$gene %in% toupper(genes)]))

# ------------------------------- 10. gene-level statistics -------------------
gene_stats <- data.table(gene = driver_genes)
gene_stats[, Pakistan_n := vapply(gene, function(x) n_with(pak_hits, x), numeric(1))]
gene_stats[, PJL_n := vapply(gene, function(x) n_with(pjl_hits, x), numeric(1))]
gene_stats[, `:=`(Pakistan_freq = Pakistan_n / n_pak, PJL_freq = PJL_n / n_pjl)]
gene_stats[, log2OR := log2(((Pakistan_n + 0.5) / (n_pak - Pakistan_n + 0.5)) /
                              ((PJL_n + 0.5) / (n_pjl - PJL_n + 0.5)))]
gene_stats[, p := mapply(function(a, b) fisher.test(matrix(c(a, n_pak - a, b, n_pjl - b), nrow = 2))$p.value,
                          Pakistan_n, PJL_n)]
gene_stats[, FDR := p.adjust(p, method = "BH")]
gene_stats[, Category := fifelse(FDR < 0.05 & log2OR > 0, "Tumour-enriched",
                          fifelse(FDR < 0.05 & log2OR < 0, "PJL-enriched", "Not significant"))]
setorder(gene_stats, p)
fwrite(gene_stats, file.path(output_dir, "PJL_driver_enrichment_table.csv"))

# ------------------------------- 11. pathway-level statistics ---------------
path_stats <- rbindlist(lapply(names(pathway_list), function(pw) {
  genes <- pathway_list[[pw]]
  a <- n_with(pak_hits, genes); b <- n_with(pjl_hits, genes)
  ft <- fisher.test(matrix(c(a, n_pak - a, b, n_pjl - b), nrow = 2))
  data.table(Pathway = pw, Pakistan_n = a, PJL_n = b,
            Pakistan = a / n_pak, PJL = b / n_pjl,
            OR = unname(ft$estimate), p = ft$p.value)
}))
path_stats[, FDR := p.adjust(p, method = "BH")]
fwrite(path_stats, file.path(output_dir, "PJL_pathway_enrichment_table.csv"))

# ------------------------------- 12. plots ----------------------------------
cols <- c(Pakistan = "#D55E00", PJL = "#009E73")
p_scatter <- ggplot(gene_stats, aes(Pakistan_freq, PJL_freq, label = gene)) +
  geom_abline(linetype = "dashed", colour = "grey60") + geom_point(size = 3, alpha = .7) +
  ggrepel::geom_text_repel(size = 3, max.overlaps = 50) + theme_pub() +
  labs(title = "Driver gene carrier frequency", x = "Pakistan (fraction of tumours)", y = "PJL (fraction of individuals)")
p_volcano_pjl <- ggplot(gene_stats, aes(log2OR, -log10(p), colour = Category)) +
  geom_point(size = 3, alpha = .85) + geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted") +
  scale_colour_manual(values = c("Tumour-enriched" = "#D55E00", "PJL-enriched" = "#0072B2", "Not significant" = "grey60")) +
  theme_pub() + labs(title = "Pakistani OSCC vs PJL", x = "log2 odds ratio", y = "-log10(p)")
p_path_pjl <- path_stats %>% pivot_longer(c(Pakistan, PJL), names_to = "Cohort", values_to = "Freq") %>%
  ggplot(aes(Pathway, Freq * 100, fill = Cohort)) + geom_col(position = position_dodge(.75), width = .7) +
  scale_fill_manual(values = cols) + theme_pub() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Pathway alteration frequency", y = "Samples with >=1 hit (%)", x = NULL)

for (nm in c("p_scatter", "p_volcano_pjl", "p_path_pjl")) {
  ggsave(file.path(output_dir, paste0("PJL_", nm, ".pdf")), get(nm), width = 7, height = 5)
  ggsave(file.path(output_dir, paste0("PJL_", nm, ".png")), get(nm), width = 7, height = 5, dpi = 300)
}

cat("\nDone. Outputs saved in:", normalizePath(output_dir), "\n")
cat("PJL sample denominator:", n_pjl, "\nPakistani denominator:", n_pak, "\n")
print(gene_stats)
print(path_stats)
