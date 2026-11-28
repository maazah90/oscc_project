
############################################################
# 🧬 CLINICAL TARGET VALIDATION
# Therapeutic associations, cohort comparison,
# and gene–drug association network
############################################################

library(data.table)
library(dplyr)
library(stringr)
library(tidyr)
library(ggplot2)
library(igraph)
library(ggraph)
library(tidygraph)

############################################################
# 📁 OUTPUT DIRECTORY
############################################################

output_dir <- "final_figures_directory"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

############################################################
# 🎯 ACTIONABLE / THERAPEUTICALLY ASSOCIATED GENE SET
############################################################

actionable_genes <- toupper(c(
  "EGFR","ERBB2","ERBB3",
  "PIK3CA","PIK3R1","PTEN","MTOR",
  "KRAS","NRAS","HRAS","BRAF","MAP2K1",
  "CDK4","CDK6","CCND1","CDKN2A",
  "BRCA1","BRCA2","ATM","ATR",
  "FGFR1","FGFR2","FGFR3",
  "ALK","ROS1","RET","MET"
))

############################################################
# 📊 FINAL COHORT SIZES
############################################################

# Pakistani cohort after final QC filtering:
# 30 samples retained; SRR31443534 excluded for very low depth.
# SRR31443522 remains in the cohort despite having no driver-gene mutations.
n_pk <- 30

# TCGA full noise-filtered cohort. Include all 294 tumours in the denominator,
# including samples with no retained mutations in the selected driver panel.
n_tcga <- 294


############################################################
# 📌 SAFE GENE CLEANING
############################################################

clean_gene <- function(x){
  
  x <- as.character(x)
  
  # Keep first gene if multiple genes are reported
  x <- sub("[,;].*$", "", x)
  
  # Standardise capitalization and whitespace
  x <- toupper(trimws(x))
  
  # Convert empty / missing values to NA
  x[x %in% c("", ".", "NA")] <- NA
  
  return(x)
}


############################################################
# 🔄 ANNOVAR → CLEAN TABLE
############################################################

convert_annovar_to_clean <- function(file){
  
  df <- fread(file)
  
  df$Gene <- clean_gene(df$Gene.ensGene)
  df$Func <- df$ExonicFunc.ensGene
  
  df <- df %>%
    filter(!is.na(Gene)) %>%
    filter(Func != "synonymous SNV")
  
  sample <- gsub(
    "\\.hg38_multianno.*",
    "",
    basename(file)
  )
  
  data.frame(
    Hugo_Symbol = df$Gene,
    Variant_Class = df$Func,
    Sample = sample,
    stringsAsFactors = FALSE
  )
}


files <- list.files(
  "annovar_results",
  pattern = "\\.hg38_multianno\\.txt$",
  full.names = TRUE
)

maf_df <- bind_rows(
  lapply(files, convert_annovar_to_clean)
) %>%
  # Exclude the very-low-depth sample from all outputs derived from ANNOVAR.
  # Do not exclude SRR31443522: it remains part of the 30-sample cohort.
  filter(Sample != "SRR31443534")


############################################################
# 🧬 VARIANT STANDARDISATION
############################################################

maf_df$Variant_Classification <- case_when(
  
  maf_df$Variant_Class %in%
    c("nonsynonymous SNV","nonsynonymous_SNV") ~
    "Missense_Mutation",
  
  maf_df$Variant_Class == "stopgain" ~
    "Nonsense_Mutation",
  
  maf_df$Variant_Class == "stoploss" ~
    "Nonstop_Mutation",
  
  maf_df$Variant_Class %in%
    c("frameshift deletion","frameshift_deletion") ~
    "Frame_Shift_Del",
  
  maf_df$Variant_Class %in%
    c("frameshift insertion","frameshift_insertion") ~
    "Frame_Shift_Ins",
  
  maf_df$Variant_Class %in%
    c("nonframeshift deletion","nonframeshift_deletion") ~
    "In_Frame_Del",
  
  maf_df$Variant_Class %in%
    c("nonframeshift insertion","nonframeshift_insertion") ~
    "In_Frame_Ins",
  
  TRUE ~ NA_character_
)

maf_df <- maf_df %>%
  filter(!is.na(Variant_Classification))


############################################################
# 🧪 THERAPEUTIC PATHWAY / TARGET CLASS MAPPING
############################################################

drug_targets <- list(
  
  EGFR_family = c(
    "EGFR","ERBB2","ERBB3"
  ),
  
  PI3K_pathway = c(
    "PIK3CA","PIK3R1","PTEN","MTOR"
  ),
  
  MAPK_pathway = c(
    "KRAS","NRAS","HRAS","BRAF","MAP2K1"
  ),
  
  Cell_cycle = c(
    "CDK4","CDK6","CCND1","CDKN2A"
  ),
  
  DNA_damage = c(
    "BRCA1","BRCA2","ATM","ATR"
  ),
  
  RTK = c(
    "FGFR1","FGFR2","FGFR3",
    "ALK","ROS1","RET","MET"
  )
)

maf_df$Drug_Target_Class <- NA_character_

for (i in names(drug_targets)) {
  
  maf_df$Drug_Target_Class[
    maf_df$Hugo_Symbol %in% drug_targets[[i]]
  ] <- i
  
}


############################################################
# 📊 TABLE 1: CLINICALLY / THERAPEUTICALLY ASSOCIATED GENES
############################################################

maf_df <- maf_df %>%
  mutate(
    Actionable = Hugo_Symbol %in% actionable_genes
  )

clinical_targets <- maf_df %>%
  filter(Actionable) %>%
  group_by(
    Hugo_Symbol,
    Drug_Target_Class
  ) %>%
  summarise(
    Mutated_Samples = n_distinct(Sample),
    Total_Mutations = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(Mutated_Samples))


write.table(
  clinical_targets,
  file.path(
    output_dir,
    "Table_Clinical_Actionable.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


############################################################
# 🧬 SUBSET ACTIONABLE GENES FROM FULL, NOISE-FILTERED COHORT DATA
############################################################

# IMPORTANT:
# Run this script in the analysis environment after the main MAF pipeline
# has created maf_pk_full and tcga_eur_full. These are the broader,
# noise-filtered MAF objects, not the driver-filtered maf_pk / tcga_eur
# objects and not maf_combined.

if (!exists("maf_pk_full") || !exists("tcga_eur_full")) {
  stop(
    "Required objects maf_pk_full and tcga_eur_full were not found. ",
    "Run the main MAF pipeline first, then source this script in that R session."
  )
}

pk_actionable <- as.data.frame(maf_pk_full@data) %>%
  mutate(
    Hugo_Symbol = toupper(as.character(Hugo_Symbol)),
    Cohort = "Pakistani"
  ) %>%
  filter(
    Hugo_Symbol %in% actionable_genes,
    Tumor_Sample_Barcode != "SRR31443534"
  )

tcga_actionable <- as.data.frame(tcga_eur_full@data) %>%
  mutate(
    Hugo_Symbol = toupper(as.character(Hugo_Symbol)),
    Cohort = "TCGA_EUR"
  ) %>%
  filter(
    Hugo_Symbol %in% actionable_genes
  )

actionable_df <- bind_rows(
  pk_actionable,
  tcga_actionable
)

# Sanity checks: the cohort denominators are full cohort sizes, not the
# number of samples represented by mutation rows in this actionable subset.
stopifnot(n_pk == 30, n_tcga == 294)

message(
  "Actionable-gene variant records loaded: Pakistani = ",
  nrow(pk_actionable),
  "; TCGA_EUR = ", nrow(tcga_actionable)
)

message(
  "Distinct samples represented by actionable mutations: Pakistani = ",
  dplyr::n_distinct(pk_actionable$Tumor_Sample_Barcode),
  "; TCGA_EUR = ",
  dplyr::n_distinct(tcga_actionable$Tumor_Sample_Barcode)
)


############################################################
# 📊 PATIENT-LEVEL THERAPEUTIC ASSOCIATION
############################################################

# Patients with ≥1 actionable / therapeutically
# associated alteration. Samples with no actionable rows are not present
# in actionable_df, so use the final cohort sizes below for denominators.
patients_actionable <- actionable_df %>%
  distinct(
    Tumor_Sample_Barcode,
    Cohort
  )

# Count positive samples observed in the actionable-gene subset.
actionable_counts <- patients_actionable %>%
  count(Cohort, name = "Actionable")

# Use the full cohort denominators, not the samples represented by rows
# in the actionable-gene subset. This retains samples without actionable
# mutations (including SRR31443522, if it has none) in the denominator.
therapeutic_association_rate <- tibble::tibble(
  Cohort = c("Pakistani", "TCGA_EUR"),
  Total = c(n_pk, n_tcga)
) %>%
  left_join(actionable_counts, by = "Cohort") %>%
  mutate(
    Actionable = tidyr::replace_na(Actionable, 0L),
    Percent = Actionable / Total * 100
  )


write.table(
  therapeutic_association_rate,
  file.path(
    output_dir,
    "Table_Therapeutic_Association_Rate_ByCohort.tsv"
  ),
  sep = "\t",
  row.names = FALSE
)


############################################################
# 📊 ACTIONABLE / THERAPEUTICALLY ASSOCIATED GENES
# BY COHORT
############################################################

actionable_summary <- actionable_df %>%
  
  group_by(
    Hugo_Symbol,
    Cohort
  ) %>%
  
  summarise(
    
    Mutated_Samples =
      n_distinct(
        Tumor_Sample_Barcode
      ),
    
    .groups = "drop"
  )


write.table(
  actionable_summary,
  file.path(
    output_dir,
    "Table_Therapeutic_Association_ByCohort.tsv"
  ),
  sep = "\t",
  row.names = FALSE
)


############################################################
# 📊 STATISTICAL TEST
# THERAPEUTIC ASSOCIATION RATE
############################################################

pak_total <-
  therapeutic_association_rate$Total[
    therapeutic_association_rate$Cohort == "Pakistani"
  ]

tcga_total <-
  therapeutic_association_rate$Total[
    therapeutic_association_rate$Cohort == "TCGA_EUR"
  ]

pak_act <-
  therapeutic_association_rate$Actionable[
    therapeutic_association_rate$Cohort == "Pakistani"
  ]

tcga_act <-
  therapeutic_association_rate$Actionable[
    therapeutic_association_rate$Cohort == "TCGA_EUR"
  ]


fisher_table <- matrix(
  c(
    pak_act,
    pak_total - pak_act,
    tcga_act,
    tcga_total - tcga_act
  ),
  nrow = 2,
  byrow = TRUE
)


fisher_res <- fisher.test(
  fisher_table
)


write.table(
  data.frame(
    OddsRatio = as.numeric(
      fisher_res$estimate
    ),
    P_value = fisher_res$p.value
  ),
  file.path(
    output_dir,
    "Table_Therapeutic_Association_Fisher.tsv"
  ),
  sep = "\t",
  row.names = FALSE
)


############################################################
# 📊 FIGURE 1: PATIENTS WITH POTENTIAL THERAPEUTIC ASSOCIATIONS
############################################################

# Create readable cohort labels
therapeutic_association_rate_plot <- therapeutic_association_rate %>%
  mutate(
    Cohort_Label = case_when(
      Cohort == "Pakistani" ~ "Pakistani",
      Cohort == "TCGA_EUR"  ~ "TCGA",
      TRUE ~ Cohort
    ),
    Label = paste0(
      round(Percent, 1), "%\n",
      "(", Actionable, "/", Total, ")"
    )
  )

p_therapeutic_association_rate <- ggplot(
  therapeutic_association_rate_plot,
  aes(
    x = Cohort_Label,
    y = Percent,
    fill = Cohort
  )
) +
  
  geom_col(
    width = 0.55,
    colour = "black",
    linewidth = 0.3
  ) +
  
  # Percentage + patient count above each bar
  geom_text(
    aes(
      label = Label,
      y = Percent
    ),
    vjust = -0.35,
    size = 4.2,
    fontface = "bold"
  ) +
  
  # p-value placed below the title, rather than overlapping bars
  annotate(
    "text",
    x = 1.5,
    y = max(therapeutic_association_rate_plot$Percent) * 1.20,
    label = paste0(
      "Fisher's exact test: p = ",
      format.pval(
        fisher_res$p.value,
        digits = 3,
        eps = 0.001
      )
    ),
    size = 3.8
  ) +
  
  scale_fill_manual(
    values = palette_cohort
  ) +
  
  scale_y_continuous(
    limits = c(
      0,
      max(therapeutic_association_rate_plot$Percent) * 1.35
    ),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  theme_pub() +
  
  theme(
    plot.title = element_text(
      size = 15,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 8)
    ),
    plot.subtitle = element_text(
      size = 10.5,
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    axis.title.x = element_blank(),
    axis.title.y = element_text(
      size = 11
    ),
    axis.text.x = element_text(
      size = 11,
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 10
    ),
    legend.position = "none",
    plot.margin = margin(
      15, 15, 15, 15
    )
  ) +
  
  labs(
    title = "Potential Therapeutic Associations",
    subtitle = "Patients with ≥1 mutation in a gene with a therapeutic association",
    y = "Patients (%)"
  )

ggsave(
  file.path(
    output_dir,
    "Fig_Therapeutic_Association_Rate.pdf"
  ),
  p_therapeutic_association_rate,
  width = 6,
  height = 5.5,
  device = cairo_pdf
)

############################################################
# 🧬 THERAPEUTIC ASSOCIATION NETWORK
# Publication-style gene → drug network
############################################################

library(igraph)
library(ggraph)
library(tidygraph)
library(dplyr)
library(ggplot2)

############################################################
# 1. DEFINE GENE–DRUG ASSOCIATIONS
############################################################

therapeutic_network <- tibble::tribble(
  ~Gene,    ~Drug,          ~Evidence,
  
  "EGFR",   "Cetuximab",    "Approved",
  
  "ERBB2",  "Trastuzumab",  "Context-dependent",
  
  "PIK3CA", "Alpelisib",    "Context-dependent",
  
  "FGFR1",  "Erdafitinib",  "Context-dependent",
  "FGFR2",  "Erdafitinib",  "Context-dependent",
  "FGFR3",  "Erdafitinib",  "Context-dependent",
  
  "BRCA1",  "Olaparib",     "Context-dependent",
  "BRCA2",  "Olaparib",     "Context-dependent",
  "ATM",    "Olaparib",     "Investigational",
  
  "ATR",    "Ceralasertib", "Investigational",
  "ATR",    "Elimusertib",  "Investigational",
  
  "MTOR",   "Everolimus",   "Context-dependent",
  
  "CDKN2A", "Palbociclib",  "Investigational",
  "CDK6",   "Palbociclib",  "Investigational",
  
  "MET",    "Crizotinib",   "Context-dependent",
  "ALK",    "Crizotinib",   "Context-dependent",
  "ROS1",   "Crizotinib",   "Context-dependent",
  
  "RET",    "Selpercatinib","Context-dependent"
)

############################################################
# 2. GENE MUTATION FREQUENCY
############################################################

gene_frequency <- actionable_df %>%
  group_by(Hugo_Symbol, Cohort) %>%
  summarise(
    Mutated_Samples = n_distinct(Tumor_Sample_Barcode),
    .groups = "drop"
  ) %>%
  mutate(
    Cohort_N = case_when(
      Cohort == "Pakistani" ~ n_pk,
      Cohort == "TCGA_EUR"  ~ n_tcga,
      TRUE ~ NA_real_
    ),
    
    MutationFrequency =
      100 * Mutated_Samples / Cohort_N
  )

############################################################
# 3. MAXIMUM FREQUENCY ACROSS COHORTS
############################################################

gene_frequency_summary <- gene_frequency %>%
  group_by(Hugo_Symbol) %>%
  summarise(
    MaxFrequency = max(
      MutationFrequency,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

############################################################
# 4. KEEP ONLY GENES ACTUALLY PRESENT IN DATA
############################################################

therapeutic_network <- therapeutic_network %>%
  filter(
    Gene %in% gene_frequency_summary$Hugo_Symbol
  )

############################################################
# 5. GENE NODE TABLE
############################################################

gene_nodes <- therapeutic_network %>%
  distinct(Gene) %>%
  left_join(
    gene_frequency_summary,
    by = c(
      "Gene" = "Hugo_Symbol"
    )
  ) %>%
  transmute(
    name = Gene,
    node_type = "Gene",
    frequency = MaxFrequency
  )

############################################################
# 6. DRUG NODE TABLE
############################################################

drug_nodes <- therapeutic_network %>%
  distinct(Drug) %>%
  transmute(
    name = Drug,
    node_type = "Drug",
    frequency = NA_real_
  )

############################################################
# 7. COMBINE NODES
############################################################

nodes <- bind_rows(
  gene_nodes,
  drug_nodes
)

############################################################
# 8. EDGE TABLE
############################################################

edges <- therapeutic_network %>%
  transmute(
    from = Gene,
    to = Drug,
    Evidence = Evidence
  )

############################################################
# 9. BUILD GRAPH
############################################################

g <- tbl_graph(
  nodes = nodes,
  edges = edges,
  directed = FALSE
)

############################################################
# 10. MANUAL LEFT → RIGHT LAYOUT
############################################################

# Order genes by mutation frequency
gene_order <- gene_nodes %>%
  arrange(frequency) %>%
  pull(name)

# Put drugs in an order that keeps shared drugs central
drug_order <- drug_nodes %>%
  mutate(
    degree = sapply(
      name,
      function(x)
        sum(therapeutic_network$Drug == x)
    )
  ) %>%
  arrange(desc(degree), name) %>%
  pull(name)

############################################################
# Vertical spacing
############################################################

gene_y <- seq(
  from = length(gene_order),
  to = 1,
  length.out = length(gene_order)
)

drug_y <- seq(
  from = length(drug_order),
  to = 1,
  length.out = length(drug_order)
)

############################################################
# Explicit coordinates
############################################################

layout_df <- bind_rows(
  
  data.frame(
    name = gene_order,
    x = 0,
    y = gene_y
  ),
  
  data.frame(
    name = drug_order,
    x = 1,
    y = drug_y
  )
  
)

############################################################
# 11. ADD NODE INFORMATION
############################################################

layout_df <- layout_df %>%
  left_join(
    nodes,
    by = "name"
  )

############################################################
# 12. PLOT
############################################################

p_network <- ggraph(
  g,
  layout = "manual",
  x = layout_df$x,
  y = layout_df$y
) +
  
  ##########################################################
# EDGES
##########################################################

geom_edge_link(
  aes(
    colour = Evidence,
    linetype = Evidence
  ),
  linewidth = 1.0,
  alpha = 0.75
) +
  
##########################################################
# GENE NODES
##########################################################

geom_node_point(
  data = function(x)
    dplyr::filter(
      x,
      node_type == "Gene"
    ),
  
  aes(
    size = frequency
  ),
  
  shape = 21,
  
  fill = "#4C78A8",
  colour = "#1F3A5F",
  
  stroke = 1.2
) +
  
##########################################################
# DRUG NODES
##########################################################

geom_node_point(
  data = function(x)
    dplyr::filter(
      x,
      node_type == "Drug"
    ),
  
  shape = 22,
  
  size = 7,
  
  fill = "#B279A2",
  colour = "#633D61",
  
  stroke = 1.2
) +
  
##########################################################
# GENE LABELS
##########################################################

geom_node_text(
  data = function(x)
    dplyr::filter(
      x,
      node_type == "Gene"
    ),
  
  aes(
    label = name
  ),
  
  hjust = 1.5,
  nudge_x = -0.04,
  
  fontface = "italic",
  
  size = 4.2,
  
  colour = "#1F3A5F"
) +
  
##########################################################
# DRUG LABELS
##########################################################

geom_node_text(
  data = function(x)
    dplyr::filter(
      x,
      node_type == "Drug"
    ),
  
  aes(
    label = name
  ),
  
  hjust = -0.15,
  
  size = 3.9,
  
  fontface = "bold",
  
  colour = "#633D61"
) +
  
##########################################################
# EVIDENCE COLOURS
##########################################################

scale_colour_manual(
  values = c(
    "Approved" = "#1B5E20",
    "Context-dependent" = "#7B5E00",
    "Investigational" = "#8E4585"
  ),
  
  name = "Evidence level"
) +
  
##########################################################
# EVIDENCE LINE TYPES
##########################################################

scale_linetype_manual(
  values = c(
    "Approved" = "solid",
    "Context-dependent" = "dashed",
    "Investigational" = "dotted"
  ),
  
  name = "Evidence level"
) +
  
  ##########################################################
# GENE NODE SIZE
##########################################################

scale_size_continuous(
  range = c(5, 13),
  
  name =
    "Maximum mutation\nfrequency (%)"
) +
  
  ##########################################################
# HEADINGS
##########################################################

annotate(
  "text",
  x = 0,
  y = length(gene_order) + 0.9,
  
  label = "RECURRENTLY MUTATED GENES",
  
  fontface = "bold",
  size = 4.2,
  
  colour = "#1F3A5F"
) +
  
  annotate(
    "text",
    x = 1,
    y = length(drug_order) + 0.9,
    
    label = "THERAPEUTIC AGENTS",
    
    fontface = "bold",
    size = 4.2,
    
    colour = "#633D61"
  ) +
  
  ##########################################################
# TITLES
##########################################################

labs(
  title =
    "Potential Therapeutic Associations",
  
  subtitle =
    "Recurrently mutated genes linked to therapeutic agents by clinical evidence level"
) +
  
  ##########################################################
# LIMITS
##########################################################

expand_limits(
  x = c(-0.35, 1.35),
  y = c(0.2, max(
    length(gene_order),
    length(drug_order)
  ) + 1.2)
) +
  
  ##########################################################
# THEME
##########################################################

theme_void(
  base_size = 13
) +
  
  theme(
    
    legend.position = "right",
    
    plot.title = element_text(
      size = 17,
      face = "bold",
      hjust = 0.5
    ),
    
    plot.subtitle = element_text(
      size = 11,
      hjust = 0.5,
      colour = "grey30"
    ),
    
    plot.margin =
      margin(
        25, 45, 25, 45
      )
  )

############################################################
# 13. SAVE PDF
############################################################

ggsave(
  file.path(
    output_dir,
    "Fig_Drug_Gene_Network.pdf"
  ),
  
  p_network,
  
  width = 11,
  height = 9,
  
  device = cairo_pdf
)

############################################################
# 14. SAVE HIGH-RESOLUTION PNG PREVIEW
############################################################

ggsave(
  file.path(
    output_dir,
    "Fig_Drug_Gene_Network_preview.png"
  ),
  
  p_network,
  
  width = 11,
  height = 9,
  
  dpi = 300
)



############################################################
# 📊 FIGURE 2:
# POTENTIAL THERAPEUTIC ASSOCIATIONS BY GENE
############################################################

# Calculate mutation frequency within each cohort

therapeutic_gene_freq <- actionable_df %>%
  
  group_by(
    Hugo_Symbol,
    Cohort
  ) %>%
  
  summarise(
    
    Mutated_Samples =
      n_distinct(
        Tumor_Sample_Barcode
      ),
    
    .groups = "drop"
  ) %>%
  
  mutate(
    
    Cohort_N =
      case_when(
        
        Cohort == "Pakistani" ~
          n_pk,
        
        Cohort == "TCGA_EUR" ~
          n_tcga,
        
        TRUE ~
          NA_real_
      ),
    
    MutationFrequency =
      100 *
      Mutated_Samples /
      Cohort_N
  )


############################################################
# MAKE SURE GENES ABSENT FROM ONE COHORT
# ARE REPRESENTED AS ZERO
############################################################

therapeutic_gene_freq <-
  
  therapeutic_gene_freq %>%
  
  complete(
    
    Hugo_Symbol,
    
    Cohort =
      c(
        "Pakistani",
        "TCGA_EUR"
      ),
    
    fill = list(
      Mutated_Samples = 0
    )
  ) %>%
  
  mutate(
    
    Cohort_N =
      case_when(
        
        Cohort == "Pakistani" ~
          n_pk,
        
        Cohort == "TCGA_EUR" ~
          n_tcga,
        
        TRUE ~
          NA_real_
      ),
    
    MutationFrequency =
      100 *
      Mutated_Samples /
      Cohort_N
  )


############################################################
# ORDER GENES BY MAXIMUM MUTATION FREQUENCY
############################################################

gene_order <-
  
  therapeutic_gene_freq %>%
  
  group_by(
    Hugo_Symbol
  ) %>%
  
  summarise(
    
    MaxFrequency =
      max(
        MutationFrequency,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) %>%
  
  arrange(
    MaxFrequency
  ) %>%
  
  pull(
    Hugo_Symbol
  )


therapeutic_gene_freq$Hugo_Symbol <-
  
  factor(
    
    therapeutic_gene_freq$Hugo_Symbol,
    
    levels =
      gene_order
  )


############################################################
# PLOT
############################################################

p_therapeutic_genes <-
  
  ggplot(
    
    therapeutic_gene_freq,
    
    aes(
      
      x = Hugo_Symbol,
      
      y = MutationFrequency,
      
      fill = Cohort
    )
  ) +
  
  geom_bar(
    
    stat = "identity",
    
    position =
      position_dodge(
        width = 0.75
      ),
    
    width = 0.7
  ) +
  
  coord_flip() +
  
  scale_fill_manual(
    
    values =
      palette_cohort
  ) +
  
  theme_pub(
    base_size = 13
  ) +
  
  theme(
    
    axis.text.y =
      element_text(
        
        size = 11,
        
        face =
          "bold.italic"
      ),
    
    axis.text.x =
      element_text(
        size = 10
      ),
    
    plot.margin =
      margin(
        10,
        20,
        10,
        10
      )
  ) +
  
  labs(
    
    title =
      "Genes with Potential Therapeutic Associations",
    
    y =
      "Tumours with Mutation (%)",
    
    x = NULL
  )


############################################################
# SAVE FIGURE 2
############################################################

ggsave(
  
  file.path(
    output_dir,
    "Fig_Therapeutic_Association_Genes.pdf"
  ),
  
  p_therapeutic_genes,
  
  width = 8,
  
  height = 7
)


############################################################
# 📊 FIGURE 3: PATHWAY-LEVEL POTENTIAL THERAPEUTIC ASSOCIATIONS
############################################################

drug_targets <- list(
  EGFR_family = c("EGFR","ERBB2","ERBB3"),
  PI3K_pathway = c("PIK3CA","PIK3R1","PTEN","MTOR"),
  MAPK_pathway = c("KRAS","NRAS","HRAS","BRAF","MAP2K1"),
  Cell_cycle = c("CDK4","CDK6","CCND1","CDKN2A"),
  DNA_damage = c("BRCA1","BRCA2","ATM","ATR"),
  RTK = c("FGFR1","FGFR2","FGFR3","ALK","ROS1","RET","MET")
)

############################################################
# ASSIGN PATHWAYS
############################################################

actionable_df$Pathway <- NA_character_

for (i in names(drug_targets)) {
  actionable_df$Pathway[
    actionable_df$Hugo_Symbol %in% drug_targets[[i]]
  ] <- i
}

############################################################
# CALCULATE PATIENT-LEVEL PATHWAY FREQUENCY
############################################################

pathway_actionable <- actionable_df %>%
  filter(!is.na(Pathway)) %>%
  group_by(Cohort, Pathway) %>%
  summarise(
    Mutated_Samples = n_distinct(Tumor_Sample_Barcode),
    .groups = "drop"
  ) %>%
  mutate(
    Cohort_N = case_when(
      Cohort == "Pakistani" ~ n_pk,
      Cohort == "TCGA_EUR" ~ n_tcga,
      TRUE ~ NA_real_
    ),
    MutationFrequency = 100 * Mutated_Samples / Cohort_N
  )

############################################################
# MAKE SURE ABSENT PATHWAYS ARE SHOWN AS ZERO
############################################################

pathway_actionable <- pathway_actionable %>%
  tidyr::complete(
    Pathway,
    Cohort = c("Pakistani", "TCGA_EUR"),
    fill = list(
      Mutated_Samples = 0,
      MutationFrequency = 0
    )
  ) %>%
  mutate(
    Cohort_N = case_when(
      Cohort == "Pakistani" ~ n_pk,
      Cohort == "TCGA_EUR" ~ n_tcga,
      TRUE ~ NA_real_
    ),
    MutationFrequency = 100 * Mutated_Samples / Cohort_N
  )

############################################################
# CLEAN PATHWAY LABELS
############################################################

pathway_actionable <- pathway_actionable %>%
  mutate(
    Pathway_Label = case_when(
      Pathway == "EGFR_family" ~ "EGFR family",
      Pathway == "PI3K_pathway" ~ "PI3K pathway",
      Pathway == "MAPK_pathway" ~ "MAPK pathway",
      Pathway == "Cell_cycle" ~ "Cell cycle",
      Pathway == "DNA_damage" ~ "DNA damage",
      Pathway == "RTK" ~ "Receptor tyrosine kinases",
      TRUE ~ Pathway
    )
  )

############################################################
# ORDER PATHWAYS BY MAXIMUM FREQUENCY
############################################################

pathway_order <- pathway_actionable %>%
  group_by(Pathway_Label) %>%
  summarise(
    MaxFrequency = max(MutationFrequency, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(MaxFrequency) %>%
  pull(Pathway_Label)

pathway_actionable$Pathway_Label <- factor(
  pathway_actionable$Pathway_Label,
  levels = pathway_order
)

############################################################
# PLOT
############################################################

p_pathway_actionable <- ggplot(
  pathway_actionable,
  aes(
    x = Pathway_Label,
    y = MutationFrequency,
    fill = Cohort
  )
) +
  
  geom_col(
    position = position_dodge(width = 0.72),
    width = 0.62,
    colour = "black",
    linewidth = 0.25
  ) +
  
  coord_flip() +
  
  scale_fill_manual(
    values = palette_cohort
  ) +
  
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  
  theme_pub(base_size = 13) +
  
  theme(
    axis.title.x = element_text(
      size = 11
    ),
    axis.text.x = element_text(
      size = 10
    ),
    axis.text.y = element_text(
      size = 11,
      face = "bold"
    ),
    legend.title = element_blank(),
    legend.position = "top",
    legend.text = element_text(
      size = 10
    ),
    plot.title = element_text(
      size = 15,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 6)
    ),
    plot.subtitle = element_text(
      size = 10.5,
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    plot.margin = margin(
      15, 15, 15, 15
    )
  ) +
  
  labs(
    title = "Potential Therapeutic Associations by Pathway",
    subtitle = "Tumours with mutations in genes assigned to each therapeutic pathway",
    x = "Tumour frequency (%)",
    y = NULL
  )

############################################################
# SAVE
############################################################

ggsave(
  file.path(
    output_dir,
    "Fig_Pathways_with_Potential_Therapeutic_Associations.pdf"
  ),
  p_pathway_actionable,
  width = 8,
  height = 6,
  device = cairo_pdf
)

############################################################
# ✅ END OF CLINICAL TARGET VALIDATION
############################################################



















































































































































































































































































































































































































































































































































































































































































