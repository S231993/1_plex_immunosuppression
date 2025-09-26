# === P0-plex crRNA design (Mouse_XJ; 1-plex) ===
# (Xu Lung Met project) Mouse_XJ targets immunosuppression genes
# 1-plex Golden Gate assembly map:https://benchling.com/s/seq-HVNlBVLQYCXu6WRXm0oR?m=slm-1qVaNdLR7Ezx40DpeMFr


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(purrr)
})

# -------------------------
# Input paths 
# -------------------------
in_top4 <- "/Users/xujiang/Desktop/Zhang\ siyuan\ lab\ lata/20250917_twist_oligo/immunsuppression_top4_guides_per_gene.csv"
in_nt <- "/Users/xujiang/Desktop/Zhang\ siyuan\ lab\ lata/20250917_twist_oligo/NT.csv"

# -------------------------
# Output directory 
# -------------------------
out_dir <- "/Users/xujiang/Desktop/Zhang\ siyuan\ lab\ lata/20250917_twist_oligo/1_plex_immunosuppression"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

out_top_with_NT <- file.path(out_dir, "top_with_NT_P0.csv")
out_twist_p0    <- file.path(out_dir, "Oligo_for_twist_P0.csv")

# -------------------------
# Handles for P0
# -------------------------
p0_5p <- "CGGAGGATAACCAGACTTCCCGTCTCGAAAC" # PCR_handle_25
p0_3p <- "CAAGAGAGACGAGAGTGCCACTTGCTACTCG" # PCR_handle_26

# -------------------------
# Helpers
# -------------------------
clean_seq <- function(x){
  x %>%
    toupper() %>%
    str_replace_all("\\s+", "") %>%           # remove whitespace
    chartr("U", "T", .) %>%                   # replace U with T
    str_replace_all("[^ACGTN]", "")           # keep only valid DNA bases
}

# Normalize to (Gene_Symbol, Guide.Sequence)
normalize_guides <- function(df, df_name = "input"){
  gene_col <- intersect(c("Gene_Symbol","Gene","symbol","QueryID"), colnames(df))
  if(length(gene_col) == 0){
    warning(sprintf("[%s] No gene name column detected, using 'Unknown'.", df_name))
    df$Gene_Symbol <- "Unknown"
  } else {
    df$Gene_Symbol <- df[[gene_col[1]]]
  }
  gseq_col <- intersect(c("Guide.Sequence","Sequence","guide","sgRNA","sgRNA.Sequence"), colnames(df))
  if(length(gseq_col) == 0){
    stop(sprintf("[%s] No guide sequence column found (expected: Guide.Sequence/Sequence etc.).", df_name), call. = FALSE)
  } else {
    df$Guide.Sequence <- df[[gseq_col[1]]]
  }
  df %>%
    transmute(
      Gene_Symbol    = as.character(Gene_Symbol),
      Guide.Sequence = clean_seq(as.character(Guide.Sequence))
    )
}

# Only generate P0 names and sequences
add_p0_names <- function(df){
  df %>%
    group_by(Gene_Symbol) %>%
    mutate(Guide_Number = str_pad(row_number(), width = 2, pad = "0")) %>%
    ungroup() %>%
    mutate(
      p0_name  = paste0(Gene_Symbol, "_", Guide_Number, "_p0"),
      p0_oligo = paste0(p0_5p, Guide.Sequence, p0_3p)
    )
}

# -------------------------
# Load input
# -------------------------
top4_immunosuppression_genes <- read_csv(in_top4, show_col_types = FALSE)
NT              <- read_csv(in_nt,   show_col_types = FALSE)

top4_std <- normalize_guides(top4_immunosuppression_genes, "top4_immunosuppression_genes")
nt_std   <- normalize_guides(NT,               "NT (loaded-as-is)")

# Merge with NT
top_with_NT <- bind_rows(top4_std, nt_std) %>%
  add_p0_names()

# Light QC (does not block output)
bad <- top_with_NT %>% mutate(len = nchar(Guide.Sequence)) %>%
  filter(is.na(Guide.Sequence) | len == 0)
if(nrow(bad) > 0){
  warning(sprintf("Found %d empty/invalid guides; still writing output.", nrow(bad)))
}

# Save full table with P0 oligos
write_csv(top_with_NT, out_top_with_NT)

# Prepare Twist ordering file (only P0; two columns: name, sequence)
ordering_p0 <- top_with_NT %>%
  transmute(
    name     = p0_name,
    sequence = p0_oligo
  ) %>%
  distinct(name, sequence)

out_twist_p0_immunosuppression <- file.path(
  out_dir, "Oligo_for_twist_P0_immunosuppression.csv"
)
ordering_p0_immunosuppression <- ordering_p0

write_csv(ordering_p0_immunosuppression, out_twist_p0_immunosuppression)