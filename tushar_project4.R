
setwd("C:\\Users\\alaxm\\OneDrive\\Desktop\\M.Tech\\COMPUTER PROGRAMING\\project\\prj 4\\4")

# 2) Extract the downloaded archive 
untar("tcga_data.tar.gz")


# 3) Read sample metadata and select tumor + normal samples

# referral sheet from GDC portal
meta <- read.delim("gdc_sample_sheet.tsv", stringsAsFactors = FALSE)

# Kept samples with only lung adenocarcinoma primary tumor and solid tissue normal
keep_sample_types <- c("Primary Tumor", "Solid Tissue Normal")
meta_subset <- meta[meta$Sample.Type %in% keep_sample_types, ]
meta_subset$FolderName <- meta_subset$File.ID

# Restrict to the STAR augmented gene count files (RNA-seq)
is_star_rna <- grepl("rna_seq\\.augmented_star_gene_counts\\.tsv$", 
                     meta_subset$File.Name)
meta_rna <- meta_subset[is_star_rna, ]


# 4) Function to obtain TPM for a given gene from one sample folder

get_tpm_for_gene <- function(folder_path, gene_symbol = "NKX2-1") {
  
  # STAR gene count file inside the folder
  target_file <- list.files(
    folder_path,
    pattern = "rna_seq\\.augmented_star_gene_counts\\.tsv$",
    full.names = TRUE
  )
  if (length(target_file) == 0L) {
    return(NA_real_)
  }
  
  # Read all lines and finding header with "gene_id" 
  raw_txt <- readLines(target_file[1])
  header_pos <- grep("^gene_id", raw_txt)[1]
  if (is.na(header_pos)) {
    return(NA_real_)
  }
  
  # Header fields, data row splitting and making them equal to length
  header_vec <- strsplit(raw_txt[header_pos], "\t", fixed = TRUE)[[1]]
  data_txt <- raw_txt[(header_pos + 1):length(raw_txt)]
  data_split <- strsplit(data_txt, "\t", fixed = TRUE)
  max_cols <- max(lengths(data_split))
  
  data_mat <- t(
    vapply(
      data_split,
      FUN = function(z) c(z, rep(NA_character_, max_cols - length(z))),
      FUN.VALUE = character(max_cols)
    )
  )
  
  # Data Frame building
  dat <- as.data.frame(data_mat, stringsAsFactors = FALSE)
  colnames(dat) <- header_vec
  
  # "gene_name" column = gene symbol
  if (!("gene_name" %in% names(dat))) {
    return(NA_real_)
  }
  
  # Take the row corresponding to the requested gene
  gene_row <- dat[dat$gene_name == gene_symbol, , drop = FALSE]
  
  # If gene is not present, return NA
  if (nrow(gene_row) == 0L) {
    return(NA_real_)
  }
  
  # TPM value is stored under "tpm_unstranded"
  tpm_val <- suppressWarnings(as.numeric(gene_row$tpm_unstranded[1]))
  return(tpm_val)
}


# 5) Apply the function for NKX2-1 across all samples

meta_rna$NKX2_1_TPM <- sapply(
  meta_rna$FolderName,
  function(f) get_tpm_for_gene(f, gene_symbol = "NKX2-1")
)

# Removal samples where TPM could not be computed and Transform TPM to log2(TPM + 1)
meta_clean <- meta_rna[!is.na(meta_rna$NKX2_1_TPM), ]
meta_clean$NKX2_1_log2_TPM <- log2(meta_clean$NKX2_1_TPM + 1)


# 6) boxplot comparision between tumor vs normal

boxplot(
  NKX2_1_log2_TPM ~ Sample.Type,
  data = meta_clean,
  main = "TCGA-LUAD: NKX2-1 expression",
  xlab = "Sample type",
  ylab = "log2(TPM + 1)",
  col  = c("red", "orange")
)


