# ============================================================
# PLOS ONE - Hemorrhoids AMP-related genes analysis (GSE154650)
# Minimal reproducible pipeline skeleton
# Author: Xun Wang
# ============================================================

options(stringsAsFactors = FALSE)

# ---------------------------
# 0) Packages
# ---------------------------
pkg_cran <- c("tidyverse", "data.table", "matrixStats", "pROC", "glmnet")
pkg_bioc <- c("GEOquery", "limma", "edgeR", "clusterProfiler", "org.Hs.eg.db")

install_if_missing <- function(pkgs, repo = "CRAN") {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      install.packages(p, repos = "https://cloud.r-project.org")
    }
  }
}

install_bioc_if_missing <- function(pkgs) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      BiocManager::install(p, ask = FALSE, update = FALSE)
    }
  }
}

install_if_missing(pkg_cran)
install_bioc_if_missing(pkg_bioc)

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(GEOquery)
  library(limma)
  library(edgeR)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(glmnet)
  library(pROC)
})

# ---------------------------
# 1) User parameters
# ---------------------------
GSE_ID <- "GSE154650"

# Define phenotype labels (edit if needed after inspecting pData)
GROUP_COL_CANDIDATES <- c("group", "disease", "condition", "source_name_ch1", "characteristics_ch1")
CASE_KEYWORDS <- c("hemorrhoid", "haemorrhoid")
CTRL_KEYWORDS <- c("anoderm", "control", "normal")

AMP_GENE_LIST <- c(
  "DEFA5","DEFA6","DEFB1","DEFB4A","DEFB4B","CAMP","REG3A","REG3G",
  "LYZ","S100A7","S100A8","S100A9","SLPI","PI3","LCN2","BPIFB1",
  "TLR2","NOD2"
)

OUTDIR <- "outputs"
dir.create(OUTDIR, showWarnings = FALSE)

# ---------------------------
# 2) Download / load GEO
# ---------------------------
message("Downloading GEO: ", GSE_ID)
gset_list <- GEOquery::getGEO(GSE_ID, GSEMatrix = TRUE, getGPL = FALSE)
if (length(gset_list) > 1) {
  message("Multiple platforms detected. Using the first GSEMatrix object by default.")
}
gset <- gset_list[[1]]

expr <- exprs(gset)
pd   <- pData(gset)

# Save metadata for inspection
write.csv(pd, file = file.path(OUTDIR, paste0(GSE_ID, "_phenoData.csv")), row.names = FALSE)
write.csv(data.frame(probe_id = rownames(expr)), file = file.path(OUTDIR, paste0(GSE_ID, "_feature_ids.csv")), row.names = FALSE)

message("Expression matrix: ", nrow(expr), " features x ", ncol(expr), " samples")
message("Phenotype data saved to outputs/ for manual checking if needed.")

# ---------------------------
# 3) Infer group labels (heuristic)
# ---------------------------
infer_group <- function(pd) {
  pd_text <- pd %>%
    mutate(.row = row_number()) %>%
    pivot_longer(cols = everything(), names_to = "field", values_to = "value") %>%
    mutate(value = as.character(value)) %>%
    filter(!is.na(value)) %>%
    mutate(value_lc = tolower(value))
  
  # score per sample
  scores <- pd_text %>%
    group_by(.row) %>%
    summarise(
      case_score = sum(str_detect(value_lc, paste(CASE_KEYWORDS, collapse="|"))),
      ctrl_score = sum(str_detect(value_lc, paste(CTRL_KEYWORDS, collapse="|"))),
      .groups = "drop"
    )
  
  grp <- rep(NA_character_, nrow(pd))
  grp[scores$case_score > scores$ctrl_score] <- "Hemorrhoid"
  grp[scores$ctrl_score > scores$case_score] <- "Control"
  
  # If still NA, set to "Unknown"
  grp[is.na(grp)] <- "Unknown"
  return(grp)
}

group <- infer_group(pd)
table(group)

# Save inferred groups
pd_out <- pd %>% mutate(inferred_group = group)
write.csv(pd_out, file = file.path(OUTDIR, paste0(GSE_ID, "_pheno_with_group.csv")), row.names = FALSE)

if (any(group == "Unknown")) {
  message("WARNING: Some samples could not be confidently labeled (Unknown). ",
          "Please open outputs/", GSE_ID, "_pheno_with_group.csv and adjust group labels manually if needed.")
}

# Keep only labeled case/control
keep <- group %in% c("Hemorrhoid", "Control")
expr2 <- expr[, keep, drop = FALSE]
group2 <- factor(group[keep], levels = c("Control","Hemorrhoid"))

message("Using ", sum(keep), " samples (Control vs Hemorrhoid) for downstream analysis.")

# ---------------------------
# 4) Differential expression (limma) - works for log2 normalized arrays
# ---------------------------
design <- model.matrix(~ 0 + group2)
colnames(design) <- levels(group2)

fit <- lmFit(expr2, design)
contrast <- makeContrasts(Hemorrhoid_vs_Control = Hemorrhoid - Control, levels = design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2)

deg <- topTable(fit2, number = Inf, adjust.method = "BH") %>%
  rownames_to_column("feature_id")

write.csv(deg, file = file.path(OUTDIR, "DEG_limma_all.csv"), row.names = FALSE)

# ---------------------------
# 5) Map to gene symbols (best-effort)
# Note: If platform annotation is missing, user may need to provide mapping.
# ---------------------------
# Try to use featureData if available
fdat <- tryCatch(fData(gset), error = function(e) NULL)

deg_mapped <- deg
if (!is.null(fdat)) {
  # look for common gene symbol columns
  sym_cols <- intersect(colnames(fdat), c("Gene Symbol", "GENE_SYMBOL", "Symbol", "gene_assignment", "gene_symbol"))
  if (length(sym_cols) > 0) {
    sym_col <- sym_cols[1]
    map_df <- fdat %>%
      as.data.frame() %>%
      rownames_to_column("feature_id") %>%
      transmute(feature_id = feature_id, gene_symbol = as.character(.data[[sym_col]]))
    deg_mapped <- deg %>% left_join(map_df, by = "feature_id")
  }
}

write.csv(deg_mapped, file = file.path(OUTDIR, "DEG_limma_with_symbol.csv"), row.names = FALSE)

# ---------------------------
# 6) AMP-centered filtering + simple ML (illustrative)
# ---------------------------
# If gene_symbol exists, filter; otherwise user can provide a list of probes
if ("gene_symbol" %in% colnames(deg_mapped)) {
  amp_deg <- deg_mapped %>% filter(gene_symbol %in% AMP_GENE_LIST)
  write.csv(amp_deg, file = file.path(OUTDIR, "AMP_related_DEG.csv"), row.names = FALSE)
}

# Build a small feature matrix using AMP genes (if available)
if ("gene_symbol" %in% colnames(deg_mapped)) {
  amp_features <- deg_mapped %>%
    filter(gene_symbol %in% AMP_GENE_LIST) %>%
    distinct(gene_symbol, .keep_all = TRUE)
  
  if (nrow(amp_features) >= 2) {
    # create gene-level matrix by selecting features that map to gene symbols
    feat_ids <- amp_features$feature_id
    X <- t(expr2[feat_ids, , drop = FALSE])  # samples x features
    colnames(X) <- amp_features$gene_symbol
    y <- ifelse(group2 == "Hemorrhoid", 1, 0)
    
    # LASSO logistic regression
    set.seed(123)
    cvfit <- cv.glmnet(X, y, family = "binomial", alpha = 1)
    coef_df <- as.matrix(coef(cvfit, s = "lambda.min")) %>%
      as.data.frame() %>%
      rownames_to_column("feature") %>%
      rename(coef = 2) %>%
      filter(coef != 0)
    
    write.csv(coef_df, file = file.path(OUTDIR, "LASSO_selected_features.csv"), row.names = FALSE)
    
    # ROC using LASSO model prediction
    pred <- as.numeric(predict(cvfit, newx = X, s = "lambda.min", type = "response"))
    roc_obj <- roc(y, pred, quiet = TRUE)
    auc_val <- as.numeric(auc(roc_obj))
    writeLines(paste0("AUC (internal, LASSO): ", round(auc_val, 3)),
               con = file.path(OUTDIR, "ROC_AUC_internal.txt"))
  }
}

# ---------------------------
# 7) GSEA / enrichment (placeholder for ranked-list strategy)
# ---------------------------
# For enrichment, we need Entrez IDs; if gene symbols exist, map them.
if ("gene_symbol" %in% colnames(deg_mapped)) {
  rank_df <- deg_mapped %>%
    filter(!is.na(gene_symbol), gene_symbol != "") %>%
    group_by(gene_symbol) %>%
    summarise(logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(logFC))
  
  entrez <- bitr(rank_df$gene_symbol, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  rank_df2 <- rank_df %>% inner_join(entrez, by = c("gene_symbol" = "SYMBOL")) %>%
    distinct(ENTREZID, .keep_all = TRUE)
  
  geneList <- rank_df2$logFC
  names(geneList) <- rank_df2$ENTREZID
  geneList <- sort(geneList, decreasing = TRUE)
  
  # Example: KEGG GSEA (may require internet; if fails, user can run later)
  gsea_res <- tryCatch({
    gseKEGG(geneList = geneList, organism = "hsa", pAdjustMethod = "BH", verbose = FALSE)
  }, error = function(e) NULL)
  
  if (!is.null(gsea_res)) {
    write.csv(as.data.frame(gsea_res), file = file.path(OUTDIR, "GSEA_KEGG_results.csv"), row.names = FALSE)
  } else {
    writeLines("GSEA_KEGG failed (likely due to KEGG access). You may rerun later or use local gene sets.",
               con = file.path(OUTDIR, "GSEA_note.txt"))
  }
}

# ---------------------------
# 8) CIBERSORT note (cannot bundle LM22 here)
# ---------------------------
writeLines(
  c(
    "CIBERSORT analysis was performed following the original authors' instructions.",
    "Due to license/terms, the LM22 signature matrix is not redistributed in this repository.",
    "Users can obtain CIBERSORT R script and LM22 from the official source and run it on the expression matrix.",
    "This repository provides the overall pipeline and supporting scripts for reproducibility."
  ),
  con = file.path(OUTDIR, "CIBERSORT_note.txt")
)

message("Done. Outputs written to: ", OUTDIR)
