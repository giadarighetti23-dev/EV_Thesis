if (dir.exists("C:/EV_Thesis")) setwd("C:/EV_Thesis")

suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot)
  library(DOSE); library(dplyr); library(readr); library(AnnotationDbi); library(tibble)
})

out_base <- "C:/EV_Thesis/results/enrichment_GO"
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

.write_csv_safe <- function(df, path) {
  df <- df %>% mutate(across(everything(), as.character))
  readr::write_csv(df, path)
}

run_enrichGO <- function(
    gene_ids,
    id_type        = c("ENTREZID","SYMBOL"),
    ont            = c("BP","CC","MF","ALL"),
    universe_ids   = NULL,
    out_prefix     = "EV_GO",
    out_dir        = out_base,
    show_n         = 20,
    p_cutoff       = 0.05,
    q_cutoff       = 0.20
){
  id_type <- match.arg(id_type)
  ont     <- match.arg(ont)
  
  if (id_type == "SYMBOL") {
    map <- bitr(gene_ids, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    gene_ids <- unique(map$ENTREZID)
  }
  
  if (!is.null(universe_ids)) {
    if (!all(grepl("^[0-9]+$", universe_ids))) {
      u_map <- bitr(universe_ids, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
      universe_ids <- unique(u_map$ENTREZID)
    }
  }
  
  ego <- enrichGO(
    gene          = gene_ids,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = p_cutoff,
    qvalueCutoff  = q_cutoff,
    universe      = universe_ids,
    readable      = TRUE
  )
  
  res <- as.data.frame(ego)
  .write_csv_safe(res, file.path(out_dir, paste0(out_prefix, "_", ont, "_table.csv")))
  
  if (!is.null(ego) && nrow(res) > 0) {
    suppressWarnings({ p_bar  <- barplot(ego, showCategory = show_n) })
    png(file.path(out_dir, paste0(out_prefix, "_", ont, "_barplot.png")), width = 1600, height = 1000, res = 150)
    print(p_bar); dev.off()
    
    suppressWarnings({ p_dot  <- dotplot(ego, showCategory = show_n) })
    png(file.path(out_dir, paste0(out_prefix, "_", ont, "_dotplot.png")), width = 1600, height = 1000, res = 150)
    print(p_dot); dev.off()
    
    suppressWarnings({ p_cnet <- cnetplot(ego, showCategory = min(show_n, 10)) })
    png(file.path(out_dir, paste0(out_prefix, "_", ont, "_cnetplot.png")), width = 2000, height = 1400, res = 150)
    print(p_cnet); dev.off()
  }
  
  invisible(ego)
}

cat("OK: funzione run_enrichGO definita e pronta.\n")