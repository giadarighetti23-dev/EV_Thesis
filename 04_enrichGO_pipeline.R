# Imposta una working dir sicura (adatta se necessario)
if (dir.exists("C:/EV_Thesis")) setwd("C:/EV_Thesis")

suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot)
  library(DOSE); library(dplyr); library(readr); library(AnnotationDbi); library(tibble)
})

# Crea cartelle output
out_base <- "C:/EV_Thesis/results/enrichment_GO"
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

# Scrittura CSV robusta (forza char per evitare fattori)
.write_csv_safe <- function(df, path) {
  df <- df %>% mutate(across(everything(), as.character))
  readr::write_csv(df, path)
}

# ---- Funzione principale --------------------------------
run_enrichGO <- function(
    gene_ids,
    id_type        = c("ENTREZID","SYMBOL"),
    ont            = c("BP","CC","MF","ALL"),
    universe_ids   = NULL,                # background: TUTTI i quantificabili
    out_prefix     = "EV_GO",
    out_dir        = out_base,
    show_n         = 20,
    p_cutoff       = 0.05,
    q_cutoff       = 0.20
){
  id_type <- match.arg(id_type)
  ont     <- match.arg(ont)
  
  # --- 1) Conversione ID a ENTREZID, se necessario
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
  
  # --- 2) Arricchimento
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
  
  # --- 3) Esportazione risultati
  res <- as.data.frame(ego)
  .write_csv_safe(res, file.path(out_dir, paste0(out_prefix, "_", ont, "_table.csv")))
  
  # --- 4) Grafici (warning silenziati SOLO in creazione oggetti)
  if (!is.null(ego) && nrow(res) > 0) {
    # barplot
    suppressWarnings({ p_bar <- barplot(ego, showCategory = show_n) })
    png(file.path(out_dir, paste0(out_prefix, "_", ont, "_barplot.png")), width = 1600, height = 1000, res = 150)
    print(p_bar); dev.off()
    
    # dotplot
    suppressWarnings({ p_dot <- dotplot(ego, showCategory = show_n) })
    png(file.path(out_dir, paste0(out_prefix, "_", ont, "_dotplot.png")), width = 1600, height = 1000, res = 150)
    print(p_dot); dev.off()
    
    # cnetplot sui top terms (se disponibile)
    suppressWarnings({ p_cnet <- cnetplot(ego, showCategory = min(show_n, 10)) })
    png(file.path(out_dir, paste0(out_prefix, "_", ont, "_cnetplot.png")), width = 2000, height = 1400, res = 150)
    print(p_cnet); dev.off()
  }
  
  invisible(ego)
}

cat("OK: funzione run_enrichGO definita e pronta.\n")