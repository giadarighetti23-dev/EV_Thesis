## 04_enrichGO_demo.R
## Scopo: pipeline dimostrativa per arricchimento GO coerente con firma endoteliale/angiogenica
## Etichetta: set illustrativo (non estratto dal dataset PXD052938)

# --- Setup --------------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
for (p in c("clusterProfiler","org.Hs.eg.db","enrichplot")) {
  if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p, update=FALSE, ask=FALSE)
}
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

# Cartelle output
proj_dir <- "C:/EV_Thesis"
out_dir  <- file.path(proj_dir, "results", "enrichment_GO")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
date_tag <- format(Sys.Date(), "%Y%m%d")

# --- Set dimostrativo coerente con “firma endoteliale/angiogenica” ------------
sig_genes <- c(
  "VEGFA","FLT1","KDR",     # modulo VEGF
  "FGF2","ENG","NOS3",      # fattori/enzimi endoteliali
  "PECAM1","CDH5","ICAM1",  # adesione/giunzioni endoteliali
  "VWF","MMP2","MMP9"       # vascolare/ECM
)

# Universo: geni umani noti
universe_ids <- keys(org.Hs.eg.db, keytype="SYMBOL")

# --- Arricchimento GO (BP) ----------------------------------------------------
ego_bp <- enrichGO(
  gene          = sig_genes,
  universe      = universe_ids,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

# Salva tabella
out_csv <- file.path(out_dir, paste0(date_tag, "_demo_GO_BP.csv"))
write.csv(as.data.frame(ego_bp), out_csv, row.names=FALSE)

# --- Plot ---------------------------------------------------------------------
png(file.path(out_dir, paste0(date_tag, "_demo_GO_BP_barplot.png")), width=1200, height=900, res=150)
barplot(ego_bp, showCategory=10, title="GO BP (demo) - angiogenesis/endothelium")
dev.off()

png(file.path(out_dir, paste0(date_tag, "_demo_GO_BP_dotplot.png")), width=1200, height=900, res=150)
dotplot(ego_bp, showCategory=10, title="GO BP (demo) - angiogenesis/endothelium")
dev.off()

if (!is.null(ego_bp) && nrow(as.data.frame(ego_bp)) > 1) {
  ego_bp <- pairwise_termsim(ego_bp)
  png(file.path(out_dir, paste0(date_tag, "_demo_GO_BP_emapplot.png")), width=1400, height=1000, res=150)
  emapplot(ego_bp, showCategory=10)
  dev.off()
}

message("Fatto. Output in: ", out_dir)