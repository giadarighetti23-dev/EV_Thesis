## 00_setup_environment.R
## Scopo: preparare ambiente e cartelle per EV_Thesis

## Imposta WD sul progetto (assumi di eseguire da C:/EV_Thesis)
if (!grepl("EV_Thesis$", getwd())) {
  setwd("C:/EV_Thesis")
}

## Crea cartelle
dir.create("scripts", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
dir.create("reports", showWarnings = FALSE)
dir.create(file.path("results", "enrichment_GO"), showWarnings = FALSE)
dir.create("data", showWarnings = FALSE)
dir.create(file.path("data", "raw"), showWarnings = FALSE)
dir.create(file.path("data", "processed"), showWarnings = FALSE)

## Pacchetti
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
pkgs <- c("rpx","data.table","dplyr","stringr","readr","janitor",
          "limma","org.Hs.eg.db","AnnotationDbi")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)

suppressPackageStartupMessages({
  library(rpx); library(data.table); library(dplyr); library(stringr); library(readr)
  library(janitor); library(limma); library(org.Hs.eg.db); library(AnnotationDbi)
})

## Session info (append)
sink(file.path("reports", "00_session_info.txt"), append = TRUE)
cat("\n--- Re-run at: ", as.character(Sys.time()), " ---\n", sep="")
print(sessionInfo())
sink()

message("Setup completato. WD: ", getwd())