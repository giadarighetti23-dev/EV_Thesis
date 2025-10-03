# Imposta directory di lavoro
setwd("C:/EV_Thesis/")

# Opzioni per installazioni robuste
options(pkgType = "source")
options(timeout = max(1800, getOption("timeout")))

# Crea cartella logs se non esiste
dir.create("logs", showWarnings = FALSE)

# Crea file di log
logfile <- file.path("logs", paste0("install_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))

# Inizia a scrivere nel log (split = TRUE scrive anche in console)
sink(logfile, split = TRUE)

message("== Inizio installazioni: ", Sys.time())
message("Working dir: ", getwd())

# Installa BiocManager se manca
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
library(BiocManager)

# Pacchetti da installare
base_pkgs <- c("AnnotationDbi", "GO.db", "GenomeInfoDbData", "GenomeInfoDb")
bioc_pkgs <- c("clusterProfiler", "org.Hs.eg.db", "enrichplot", "DOSE")
cran_pkgs <- c("readr", "dplyr", "tibble", "ggplot2")

# Funzione di installazione sicura
safe_install <- function(pkgs, bioc = FALSE) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      message(">> Installing: ", p)
      if (bioc) {
        BiocManager::install(p, type = "source", update = TRUE, ask = FALSE)
      } else {
        install.packages(p, type = "source", dependencies = TRUE)
      }
    } else {
      message(">> OK già presente: ", p)
    }
  }
}

# Esegui installazioni
safe_install(base_pkgs, bioc = TRUE)
safe_install(bioc_pkgs, bioc = TRUE)
safe_install(cran_pkgs, bioc = FALSE)

message("== Fine installazioni: ", Sys.time())
sink()