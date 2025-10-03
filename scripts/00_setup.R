setwd("C:/EV_Thesis/")            # Imposta la cartella di lavoro
getwd()                           # Verifica cartella corrente
options(stringsAsFactors = FALSE) # Analisi pulite
options(timeout = max(900, getOption("timeout")))  # download pacchetti grandi
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager") # Gestore Bioconductor
}
library(BiocManager)
BiocManager::version()            # Deve stampare '3.20' su R 4.4.2
install.packages("pkgbuild")      # Per test Rtools
library(pkgbuild)
pkgbuild::has_build_tools(debug = TRUE)  # Deve dare TRUE
setwd("C:/EV_Thesis/")            # Imposta la cartella di lavoro
getwd()                           # Verifica cartella corrente
options(stringsAsFactors = FALSE) # Analisi pulite
options(timeout = max(900, getOption("timeout")))  # download pacchetti grandi
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager") # Gestore Bioconductor
}
library(BiocManager)
BiocManager::version()            # Deve stampare '3.20' su R 4.4.2
install.packages("pkgbuild")      # Per test Rtools
library(pkgbuild)
pkgbuild::has_build_tools(debug = TRUE)  # Deve dare TRUE
