#Paquetes necesarios para analisis de calidad
BiocManager::install("sangerseqR")
library(sangerseqR)
packageVersion("sangerseqR")



BiocManager::install("sangeranalyseR", ask = FALSE)
BiocManager::install("sangeranalyseR")
library(sangeranalyseR)



BiocManager::install(version='devel')
install.packages("devtools")
BiocManager::install("sangeranalyseR")
library(sangeranalyseR)

