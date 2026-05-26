ST1_11_contigs <- SangerContig(ABIF_Directory = "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_11/",
                                      REGEX_SuffixForward = "fw.ab1$",
                                      REGEX_SuffixReverse = "rev.ab1$",
                               contigName = "ST1_11_E14_Ae14-15")

ST1_11_contigs@objectResults@readResultTable
list.files("/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_11/")

writeFasta(ST1_11_contigs)
# ver picos y calidad
launchAppSA(ST1_11_contigs)
#ver que archivos encontro
names(ST1_11_aligned_contigs)

generateReport(my_aligned_contigs)

quali