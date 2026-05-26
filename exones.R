#scrip para analisis de secuencias Gen VGSC y otras muestras

#variables
base_exones <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_14_15/" #este comodín es reutilizable, ya que solo puedo cambiar el origen del archivo y despues el resto son comandos sencillos

#realizar alineamientos para el exon 14_15
alineam_E14_15 <- SangerAlignment(ABIF_Directory = base_exones,
                                  processMethod = "REGEX",
                                  REGEX_SuffixForward = "fw.ab1",
                                  REGEX_SuffixReverse = "rev.ab1") 
AlinE14_15 <- updateQualityParam(alineam_E14_15,
                                         TrimmingMethod       = "M2",
                                         M1TrimmingCutoff     = NULL,
                                         M2CutoffQualityScore = 40,
                                         M2SlidingWindowSize  = 10)

#Comentario: bueno acá (comando de arriba) basicamente me esta dando error porque yo las secuencias fw y rev los tengo en carpetas separadas otra vez, entonces lo que tengo que hacer es poner las secuencias todas en una sola carpeta por ejemplo en la carpeta ST1_11, todas las secuencias de la muestra 11 del exón para que me pueda alinear, porque lo que esta pasando es que no me está alineando porque estan en carpetas diferentes, y ahora lo voy a corregir

#Explorar los datos alineados con Shiny
launchApp(alineam_E14_15)
launchApp(AlinE14_15)

#exportar las secuencias en formato FASTA
writeFasta(alineam_E14_15, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_14_15/")

#Generar un reporte interactivo para compartir en RMarkdow
generateReport(alineam_E14_15)

######################*EXON 17_18*#####################################################################################

#variables
base_exones17 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_17_18/" 

#realizar alineamientos para el exon 17_18
alineam_E17_18 <- SangerAlignment(ABIF_Directory = base_exones17,
                                  processMethod = "REGEX",
                                  REGEX_SuffixForward = "fw.ab1",
                                  REGEX_SuffixReverse = "rev.ab1") 

#Explorar los datos alineados con Shiny
launchApp(alineam_E17_18)

#exportar las secuencias en formato FASTA
writeFasta(alineam_E17_18, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_17_18/")

#Generar un reporte interactivo para compartir en RMarkdow
generateReport(alineam_E17_18)
generateReport(alineam_E17_18, includeSangerRead = FALSE)

#todos estos comandos es para ver porque no me estaba generando el reporte
summary(alineam_E17_18)
sapply(alineam_E17_18@reads, length)
class(alineam_E17_18)
slotNames(alineam_E17_18)
names(alineam_E17_18@contigs)
names(alineam_E17_18@contigList)
alineam_E17_18@contigList[[1]]
sapply(alineam_E17_18@contigList[[1]]@reads, nchar)
alineam_E17_18@contigsConsensus

#______________________________exón 25_____________________________________##
#variables
exon25 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/"

#realizar alineamientos para el exon 17_18
alineam_E25 <- SangerAlignment(ABIF_Directory = exon25,
                                  processMethod = "REGEX",
                                  REGEX_SuffixForward = "fw.ab1",
                                  REGEX_SuffixReverse = "rev.ab1") 

#Explorar los datos alineados con Shiny
launchApp(alineam_E25)

#exportar las secuencias en formato FASTA
writeFasta(alineam_E25, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/")

#Generar un reporte interactivo para compartir en RMarkdow
generateReport(alineam_E25)

#_______________________________________EXON 26 _____________________________________________#
#variables
exon26 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/" 

#realizar alineamientos para el exon 17_18
alineam_E26 <- SangerAlignment(ABIF_Directory = exon26,
                               processMethod = "REGEX",
                               REGEX_SuffixForward = "fw.ab1",
                               REGEX_SuffixReverse = "rev.ab1") 

#Explorar los datos alineados con Shiny
launchApp(alineam_E26)

#exportar las secuencias en formato FASTA
writeFasta(alineam_E26, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/")

#Generar un reporte interactivo para compartir en RMarkdow
generateReport(alineam_E26)

#_______________________________________EXON 30_31 _____________________________________________#
#variables
exon30 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/" 

#realizar alineamientos para el exon 17_18
alineam_E30 <- SangerAlignment(ABIF_Directory = exon30,
                               processMethod = "REGEX",
                               REGEX_SuffixForward = "fw.ab1",
                               REGEX_SuffixReverse = "rev.ab1") 

#Explorar los datos alineados con Shiny
launchApp(alineam_E30)

#exportar las secuencias en formato FASTA
writeFasta(alineam_E30, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/")

#Generar un reporte interactivo para compartir en RMarkdow
generateReport(alineam_E30)

#_______________________________________EXON 37_38 _____________________________________________#
#variables
exon37 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/" 

#realizar alineamientos para el exon 17_18
alineam_E37 <- SangerAlignment(ABIF_Directory = exon37,
                               processMethod = "REGEX",
                               REGEX_SuffixForward = "fw.ab1",
                               REGEX_SuffixReverse = "rev.ab1") 

#Explorar los datos alineados con Shiny
launchApp(alineam_E37)

#exportar las secuencias en formato FASTA
writeFasta(alineam_E37, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/")

#Generar un reporte interactivo para compartir en RMarkdow
generateReport(alineam_E37)

#_______________________________________EXON 38.1 _____________________________________________#
#variables
exon38_1 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/" 

#realizar alineamientos para el exon 17_18
alineam_E38_1 <- SangerAlignment(ABIF_Directory = exon38_1,
                               processMethod = "REGEX",
                               REGEX_SuffixForward = "fw.ab1",
                               REGEX_SuffixReverse = "rev.ab1") 

#Explorar los datos alineados con Shiny
launchApp(alineam_E38_1)

#exportar las secuencias en formato FASTA
writeFasta(alineam_E38_1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/")

#Generar un reporte interactivo para compartir en RMarkdow
generateReport(alineam_E38_1)

#_______________________________________EXON 38.2 _____________________________________________#
#variables
exon38_2 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.2/" 

#realizar alineamientos para el exon 17_18
alineam_E38_2 <- SangerAlignment(ABIF_Directory = exon38_2,
                                 processMethod = "REGEX",
                                 REGEX_SuffixForward = "fw.ab1",
                                 REGEX_SuffixReverse = "rev.ab1") 

#Explorar los datos alineados con Shiny
launchApp(alineam_E38_2)

#exportar las secuencias en formato FASTA
writeFasta(alineam_E38_2, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38_2/")

#Generar un reporte interactivo para compartir en RMarkdow
generateReport(alineam_E38_2)
