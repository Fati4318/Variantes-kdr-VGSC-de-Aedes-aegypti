#______1) Definir el archivo o base de datos
ST1_11_fw <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_11/ST1_11_E14_Ae_14-15fw.ab1"
ST1_11_rev <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_11/ST1_11_E14_Ae_14-15rev.ab1"

base_exones <- "home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_11/"

#______2) Leer la lectura fw, acá también aplica el metodo de cortes "M1"

fwst1_11_e14 <- SangerRead(
  inputSource  = "ABIF", 
  readFeature  = "Forward Read", 
  readFileName = ST1_11_fw)

st1_11_e14fw <- new("SangerRead",
                   readFeature           = "Forward Read",
                   readFileName          = ST1_11_fw)

qualityBasePlot(st1_11_e14fw)
launchApp(st1_11_e14fw) #este comando solo funciona con Contigs y Alignment, no con sangerRead

fwst1_11_e14 #Hacer que me muestre las secuencias, el metodo de corte y el trimming cutoff

#-----3) leer la lectura rev OBS: acá no puedo poner ningun tipo de parametro con el metodo "M2", es una limitante, solo con contigs o Alignment
revst1_11_e14 <- SangerRead(
  inputSource  = "ABIF",
  readFeature  = "Reverse Read",
  readFileName = ST1_11_rev
)

revst1_11_e14

#------Visulaización de la lectura recortada
qualityBasePlot(fwst1_11_e14)
qualityBasePlot(revst1_11_e14)

contig <- SangerContig(
  inputSource         = "ABIF",
  processMethod       = "REGEX",
  ABIF_Directory      = base_exones,
  contigName          = "ST1_11",
  REGEX_SuffixForward = "_.*fw.ab1$",
  REGEX_SuffixReverse = "_.*rev.ab1$",
  TrimmingMethod      = "M1",
  M1TrimmingCutoff    = 0.0001)

launchApp(contig)

#-------muestra ST1_11-----------------#

base_exones <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_11"

ST1_11_14_contig <- SangerContig(inputSource           = "ABIF",
                                processMethod         = "REGEX",
                                ABIF_Directory        = base_exones,
                                contigName            = "ST1_11", #nombre del contig que quiero construir
                                REGEX_SuffixForward   = "_.*fw.ab1$", #Los simbolos (_.*) le dan la instruccion de que busquen archivos que inicien con ST1_11 que termine en fw o rev no importa que otra cosa tienen delante ya que el nombre es mas largo
                                REGEX_SuffixReverse   = "_.*rev.ab1$")

ST1_11_14_contig
launchApp(ST1_11_14_contig)

ST1_11_14_Contig1 <- updateQualityParam(ST1_11_14_contig, #Me quedo con el metodo M2
                                      TrimmingMethod       = "M2",
                                      M1TrimmingCutoff     = NULL,
                                      M2CutoffQualityScore = 50,
                                      M2SlidingWindowSize  = 5)
ST1_11_14_Contig1
launchApp(ST1_11_14_Contig1)

ST1_11_14_contig1 #ver los datos del contig y la scuencia del contig

ST1_11_14_contig@objectResults@readResultTable # ver los datos cargados

list.files(base_exones, pattern = "ab1") # ver los datos que fueron cargados

#######-----------Muestra ST1_12--------------------######

M12 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_12"

ST1_12_14_contig <- SangerContig(inputSource           = "ABIF", #Forma correcta de aplicar el metodo M2
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M12,
                                 contigName            = "ST1_12", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$",
                                 TrimmingMethod        = "M2",
                                 M1TrimmingCutoff     = NULL,
                                 M2CutoffQualityScore = 50,
                                 M2SlidingWindowSize  = 15)

ST1_12_14_contig
launchApp(ST1_12_14_contig)


#######---------------Muestra 13-----------------------########

M13 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_13"

ST1_13_14_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M13,
                                 contigName            = "ST1_13", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")

ST1_13_14_contig
launchApp(ST1_13_14_contig)

ST1_13_14_Contig <- updateQualityParam(ST1_13_14_contig, #Me quedo con el metodo M2
                                       TrimmingMethod       = "M2",
                                       M1TrimmingCutoff     = NULL,
                                       M2CutoffQualityScore = 40,
                                       M2SlidingWindowSize  = 10)

launchApp(ST1_13_14_Contig)
ST1_13_14_contig

#######---------------Muestra 14-----------------------########

M14 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_14"

ST1_14_14_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M14,
                                 contigName            = "ST1_14", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")
ST1_14_14_contig
launchApp(ST1_14_14_contig)

ST1_14_14_Contig1 <- updateQualityParam(ST1_14_14_contig, #Me quedo con el metodo M2
                                       TrimmingMethod       = "M2",
                                       M1TrimmingCutoff     = NULL,
                                       M2CutoffQualityScore = 40,
                                       M2SlidingWindowSize  = 10)

launchApp(ST1_14_14_Contig1)
readRDS("/tmp/RtmpAcA2ZE/SangerContig.Rda")
readRDS("/tmp/RtmpAcA2ZE/SangerContig.Rda")
ST1_14_14_Contig1
writeFasta(ST1_14_14_Contig1, outputDir = "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_14/Fasta")

#######---------------Muestra 15-----------------------########
M15 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_15"

ST1_15_14_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M15,
                                 contigName            = "ST1_15", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")
ST1_15_14_contig
launchApp(ST1_15_14_contig)

ST1_15_14_Contig1 <- updateQualityParam(ST1_15_14_contig, #Me quedo con el metodo M2
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40,
                                        M2SlidingWindowSize  = 10)

launchApp(ST1_15_14_Contig1)
readRDS("/tmp/RtmpAcA2ZE/SangerContig.Rda")
readRDS("/tmp/RtmpAcA2ZE/SangerContig.Rda")
ST1_15_14_Contig1
writeFasta(ST1_15_14_Contig1, outputDir = "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_14/Fasta")

#######---------------Muestra 16-----------------------########
M16 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_15"

ST1_16_14_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M16,
                                 contigName            = "ST1_15", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")
ST1_16_14_contig
launchApp(ST1_15_14_contig)

ST1_15_14_Contig1 <- updateQualityParam(ST1_15_14_contig, #Me quedo con el metodo M2
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40,
                                        M2SlidingWindowSize  = 10)

launchApp(ST1_15_14_Contig1)

readRDS("/tmp/RtmpAcA2ZE/SangerContig.Rda")
readRDS("/tmp/RtmpAcA2ZE/SangerContig.Rda")
ST1_15_14_Contig1
writeFasta(ST1_15_14_Contig1, outputDir = "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_14/Fasta")

#######---------------Muestra 17-----------------------########
M17 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_17"

ST1_17_14_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M17,
                                 contigName            = "ST1_17", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")
ST1_17_14_contig
launchApp(ST1_17_14_contig)

ST1_18_14_Contig1 <- updateQualityParam(ST1_17_14_contig, #Me quedo con el metodo M2
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40,
                                        M2SlidingWindowSize  = 10)

launchApp(ST1_15_14_Contig1)
readRDS("/tmp/RtmpAcA2ZE/SangerContig.Rda")
readRDS("/tmp/RtmpAcA2ZE/SangerContig.Rda")
ST1_15_14_Contig1
writeFasta(ST1_15_14_Contig1, outputDir = "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_14/Fasta")

#######---------------Muestra 18-----------------------########
M18 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_18"

ST1_18_14_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M18,
                                 contigName            = "ST1_18", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")
ST1_18_14_contig
launchApp(ST1_18_14_contig)

ST1_18_14_Contig1 <- updateQualityParam(ST1_18_14_contig, 
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40,
                                        M2SlidingWindowSize  = 10)
ST1_18_14_Contig1
ST1_18_14_Contig1@contigSeq #Me muestra la secuencia consenco final
ST1_18_14_Contig1@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_18_14_Contig1)

# OBS: me quedo con la secuencia formada para la muestra 18 que en su mayoría es del forward y debo corregir por ejemplo la cola 3 primas que genera ambiguedades con lo que se considero del reverse, arreglo manual

readRDS("/tmp/RtmpAcA2ZE/SangerContig.Rda") # esto es lo que me da la consola de Shiny cuando arreglo el reverse

writeFasta(ST1_18_14_Contig1, outputDir = "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_18/Fasta")

#######---------------Muestra 19-----------------------########
M19 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_19"

ST1_19_14_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M19,
                                 contigName            = "ST1_19", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")
ST1_19_14_contig
ST1_19_14_contig@objectResults #Me muestra tabla de resultados
ST1_19_14_contig@contigSeq
ST1_19_14_contig@alignment
ST1_19_14_contig@geneticCode #Muestra los codones formados de aa y stop

launchApp(ST1_19_14_contig)

ST1_19_14_Contig1 <- updateQualityParam(ST1_19_14_contig, 
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40,
                                        M2SlidingWindowSize  = 10)
ST1_19_14_Contig1
ST1_19_14_Contig1@contigSeq #Me muestra la secuencia consenco final
ST1_19_14_Contig1@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_19_14_Contig1)

# OBS: me quedo con la secuencia formada para la muestra 19 con el método "M2" al corregir el score me agrega esas bases buenas que quedaron por fuera tanto del forward como del reverse


writeFasta(ST1_18_14_Contig1, outputDir = "/home/fvazquez/Documentos/Resultados_secuencias/Exon_14_15/ST1_18/Fasta")