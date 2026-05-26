###__________________EXON 25________________________########

#######---------------Muestra 12-----------------------########

M12_25 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_12"

ST1_12_25_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M12_25,
                                 contigName            = "ST1_12", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$",
                                 M1TrimmingCutoff    = 0.001)
ST1_12_25_contig
ST1_12_25_contig@contigSeq #Me muestra la secuencia consenco final
ST1_12_25_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_12_25_contig) # Con M1 no tengo la secuencia bien ordenada, no me incluyo muchos del fw que necesito corregir.


ST1_12_25_Contig1 <- updateQualityParam(ST1_12_25_contig, #Me quedo con el metodo M2
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 50, # Acá hubo modificaciones, fw en 50 con ventana de 10 y rev con 45 con ventana de 5
                                        M2SlidingWindowSize  = 10)

readRDS("/tmp/RtmpsmdL6g/SangerContig.Rda")
readRDS("/tmp/RtmpOBD3HB/SangerContig.Rda") # Esta corrección medio que da mejores resultados, había sido una vez que haces todos los cambios en M2 tenes que darle recalcular desde la consola principal que te muestra Shiny
ST1_12_25_Contig2 <- readRDS("/tmp/RtmpOBD3HB/SangerContig.Rda") #logre corregir mas o menos así, aunque tengo algunas secuencias ambiguas y quedo con 382b, no se si valga la pena esto
ST1_12_25_Contig2
ST1_12_25_Contig2@alignment

launchApp(ST1_12_25_Contig1) # Toca trabajar manual con este para poder tener un consenso o dejar el metodo M1 para poder tener la secuencia, es una poronga el rev

writeFasta(ST1_12_25_Contig2, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_12/Fasta")

#######---------------Muestra 13-----------------------########

M13_25 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_13"

ST1_13_25_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M13_25,
                                 contigName            = "ST1_13", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$",
                                 M1TrimmingCutoff    = 0.001)
ST1_13_25_contig
ST1_13_25_contig@contigSeq #Me muestra la secuencia consenco final
ST1_13_25_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_13_25_contig) # Con M1 no tengo la secuencia bien ordenada, no me incluyo muchos del fw que necesito corregir.



ST1_13_25_Contig1 <- updateQualityParam(ST1_13_25_contig, #Me quedo con el metodo M2
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 50, # Acá hubo modificaciones, rev con 45 con ventana de 10
                                        M2SlidingWindowSize  = 10)

ST1_13_25_Contig1
ST1_13_25_Contig1@alignment
readRDS("/tmp/RtmpsmdL6g/SangerContig.Rda")@alignment

launchApp(ST1_13_25_Contig1) # 

writeFasta(readRDS("/tmp/RtmpsmdL6g/SangerContig.Rda"), outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_13/Fasta")

#######---------------Muestra 14-----------------------########

M14_25 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_14"

ST1_14_25_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M14_25,
                                 contigName            = "ST1_14", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", # El rev es horrible =(
                                 M1TrimmingCutoff    = 0.0001)
ST1_14_25_contig
ST1_14_25_contig@contigSeq #Me muestra la secuencia consenco final
ST1_14_25_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_14_25_contig) # Con M1 no tengo la secuencia bien ordenada, no me incluyo muchos del fw que necesito corregir.



ST1_14_25_Contig1 <- updateQualityParam(ST1_14_25_contig, #Me quedo con el metodo M2
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 50, # Acá hubo modificaciones, rev con 45 con ventana de 10
                                        M2SlidingWindowSize  = 10)

ST1_14_25_Contig1
ST1_14_25_Contig1@alignment
ST1_14_25_Contig1@alignment
launchApp(ST1_14_25_Contig1) # 
readRDS("/tmp/RtmpsmdL6g/SangerContig.Rda")@alignment

# Conclusion: este está mal, necesito trabajarlo manualmente

writeFasta(ST1_14_25_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_13/Fasta")

#######---------------Muestra 15-----------------------########

M15_25 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_15"

ST1_15_25_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M15_25,
                                 contigName            = "ST1_15", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", # 
                                 M1TrimmingCutoff    = 0.0001)
ST1_15_25_contig
ST1_15_25_contig@contigSeq #Me muestra la secuencia consenco final
ST1_15_25_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_15_25_contig) # Estoy contenta con esta secuencia, no tengo nada que modificar


writeFasta(ST1_15_25_contig, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_15/Fasta")

#######---------------Muestra 16-----------------------########

M16_25 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_16"

ST1_16_25_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M16_25,
                                 contigName            = "ST1_16", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", # El rev es horrible =(
                                 M1TrimmingCutoff    = 0.001)
ST1_16_25_contig
ST1_16_25_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_16_25_contig@
ST1_16_25_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_16_25_contig) 



ST1_16_25_Contig1 <- updateQualityParam(ST1_16_25_contig, #Me quedo con el metodo M2, porque necesitaba modificar los parámetros de calidad a incluir y el M1 aunque modifica el rango de error
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, # Sin modificaciones
                                        M2SlidingWindowSize  = 10)

ST1_16_25_Contig1
ST1_16_25_Contig1@alignment
ST1_16_25_Contig1@contigSeq
launchApp(ST1_16_25_Contig1) # 

writeFasta(ST1_16_25_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_16/Fasta")

#######---------------Muestra 18-----------------------########

M18_25 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_18"

ST1_18_25_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M18_25,
                                 contigName            = "ST1_18", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", # El rev es horrible =( al igual que el 15
                                 M1TrimmingCutoff    = 0.0001, #Ni bajando esto me corrige, voy con M2
                                 minReadsNum           = 1) 
ST1_18_25_contig
ST1_18_25_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_18_25_contig@
ST1_18_25_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_18_25_contig) 



ST1_18_25_Contig1 <- updateQualityParam(ST1_18_25_contig, # Con esta saco mi secuencia final
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 50, # fw 45, rev 45
                                        M2SlidingWindowSize  = 5) # fw 10, rev 5
                                        

ST1_18_25_Contig1 # Voy a probar quedarme con esta secuencia, a pesar de tener solo 367b, con M2 se logra descartar el reverse que es el mas feo, pero queda muy corta
ST1_18_25_Contig1@alignment
ST1_18_25_Contig1@contigSeq
launchApp(ST1_18_25_Contig1) #
readRDS("/tmp/RtmpsmdL6g/SangerContig.Rda") #otra secuencia problematica, trabajar con Ugene

writeFasta(ST1_18_25_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_16/Fasta")

#######---------------Muestra 19-----------------------########

M19_25 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_19"

ST1_19_25_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M19_25,
                                 contigName            = "ST1_19", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", # Fue horriiible
                                 M1TrimmingCutoff    = 0.0001) #
                                 
ST1_19_25_contig
ST1_19_25_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_19_25_contig@
  ST1_19_25_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_19_25_contig) # ndoikoi, el rev es horrible otra vez.



ST1_19_25_Contig1 <- updateQualityParam(ST1_19_25_contig, # Con esta saco mi secuencia final
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 45, # fw 45, rev 45
                                        M2SlidingWindowSize  = 5) # fw 10, rev 5

readRDS("/tmp/RtmpsmdL6g/SangerContig.Rda")
ST1_19_25_Contig1
ST1_19_25_Contig1@alignment #la cuarta base del rev tiene Q45 y la tercera del fw Q46, se supone que acá debo usar las dos secuencias?, en este caso se verifica si hay doble pico tanto en el fw y rev, para verificar que no sea solo ruido
ST1_19_25_Contig1@contigSeq
launchApp(ST1_19_25_Contig1)

# Yo guardaría igual esta secuencia aunque sea solo de 376b, a ver que sale, solo quedaría arreglar la base ambigua

writeFasta(ST1_19_25_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_25/ST1_19/Fasta") 
