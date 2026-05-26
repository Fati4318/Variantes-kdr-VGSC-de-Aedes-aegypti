#######---------------Muestra 11-----------------------########

M11_30 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_11"

ST1_11_30_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M11_30,
                                 contigName            = "ST1_11", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.0001)
ST1_11_30_contig
ST1_11_30_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_11_30_contig@
ST1_11_30_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_11_30_contig) 



ST1_11_30_Contig1 <- updateQualityParam(ST1_11_30_contig, # Da mejor resultado
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, # Sin modificaciones, me da buen resultado
                                        M2SlidingWindowSize  = 10)

ST1_11_30_Contig1 #
ST1_11_30_Contig1@alignment
ST1_11_30_Contig1@contigSeq@length #643b 
launchApp(ST1_11_30_Contig1) # 

writeFasta(ST1_11_30_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_11/Fasta")

#######---------------Muestra 12-----------------------########

M12_30 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_12"

ST1_12_30_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M12_30,
                                 contigName            = "ST1_12", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.0001)
ST1_12_30_contig
ST1_12_30_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_12_30_contig@alignment
launchApp(ST1_12_30_contig) 



ST1_12_30_Contig1 <- updateQualityParam(ST1_12_30_contig, # Da mejor resultado
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, # Sin modificaciones, me da buen resultado
                                        M2SlidingWindowSize  = 10)

ST1_12_30_Contig1 #
ST1_12_30_Contig1@alignment
ST1_12_30_Contig1@contigSeq@length #670b 
launchApp(ST1_12_30_Contig1) # 

writeFasta(ST1_12_30_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_12/Fasta")

#######---------------Muestra 13-----------------------########

M13_30 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_13"

ST1_13_30_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M13_30,
                                 contigName            = "ST1_13", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.0001)
ST1_13_30_contig
ST1_13_30_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_13_30_contig@alignment
launchApp(ST1_13_30_contig) 



ST1_13_30_Contig1 <- updateQualityParam(ST1_13_30_contig, # Da mejor resultado
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 35, 
                                        M2SlidingWindowSize  = 10)

ST1_13_30_Contig1 #
ST1_13_30_Contig1@alignment
ST1_13_30_Contig1@contigSeq@length #639b 
launchApp(ST1_13_30_Contig1) #
readRDS("/tmp/RtmpofrCGd/SangerContig.Rda")@contigSeq@length

writeFasta(ST1_13_30_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_13/Fasta")

#######---------------Muestra 14-----------------------########

M14_30 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_14"

ST1_14_30_contig <- SangerContig(inputSource           = "ABIF", #Me quede con esta secuencia, hay algunas secuencias ambiguas
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M14_30,
                                 contigName            = "ST1_14", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.001)
ST1_14_30_contig
ST1_14_30_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_14_30_contig@alignment
launchApp(ST1_14_30_contig) 

writeFasta(ST1_14_30_contig, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_14/Fasta")

#######---------------Muestra 15-----------------------########

M15_30 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_15"

ST1_15_30_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M15_30,
                                 contigName            = "ST1_15", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.001) #para el rev bajo a 0.01
ST1_15_30_contig
ST1_15_30_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_15_30_contig@alignment
launchApp(ST1_15_30_contig) 
readRDS("/tmp/RtmpofrCGd/SangerContig.Rda")@alignment #solo falta arreglar las secuencias ambiguas


writeFasta(ST1_15_30_contig, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_15/Fasta")

#######---------------Muestra 16-----------------------########

M16_30 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_16"

ST1_16_30_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M16_30,
                                 contigName            = "ST1_16", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.0001)
ST1_16_30_contig
ST1_16_30_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_16_30_contig@alignment
launchApp(ST1_16_30_contig) 
readRDS("/tmp/RtmpofrCGd/SangerContig.Rda")@alignment


ST1_16_30_Contig1 <- updateQualityParam(ST1_16_30_contig, # Da mejor resultado, me quedo con esta secuencia
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 35, 
                                        M2SlidingWindowSize  = 10)

ST1_16_30_Contig1 #
ST1_16_30_Contig1@alignment
ST1_16_30_Contig1@contigSeq@length #639b 
launchApp(ST1_16_30_Contig1) #
readRDS("/tmp/RtmpofrCGd/SangerContig.Rda")@contigSeq@length

writeFasta(ST1_16_30_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_16/Fasta")

#######---------------Muestra 17-----------------------########

M17_30 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_17"

ST1_17_30_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M17_30,
                                 contigName            = "ST1_17", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.01)
ST1_17_30_contig
ST1_17_30_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_17_30_contig@alignment
launchApp(ST1_17_30_contig) 
readRDS("/tmp/RtmpofrCGd/SangerContig.Rda")@alignment

writeFasta(ST1_17_30_contig, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_17/Fasta")

#######---------------Muestra 16-----------------------########

M18_30 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_18"

ST1_18_30_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M18_30,
                                 contigName            = "ST1_18", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.0001)
ST1_18_30_contig
ST1_18_30_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_18_30_contig@alignment
launchApp(ST1_18_30_contig) 
readRDS("/tmp/RtmpofrCGd/SangerContig.Rda")@alignment


ST1_18_30_Contig1 <- updateQualityParam(ST1_18_30_contig, # Da mejor resultado, me quedo con esta secuencia
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, 
                                        M2SlidingWindowSize  = 10)

ST1_18_30_Contig1 #
ST1_18_30_Contig1@alignment
ST1_18_30_Contig1@contigSeq@length #639b 
launchApp(ST1_18_30_Contig1) #

writeFasta(ST1_18_30_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_18/Fasta")

#######---------------Muestra 19-----------------------########

M19_30 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_19"

ST1_19_30_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M19_30,
                                 contigName            = "ST1_19", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.001)
ST1_19_30_contig
ST1_19_30_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_19_30_contig@alignment
launchApp(ST1_19_30_contig) 
readRDS("/tmp/RtmpofrCGd/SangerContig.Rda")@alignment


ST1_19_30_Contig1 <- updateQualityParam(ST1_19_30_contig, # Da mejor resultado, me quedo con esta secuencia
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, 
                                        M2SlidingWindowSize  = 10)

ST1_19_30_Contig1 #
ST1_19_30_Contig1@alignment
ST1_19_30_Contig1@contigSeq@length #620b 
launchApp(ST1_19_30_Contig1) #

writeFasta(ST1_19_30_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_30_31/ST1_19/Fasta")
