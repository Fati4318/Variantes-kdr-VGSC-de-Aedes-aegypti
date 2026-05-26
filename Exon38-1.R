#####-------- Muestra 02-----------######
M02_38.1 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/ST1_02"

ST1_02_38.1_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M02_38.1,
                                 contigName            = "ST1_02", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", 
                                 M1TrimmingCutoff    = 0.0001)
ST1_02_38.1_contig
ST1_02_38.1_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_02_38.1_contig@
  launchApp(ST1_02_38.1_contig) 



ST1_02_38.1_Contig1 <- updateQualityParam(ST1_02_38.1_contig,
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, 
                                        M2SlidingWindowSize  = 10)

ST1_02_38.1_Contig1 #
ST1_02_38.1_Contig1@alignment
ST1_02_38.1_Contig1@contigSeq@length #643b 
launchApp(ST1_02_38.1_Contig1) # 

writeFasta(ST1_02_38.1_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/ST1_02/Fasta")

#####-------- Muestra 04-----------######

M04_38.1 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/ST1_04"

ST1_04_38.1_contig <- SangerContig(inputSource           = "ABIF",
                                   processMethod         = "REGEX",
                                   ABIF_Directory        = M04_38.1,
                                   contigName            = "ST1_04", #nombre del contig que quiero construir
                                   REGEX_SuffixForward   = "_.*fw.ab1$",
                                   REGEX_SuffixReverse   = "_.*rev.ab1$", 
                                   M1TrimmingCutoff    = 0.0001)
ST1_04_38.1_contig
ST1_04_38.1_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_04_38.1_contig@
  launchApp(ST1_04_38.1_contig) 



ST1_04_38.1_Contig1 <- updateQualityParam(ST1_04_38.1_contig,
                                          TrimmingMethod       = "M2",
                                          M1TrimmingCutoff     = NULL,
                                          M2CutoffQualityScore = 40, 
                                          M2SlidingWindowSize  = 10)

ST1_04_38.1_Contig1 #
ST1_04_38.1_Contig1@alignment
ST1_04_38.1_Contig1@contigSeq@length #643b 
launchApp(ST1_04_38.1_Contig1) # 

writeFasta(ST1_04_38.1_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/ST1_04/Fasta")

#####-------- Muestra 05-----------######

M05_38.1 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/ST1_05"

ST1_05_38.1_contig <- SangerContig(inputSource           = "ABIF",
                                   processMethod         = "REGEX",
                                   ABIF_Directory        = M05_38.1,
                                   contigName            = "ST1_05", #nombre del contig que quiero construir
                                   REGEX_SuffixForward   = "_.*fw.ab1$",
                                   REGEX_SuffixReverse   = "_.*rev.ab1$", 
                                   M1TrimmingCutoff    = 0.0001)
ST1_05_38.1_contig
ST1_05_38.1_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_05_38.1_contig@
  launchApp(ST1_05_38.1_contig) 



ST1_05_38.1_Contig1 <- updateQualityParam(ST1_05_38.1_contig,
                                          TrimmingMethod       = "M2",
                                          M1TrimmingCutoff     = NULL,
                                          M2CutoffQualityScore = 40, 
                                          M2SlidingWindowSize  = 10)

ST1_05_38.1_Contig1 #
ST1_05_38.1_Contig1@alignment
ST1_05_38.1_Contig1@contigSeq@length #643b 
launchApp(ST1_05_38.1_Contig1) # 

writeFasta(ST1_05_38.1_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/ST1_05/Fasta")

#####-------- Muestra 06-----------######

M06_38.1 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/ST1_06"

ST1_06_38.1_contig <- SangerContig(inputSource           = "ABIF",
                                   processMethod         = "REGEX",
                                   ABIF_Directory        = M06_38.1,
                                   contigName            = "ST1_06", #nombre del contig que quiero construir
                                   REGEX_SuffixForward   = "_.*fw.ab1$",
                                   REGEX_SuffixReverse   = "_.*rev.ab1$", 
                                   M1TrimmingCutoff    = 0.0001)
ST1_06_38.1_contig
ST1_06_38.1_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_06_38.1_contig@
  launchApp(ST1_06_38.1_contig) 



ST1_06_38.1_Contig1 <- updateQualityParam(ST1_06_38.1_contig,
                                          TrimmingMethod       = "M2",
                                          M1TrimmingCutoff     = NULL,
                                          M2CutoffQualityScore = 40, 
                                          M2SlidingWindowSize  = 10)

ST1_06_38.1_Contig1 #
ST1_06_38.1_Contig1@alignment
ST1_06_38.1_Contig1@contigSeq@length #643b 
launchApp(ST1_05_38.1_Contig1) # 

writeFasta(ST1_06_38.1_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/ST1_06/Fasta")

#####-------- Muestra 08-----------######

M08_38.1 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/ST1_08"

ST1_08_38.1_contig <- SangerContig(inputSource           = "ABIF",
                                   processMethod         = "REGEX",
                                   ABIF_Directory        = M08_38.1,
                                   contigName            = "ST1_08", #nombre del contig que quiero construir
                                   REGEX_SuffixForward   = "_.*fw.ab1$",
                                   REGEX_SuffixReverse   = "_.*rev.ab1$", 
                                   M1TrimmingCutoff    = 0.0001)
ST1_08_38.1_contig
ST1_08_38.1_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_08_38.1_contig@
  launchApp(ST1_08_38.1_contig) 



ST1_08_38.1_Contig1 <- updateQualityParam(ST1_08_38.1_contig,
                                          TrimmingMethod       = "M2",
                                          M1TrimmingCutoff     = NULL,
                                          M2CutoffQualityScore = 40, 
                                          M2SlidingWindowSize  = 10)

ST1_08_38.1_Contig1 #
ST1_08_38.1_Contig1@alignment
ST1_08_38.1_Contig1@contigSeq@length #643b 
launchApp(ST1_08_38.1_Contig1) # 

writeFasta(ST1_08_38.1_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_38.1/ST1_08/Fasta")
