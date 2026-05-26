#######---------------Muestra 02-----------------------########

M02_37 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_02"

ST1_02_37_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M02_37,
                                 contigName            = "ST1_02", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.001) #al bajar la probabilidad de error me mete mucho ruido, mejor hacerlo con M2
ST1_02_37_contig
ST1_02_37_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_02_37_contig@alignment
launchApp(ST1_02_37_contig) 



ST1_02_37_Contig1 <- updateQualityParam(ST1_02_37_contig, # Da mejor resultado
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, # Sin modificaciones, me da buen resultado estos parámetros
                                        M2SlidingWindowSize  = 10)

ST1_02_37_Contig1 #
ST1_02_37_Contig1@alignment
ST1_02_37_Contig1@contigSeq@length #641b 
launchApp(ST1_02_37_Contig1) # 

writeFasta(ST1_02_37_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_02/Fasta")

#######---------------Muestra 03-----------------------########

M03_37 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_03"

ST1_03_37_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M03_37,
                                 contigName            = "ST1_03", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.001) #Genial, este me salió super bien, mequedo con este a pesar de que tiene algunas bases ambiguas
ST1_03_37_contig
ST1_03_37_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_03_37_contig@alignment
launchApp(ST1_03_37_contig) 

writeFasta(ST1_03_37_contig, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_03/Fasta")

#######---------------Muestra 05-----------------------########

M05_37 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_05"

ST1_05_37_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M05_37,
                                 contigName            = "ST1_05", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.0001) # Me quedo con estos parámetros sin modificar, me aparece una que otra base ambigua que hay que modificar
ST1_05_37_contig
ST1_05_37_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_05_37_contig@alignment
launchApp(ST1_05_37_contig) 


writeFasta(ST1_05_37_contig, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_05/Fasta")

#######---------------Muestra 06-----------------------########

M06_37 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_06"

ST1_06_37_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M06_37,
                                 contigName            = "ST1_06", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.0001) # No me quedo con esta 
ST1_06_37_contig
ST1_06_37_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_06_37_contig@alignment
launchApp(ST1_06_37_contig) 



ST1_06_37_Contig1 <- updateQualityParam(ST1_06_37_contig, 
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, 
                                        M2SlidingWindowSize  = 10)

ST1_06_37_Contig1 #
ST1_06_37_Contig1@alignment
ST1_06_37_Contig1@contigSeq@length 
launchApp(ST1_06_37_Contig1) # 

writeFasta(ST1_06_37_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_06/Fasta")

#######---------------Muestra 07-----------------------########

M07_37 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_07"

ST1_07_37_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M07_37,
                                 contigName            = "ST1_07", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.0001)
ST1_07_37_contig
ST1_07_37_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_07_37_contig@
  launchApp(ST1_03_37_contig) 



ST1_07_37_Contig1 <- updateQualityParam(ST1_07_37_contig, 
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, 
                                        M2SlidingWindowSize  = 10)

ST1_07_37_Contig1 #
ST1_07_37_Contig1@alignment
ST1_07_37_Contig1@contigSeq@length 
launchApp(ST1_07_37_Contig1) # 

writeFasta(ST1_07_37_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_07/Fasta")

#######---------------Muestra 08-----------------------########

M08_37 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_08"

ST1_08_37_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M08_37,
                                 contigName            = "ST1_08", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.0001)
ST1_08_37_contig
ST1_08_37_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_08_37_contig@
  launchApp(ST1_08_37_contig) 



ST1_08_37_Contig1 <- updateQualityParam(ST1_08_37_contig, 
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, 
                                        M2SlidingWindowSize  = 10)

ST1_08_37_Contig1 #
ST1_08_37_Contig1@alignment
ST1_08_37_Contig1@contigSeq@length 
launchApp(ST1_08_37_Contig1) # 

writeFasta(ST1_08_37_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_37_38/ST1_08/Fasta")