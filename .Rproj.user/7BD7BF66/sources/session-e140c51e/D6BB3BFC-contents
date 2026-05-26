#######---------------Muestra 11-----------------------########

M11_26 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_11"

ST1_11_26_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M11_26,
                                 contigName            = "ST1_11", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.0001)
ST1_11_26_contig
ST1_11_26_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_11_26_contig@
ST1_11_26_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_11_26_contig) 



ST1_11_26_Contig1 <- updateQualityParam(ST1_11_26_contig, # Para este caso M2 fue mejor
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, # Sin modificaciones, me da buen resultado
                                        M2SlidingWindowSize  = 10)

ST1_11_26_Contig1 #
ST1_11_26_Contig1@alignment
ST1_11_26_Contig1@contigSeq #503b 
launchApp(ST1_11_26_Contig1) # 

writeFasta(ST1_11_26_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_11/Fasta")

# La base 336 es ambigua, G=Q47 en rev y T=Q64 en fw, se prioriza la de mayor calidad

#######---------------Muestra 12-----------------------########

M12_26 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_12"

ST1_12_26_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M12_26,
                                 contigName            = "ST1_12", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.001)
ST1_12_26_contig
ST1_12_26_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_12_26_contig@
  ST1_12_26_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_12_26_contig) 



ST1_12_26_Contig1 <- updateQualityParam(ST1_12_26_contig, # Para este caso M2 fue mejor
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 43,
                                        M2SlidingWindowSize  = 10)

ST1_12_26_Contig1 #
ST1_12_26_Contig1@alignment
ST1_12_26_Contig1@contigSeq #554b
launchApp(ST1_12_26_Contig1) # 


writeFasta(ST1_12_26_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_12/Fasta") #tiene una base ambigua

#######---------------Muestra 13-----------------------########

M13_26 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_13"

ST1_13_26_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M13_26,
                                 contigName            = "ST1_13", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.001)
ST1_13_26_contig
ST1_13_26_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_13_26_contig@alignment
ST1_13_26_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_13_26_contig)
readRDS("/tmp/RtmpsmdL6g/SangerContig.Rda")@alignment



ST1_13_26_Contig1 <- updateQualityParam(ST1_13_26_contig, # Para este caso M2 fue mejor
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, #No realice mas modificaciones
                                        M2SlidingWindowSize  = 10)

ST1_13_26_Contig1 #
ST1_13_26_Contig1@alignment
ST1_13_26_Contig1@contigSeq #494b
launchApp(ST1_13_26_Contig1) # 


writeFasta(ST1_13_26_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_13/Fasta") #tiene una base ambigua

#######---------------Muestra 14-----------------------########

M14_26 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_14"

ST1_14_26_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M14_26,
                                 contigName            = "ST1_14", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.001) #Cambie el rev a 0.01 "*"
ST1_14_26_contig
ST1_14_26_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_14_26_contig@alignment
ST1_14_26_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_13_26_contig)
readRDS("/tmp/RtmpsmdL6g/SangerContig.Rda")
readRDS("/tmp/RtmpsmdL6g/SangerContig.Rda")@alignment #Se modifico alguito al cambiar el "*"



ST1_14_26_Contig1 <- updateQualityParam(ST1_14_26_contig, # Para este caso M2 fue mejor, me quedo con este porque mejora la secuencia
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, #No realice mas modificaciones
                                        M2SlidingWindowSize  = 10)

ST1_14_26_Contig1 #
ST1_14_26_Contig1@alignment
ST1_14_26_Contig1@contigSeq #498b
launchApp(ST1_14_26_Contig1) # 


writeFasta(ST1_14_26_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_14/Fasta") #tiene una base ambigua

#######---------------Muestra 16-----------------------########

M16_26 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_16"

ST1_16_26_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M16_26,
                                 contigName            = "ST1_16", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.001) #
ST1_16_26_contig
ST1_16_26_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_16_26_contig@alignment
ST1_16_26_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_16_26_contig)
#Conclusion: me paso a M2 para poder cortar mejor ya que igual bajando el trimming de M1 me añade mas pero tambien basura


ST1_16_26_Contig1 <- updateQualityParam(ST1_16_26_contig, # Para este caso M2 fue mejor, me quedo con este porque mejora la secuencia
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 45, #No realice mas modificaciones
                                        M2SlidingWindowSize  = 10)

ST1_16_26_Contig1 #
ST1_16_26_Contig1@alignment # Es como que M2 a veces pule mejor la secuencia consenso, es de lo que me estuve dando cuenta
ST1_16_26_Contig1@contigSeq #498b
launchApp(ST1_16_26_Contig1) # 


writeFasta(ST1_16_26_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_16/Fasta") #tiene una base ambigua

#######---------------Muestra 17-----------------------########

M17_26 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_17"

ST1_17_26_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M17_26,
                                 contigName            = "ST1_17", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$", #
                                 M1TrimmingCutoff    = 0.001) #
ST1_17_26_contig
ST1_17_26_contig@contigSeq@length #Me muestra la secuencia consenco final si no le agrego length y si le agrego este me muestra solo el largo total
ST1_17_26_contig@alignment
ST1_17_26_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_17_26_contig)
#Conclusion: me paso a M2 para poder cortar mejor ya que igual bajando el trimming de M1 me añade mas pero tambien basura al igual que M16, necesito cortar un poco mas los extremos


ST1_17_26_Contig1 <- updateQualityParam(ST1_17_26_contig, # Para este caso M2 fue mejor, me quedo con este porque mejora la secuencia
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 45, #No realice mas modificaciones
                                        M2SlidingWindowSize  = 10)

ST1_17_26_Contig1 #
ST1_17_26_Contig1@alignment # Es como que M2 a veces pule mejor la secuencia consenso, es de lo que me estuve dando cuenta
ST1_17_26_Contig1@contigSeq #496b
launchApp(ST1_17_26_Contig1) # 


writeFasta(ST1_17_26_Contig1, outputDir = "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_26/ST1_17/Fasta") #tiene una base ambigua
