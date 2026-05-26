###__________________EXON 17-18________________________########

#######---------------Muestra 06-----------------------########

M06 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exón_17_18/ST1_06"

ST1_06_17_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M06,
                                 contigName            = "ST1_06", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")
ST1_06_17_contig
ST1_06_17_contig@contigSeq #Me muestra la secuencia consenco final
ST1_06_17_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_06_17_contig)


ST1_06_17_Contig1 <- updateQualityParam(ST1_06_17_contig, #Me quedo con el metodo M2
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, # Este quedó perfecto sin necesidad de ajustar los parámetros, queda asi tal cual
                                        M2SlidingWindowSize  = 10)
ST1_06_17_Contig1
launchApp(ST1_06_17_Contig1) #Excelente quedó, solo tengo una base ambigua que quedó que debo corregir
ST1_06_17_Contig1@alignment

writeFasta(ST1_06_17_Contig1, outputDir = "/home/fvazquez/Documentos/Resultados_secuencias/Exón_17_18/ST1_06/Fasta")

#######---------------Muestra 07-----------------------########

M07 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exón_17_18/ST1_07"

ST1_07_17_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M07,
                                 contigName            = "ST1_07", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")
ST1_07_17_contig
ST1_07_17_contig@contigSeq #Me muestra la secuencia consenco final
ST1_07_17_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_07_17_contig)

#OBS: realmente el fw de esta muestra es horrible, vamos a ajustar por el metodo M2 a ver que sale, solo el reverse es rescatable.

ST1_07_17_Contig1 <- updateQualityParam(ST1_07_17_contig, #M
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, # Se modificó el parametro del reverse a 50 y el fw aquedó en 40 ambos con ventana de 10
                                        M2SlidingWindowSize  = 10)
ST1_07_17_Contig1
launchApp(ST1_07_17_Contig1) #
readRDS("/tmp/RtmpF7UJt9/SangerContig.Rda")
ST1_07_17_Contig1@alignment

writeFasta(ST1_07_17_Contig1, outputDir = "/home/fvazquez/Documentos/Resultados_secuencias/Exón_17_18/ST1_07/Fasta")

#######---------------Muestra 08-----------------------########

M08 <- "/home/fvazquez/Documentos/Resultados_secuencias/Exón_17_18/ST1_08"

ST1_08_17_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M08,
                                 contigName            = "ST1_08", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")
ST1_08_17_contig
ST1_08_17_contig@contigSeq #Me muestra la secuencia consenco final
ST1_08_17_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_08_17_contig) # M1 es muy restrictivo y me deja muchas bases por fuera que tambien tienen buena calidad, vamos al metodo M2


ST1_08_17_Contig1 <- updateQualityParam(ST1_08_17_contig, # 
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 50, # Se modificó el parametro del reverse a 45 (al final deje en 43) y el fw no pude modificar, no me muestra el cromatograma y en el extremo 3' tengo un cumulo de bases de baja calidad que no puedo terminar de sacar, ambos con ventana de 10
                                        M2SlidingWindowSize  = 10)
ST1_08_17_Contig1
readRDS("/tmp/RtmpF7UJt9/SangerContig.Rda")

launchApp(ST1_08_17_Contig1) #
ST1_08_17_Contig1@alignment

writeFasta(ST1_08_17_Contig1, outputDir = "/home/fvazquez/Documentos/Resultados_secuencias/Exón_17_18/ST1_08/Fasta")

#######---------------Muestra 09-----------------------########

M09 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_17_18/ST1_09"

ST1_09_17_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = M09,
                                 contigName            = "ST1_09", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$",
                                 REGEX_SuffixReverse   = "_.*rev.ab1$")
ST1_09_17_contig
ST1_09_17_contig@contigSeq #Me muestra la secuencia consenco final
ST1_09_17_contig@alignment # Me muestra la alineación de secuencias entre el forward y el reverse
launchApp(ST1_09_17_contig) # M1 es muy restrictivo y me deja muchas bases por fuera que tambien tienen buena calidad, vamos al metodo M2

#OBS: en esta muestra realmente la unica secuencia linda es el reverse, el forward está feisimo, así que vamos a tratar de sacar un consenso con el reverse y que se descarte el fw por baja calidad 

ST1_09_17_Contig1 <- updateQualityParam(ST1_09_17_contig, # 
                                        TrimmingMethod       = "M2",
                                        M1TrimmingCutoff     = NULL,
                                        M2CutoffQualityScore = 40, # Se modificó el parametro del reverse a 45 (al final deje en 43) y el fw no pude modificar, no me muestra el cromatograma y en el extremo 3' tengo un cumulo de bases de baja calidad que no puedo terminar de sacar, ambos con ventana de 10
                                        M2SlidingWindowSize  = 10)
ST1_09_17_Contig1


launchApp(ST1_09_17_Contig1) # Bueno este queda en stand bay porque se traba para hacer las modificaciones
ST1_09_17_Contig1@alignment 

writeFasta(ST1_09_17_Contig1, outputDir = "/home/fvazquez/Documentos/Resultados_secuencias/Exón_17_18/ST1_08/Fasta")
