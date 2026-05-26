#-----ST1_16
ST1_16 <- "/home/fatimavazquez/Documentos/Resultados_secuencias/Exón_14_15/ST1_16/"

ST1_16_14_contig <- SangerContig(inputSource           = "ABIF",
                                 processMethod         = "REGEX",
                                 ABIF_Directory        = ST1_16,
                                 contigName            = "ST1_16", #nombre del contig que quiero construir
                                 REGEX_SuffixForward   = "_.*fw.ab1$", #Los simbolos (_.*) le dan la instruccion de que busquen archivos que inicien con ST1_11 que termine en fw o rev no importa que otra cosa tienen delante ya que el nombre es mas largo
                                 REGEX_SuffixReverse   = "_.*rev.ab1$",
                                 TrimmingMethod        = "M1",
                                 M1TrimmingCutoff      = 0.0001,
                                 M2CutoffQualityScore  = NULL,
                                 M2SlidingWindowSize   = NULL,
                                 baseNumPerRow         = 100,
                                 heightPerRow          = 200,
                                 signalRatioCutoff     = 0.33,
                                 showTrimmed           = TRUE,
                                 refAminoAcidSeq       = "SRQWLFSTNHKDIGTLYFIFGAWAGMVGTSLSILIRAELGHPGALIGDDQIYNVIVTAHAFIMIFFMVMPIMIGGFGNWLVPLMLGAPDMAFPRMNNMSFWLLPPALSLLLVSSMVENGAGTGWTVYPPLSAGIAHGGASVDLAIFSLHLAGISSILGAVNFITTVINMRSTGISLDRMPLFVWSVVITALLLLLSLPVLAGAITMLLTDRNLNTSFFDPAGGGDPILYQHLFWFFGHPEVYILILPGFGMISHIISQESGKKETFGSLGMIYAMLAIGLLGFIVWAHHMFTVGMDVDTRAYFTSATMIIAVPTGIKIFSWLATLHGTQLSYSPAILWALGFVFLFTVGGLTGVVLANSSVDIILHDTYYVVAHFHYVLSMGAVFAIMAGFIHWYPLFTGLTLNNKWLKSHFIIMFIGVNLTFFPQHFLGLAGMPRRYSDYPDAYTTWNIVSTIGSTISLLGILFFFFIIWESLVSQRQVIYPIQLNSSIEWYQNTPPAEHSYSELPLLTN",
                                 minReadsNum           = 2,  #nro minimo de lectura 
                                 minReadLength         = 20, #longitud minima de lectura
                                 minFractionCall       = 0.5,
                                 maxFractionLost       = 0.5,
                                 acceptStopCodons      = TRUE,
                                 readingFrame          = 1,
                                 processorsNum         = 1)

launchApp(ST1_16_14_contig)

ST1_16_14_Contig <- updateQualityParam(st1_11_E14_contigs,
                                       TrimmingMethod       = "M2",
                                       M1TrimmingCutoff     = NULL,
                                       M2CutoffQualityScore = 20,
                                       M2SlidingWindowSize  = 10)
