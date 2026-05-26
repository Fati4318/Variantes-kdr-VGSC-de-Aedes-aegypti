#Lectura directa desde al archivo
st1_11_e14fw <- readsangerseq("/home/fatimavazquez/Documentos/Exón_14_15/ST1_11/ST1_11_E14_Ae_14-15fw.ab1")
str(st1_11_e14)
st1_11_e14
st1_11_e14rev <- readsangerseq("/home/fatimavazquez/Documentos/Exón_14_15/ST1_11/ST1_11_E14_Ae_14-15rev.ab1")

Seq1 <- primarySeq(st1_11_e14)
reverseComplement(Seq1)

#Visualización de cromatogramas y guardar como pdf
pdf("cromatograma.pdf", width = 12, height = 4)
chromatogram(st1_11_e14fw,width = 80, height = 3, trim = 50, trim3 = 100, showcalls = "both")
dev.off()

primarySeq(st1_11_e14fw)
primarySeq(st1_11_e14rev)
qualityBasePlot(st1_11_e14fw)
qualityScore(st1_11_e14fw)

Chromatogram <- new("ChromatogramParam",
                    baseNumPerRow = 100,
                    heightPerRow = 200,
                    signalRatioCutoff = 0.33,
                    showTrimmed = TRUE)
Chromatogram
