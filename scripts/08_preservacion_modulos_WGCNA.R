# =============================================================================
# Preservación de los módulos en una red construida solo con las 37 LLA
# Requiere: red_modulos_WGCNA.rds (scripts/04_construir_red_WGCNA.R)
# Larga (1-3 h). Ejecutar en segundo plano desde la carpeta raiz del repositorio:
#   nohup Rscript scripts/08_preservacion_modulos_WGCNA.R > log_08_preservacion.txt 2>&1 &
#   tail -f log_08_preservacion.txt     (Ctrl+C solo deja de mirar)
# =============================================================================
suppressPackageStartupMessages(library(WGCNA))
cor <- WGCNA::cor
options(stringsAsFactors = FALSE)
allowWGCNAThreads(4)

BASE   <- "."   # carpeta raiz del repositorio
obj    <- readRDS(file.path(BASE, "Resultados_WGCNA/03_red_modulos/red_modulos_WGCNA.rds"))
SALIDA <- file.path(BASE, "Resultados_WGCNA/08_preservacion")
dir.create(SALIDA, recursive = TRUE, showWarnings = FALSE)

# Muestras de LLA: se toman del grupo guardado con la red (no requiere datos clinicos).
es_lla <- as.character(obj$metadata$Group) == "ALL"
stopifnot(sum(es_lla) == 37)

datExpr <- obj$datExpr
colores <- obj$colores_modulo
usar    <- colores != "grey"

multiExpr  <- list(Total   = list(data = datExpr[, usar]),
                   SoloLLA = list(data = datExpr[es_lla, usar]))
multiColor <- list(Total = colores[usar])

pres <- modulePreservation(multiExpr, multiColor,
                           referenceNetworks = 1, testNetworks = 2,
                           networkType = "signed", corFnc = "bicor",
                           corOptions = "use = 'p', maxPOutliers = 0.1",
                           nPermutations = 100, maxModuleSize = 1000,
                           randomSeed = 123, verbose = 3)
saveRDS(pres, file.path(SALIDA, "modulePreservation_soloLLA.rds"))

Z   <- pres$preservation$Z$ref.Total$inColumnsAlsoPresentIn.SoloLLA
obs <- pres$preservation$observed$ref.Total$inColumnsAlsoPresentIn.SoloLLA
tab <- data.frame(modulo = rownames(Z), n_genes = Z$moduleSize,
                  Zsummary = round(Z$Zsummary.pres, 1), medianRank = obs$medianRank.pres)
tab$interpretacion <- cut(tab$Zsummary, c(-Inf, 2, 10, Inf),
                          labels = c("No preservado", "Moderada", "Fuerte"))
tab <- tab[!tab$modulo %in% c("gold", "grey"), ]
write.csv(tab[order(-tab$Zsummary), ], file.path(SALIDA, "08_preservacion_soloLLA.csv"), row.names = FALSE)

pdf(file.path(SALIDA, "08_Figura_preservacion.pdf"), width = 7, height = 6)
plot(tab$n_genes, tab$Zsummary, log = "x", bg = tab$modulo, pch = 21, cex = 2,
     xlab = "Tamaño del módulo (genes)", ylab = "Zsummary de preservación",
     main = "Preservación de los módulos en la red de solo LLA")
text(tab$n_genes, tab$Zsummary, tab$modulo, pos = 4, cex = 0.7)
abline(h = c(2, 10), lty = 2, col = c("blue", "darkgreen"))
dev.off()
print(tab[order(-tab$Zsummary), ])
cat("Listo:", SALIDA, "\n")
