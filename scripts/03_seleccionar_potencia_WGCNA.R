#!/usr/bin/env Rscript

# ==============================================================================
# TFM: seleccion de la potencia de suavizacion (beta) para WGCNA
#
# Entrada:
#   matriz_entrada_WGCNA.rds, generada por scripts/02_preparar_matriz_WGCNA.R
#
# Salidas:
#   - tabla completa de ajuste por potencia
#   - graficos de topologia libre de escala y conectividad media
#   - recomendacion automatica preliminar
#
# IMPORTANTE:
# Este script no construye todavia los modulos. La potencia final debe revisarse
# junto con los graficos antes de ejecutar blockwiseModules().
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# ----------------------------- CONFIGURACION ----------------------------------

INSTALAR_PAQUETES <- FALSE

# El script busca primero la estructura habitual del proyecto y despues el
# archivo en la carpeta de trabajo. Esto facilita su ejecucion en un servidor.
CANDIDATOS_ENTRADA <- c(
  file.path(
    "Resultados_WGCNA",
    "01_matriz_entrada",
    "matriz_entrada_WGCNA.rds"
  ),
  "matriz_entrada_WGCNA.rds"
)

DIRECTORIO_SALIDA <- file.path(
  "Resultados_WGCNA",
  "02_seleccion_potencia"
)

POTENCIAS <- c(1:10, seq(12, 30, by = 2))
R2_OBJETIVO <- 0.80
TAMANO_BLOQUE <- 5000
MAXIMO_HILOS <- 4

# ------------------------------ PAQUETES --------------------------------------

if (INSTALAR_PAQUETES && !requireNamespace("WGCNA", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  BiocManager::install(
    c("impute", "preprocessCore"),
    ask = FALSE,
    update = FALSE
  )
  install.packages("WGCNA", dependencies = TRUE)
}

if (!requireNamespace("WGCNA", quietly = TRUE)) {
  stop(
    paste0(
      "No se encontro WGCNA. Instale primero impute y preprocessCore con ",
      "BiocManager y luego instale WGCNA."
    )
  )
}

suppressPackageStartupMessages(library(WGCNA))

nucleos_detectados <- parallel::detectCores(logical = TRUE)
if (is.na(nucleos_detectados)) nucleos_detectados <- 1L
n_hilos <- max(1L, min(MAXIMO_HILOS, nucleos_detectados - 1L))
WGCNA::allowWGCNAThreads(nThreads = n_hilos)

# ---------------------------- LOCALIZAR ENTRADA -------------------------------

existe <- file.exists(CANDIDATOS_ENTRADA)
if (!any(existe)) {
  stop(
    paste0(
      "No se encontro matriz_entrada_WGCNA.rds. Rutas evaluadas:\n",
      paste(normalizePath(CANDIDATOS_ENTRADA, mustWork = FALSE),
            collapse = "\n")
    )
  )
}

ARCHIVO_ENTRADA <- CANDIDATOS_ENTRADA[which(existe)[1]]
dir.create(DIRECTORIO_SALIDA, recursive = TRUE, showWarnings = FALSE)

cat("Archivo de entrada: ", ARCHIVO_ENTRADA, "\n", sep = "")
cat("Hilos utilizados: ", n_hilos, "\n", sep = "")

# ------------------------------ CARGAR DATOS ----------------------------------

entrada <- readRDS(ARCHIVO_ENTRADA)

if (!is.list(entrada) || !"datExpr" %in% names(entrada)) {
  stop("El RDS no contiene el objeto datExpr esperado.")
}

datExpr <- as.data.frame(entrada$datExpr, check.names = FALSE)

if (nrow(datExpr) != 45) {
  warning(
    paste0(
      "Se esperaban 45 muestras, pero la matriz contiene ",
      nrow(datExpr), "."
    )
  )
}

if (ncol(datExpr) < 2) {
  stop("La matriz contiene menos de dos genes.")
}

if (anyNA(datExpr) || any(!is.finite(as.matrix(datExpr)))) {
  stop("La matriz contiene valores faltantes o no finitos.")
}

control <- WGCNA::goodSamplesGenes(datExpr, verbose = 3)
if (!control$allOK) {
  stop(
    "La matriz ya no supera goodSamplesGenes(). Revise la preparacion previa."
  )
}

# ---------------------- SELECCION DE POTENCIA BETA ----------------------------

set.seed(123)

resultado_sft <- WGCNA::pickSoftThreshold(
  datExpr,
  powerVector = POTENCIAS,
  networkType = "signed",
  corFnc = "bicor",
  corOptions = list(
    use = "pairwise.complete.obs",
    maxPOutliers = 0.10
  ),
  blockSize = min(TAMANO_BLOQUE, ncol(datExpr)),
  verbose = 5
)

if (is.null(resultado_sft$fitIndices)) {
  stop("pickSoftThreshold no devolvio la tabla fitIndices.")
}

tabla <- as.data.frame(resultado_sft$fitIndices)

columnas_requeridas <- c(
  "Power", "SFT.R.sq", "slope", "truncated.R.sq", "mean.k."
)
if (!all(columnas_requeridas %in% colnames(tabla))) {
  stop(
    paste0(
      "La tabla de WGCNA no contiene todas las columnas esperadas. ",
      "Columnas disponibles: ", paste(colnames(tabla), collapse = ", ")
    )
  )
}

# R2 con signo: penaliza pendientes positivas, no compatibles con la topologia
# esperada. Se utiliza para la grafica y la recomendacion preliminar.
tabla$R2_firmado <- -sign(tabla$slope) * tabla$SFT.R.sq

candidatas <- tabla[
  is.finite(tabla$R2_firmado) &
    tabla$R2_firmado >= R2_OBJETIVO &
    tabla$slope < 0,
  ,
  drop = FALSE
]

if (nrow(candidatas) > 0) {
  potencia_sugerida <- min(candidatas$Power)
  criterio_sugerencia <- paste0(
    "Primera potencia con R2 firmado >= ", R2_OBJETIVO,
    " y pendiente negativa"
  )
} else {
  elegibles <- tabla[
    is.finite(tabla$R2_firmado) & tabla$slope < 0,
    ,
    drop = FALSE
  ]
  if (nrow(elegibles) == 0) {
    potencia_sugerida <- NA_real_
    criterio_sugerencia <- "No hubo potencias con pendiente negativa"
  } else {
    potencia_sugerida <- elegibles$Power[
      which.max(elegibles$R2_firmado)
    ]
    criterio_sugerencia <- paste0(
      "No se alcanzo R2 objetivo; potencia con mayor R2 firmado ",
      "y pendiente negativa"
    )
  }
}

write.csv(
  tabla,
  file.path(DIRECTORIO_SALIDA, "01_ajuste_topologia_por_potencia.csv"),
  row.names = FALSE
)

resumen <- data.frame(
  elemento = c(
    "muestras",
    "genes",
    "tipo_red",
    "correlacion",
    "maxPOutliers",
    "R2_objetivo",
    "potencia_sugerida_preliminar",
    "criterio_sugerencia"
  ),
  resultado = c(
    nrow(datExpr),
    ncol(datExpr),
    "signed",
    "bicor",
    0.10,
    R2_OBJETIVO,
    potencia_sugerida,
    criterio_sugerencia
  )
)

write.csv(
  resumen,
  file.path(DIRECTORIO_SALIDA, "02_resumen_seleccion_potencia.csv"),
  row.names = FALSE
)

# ------------------------------- GRAFICOS -------------------------------------

crear_graficos <- function(dispositivo = c("pdf", "png")) {
  dispositivo <- match.arg(dispositivo)

  if (dispositivo == "pdf") {
    pdf(
      file.path(DIRECTORIO_SALIDA, "03_seleccion_potencia_WGCNA.pdf"),
      width = 12,
      height = 6
    )
  } else {
    png(
      file.path(DIRECTORIO_SALIDA, "03_seleccion_potencia_WGCNA.png"),
      width = 3600,
      height = 1800,
      res = 300
    )
  }

  par(mfrow = c(1, 2))

  plot(
    tabla$Power,
    tabla$R2_firmado,
    xlab = "Potencia beta",
    ylab = "Ajuste a topologia libre de escala (R2 firmado)",
    type = "n",
    main = "Ajuste a topologia libre de escala",
    ylim = range(c(tabla$R2_firmado, R2_OBJETIVO), finite = TRUE)
  )
  text(
    tabla$Power,
    tabla$R2_firmado,
    labels = tabla$Power,
    col = "#B2182B",
    cex = 0.9
  )
  abline(h = R2_OBJETIVO, col = "#2166AC", lty = 2)
  if (is.finite(potencia_sugerida)) {
    abline(v = potencia_sugerida, col = "grey40", lty = 3)
  }

  plot(
    tabla$Power,
    tabla$mean.k.,
    xlab = "Potencia beta",
    ylab = "Conectividad media",
    type = "n",
    main = "Conectividad media"
  )
  text(
    tabla$Power,
    tabla$mean.k.,
    labels = tabla$Power,
    col = "#2166AC",
    cex = 0.9
  )
  if (is.finite(potencia_sugerida)) {
    abline(v = potencia_sugerida, col = "grey40", lty = 3)
  }

  dev.off()
}

crear_graficos("pdf")
crear_graficos("png")

saveRDS(
  list(
    fit = resultado_sft,
    tabla = tabla,
    potencia_sugerida = potencia_sugerida,
    criterio = criterio_sugerencia,
    configuracion = list(
      networkType = "signed",
      corType = "bicor",
      maxPOutliers = 0.10,
      blockSize = min(TAMANO_BLOQUE, ncol(datExpr))
    )
  ),
  file.path(DIRECTORIO_SALIDA, "seleccion_potencia_WGCNA.rds")
)

capture.output(
  sessionInfo(),
  file = file.path(DIRECTORIO_SALIDA, "sessionInfo_seleccion_potencia.txt")
)

cat("\n============================================================\n")
cat("SELECCION DE POTENCIA FINALIZADA\n")
cat("============================================================\n")
cat("Muestras:", nrow(datExpr), "\n")
cat("Genes:", ncol(datExpr), "\n")
cat("Potencia sugerida preliminar:", potencia_sugerida, "\n")
cat("Criterio:", criterio_sugerencia, "\n")
cat("Resultados:", DIRECTORIO_SALIDA, "\n")
cat("No construya todavia la red hasta revisar los graficos.\n")
cat("============================================================\n")
