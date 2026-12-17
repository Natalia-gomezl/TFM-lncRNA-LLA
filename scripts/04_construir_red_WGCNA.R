#!/usr/bin/env Rscript

# ==============================================================================
# TFM: construccion de la red WGCNA y deteccion de modulos
#
# Entrada:
#   matriz_entrada_WGCNA.rds (generada por scripts/02_preparar_matriz_WGCNA.R)
#
# Parametros principales (coherentes con la seleccion de potencia):
#   - red signed, TOM signed
#   - correlacion bicor con maxPOutliers = 0.10
#   - beta = 12 (primera potencia en la meseta: R2 firmado = 0.871)
#   - un solo bloque con todos los genes (~16.600)
#
# Salidas:
#   - asignacion de cada gen a un modulo (color)
#   - tamano de cada modulo
#   - eigengenes de modulo por muestra
#   - conectividad de modulo (kME) y genes hub preliminares
#   - dendrograma de genes con colores de modulo
#   - dendrograma de eigengenes
#
# No calcula todavia la asociacion modulo-rasgo (paso 4).
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# ----------------------------- CONFIGURACION ----------------------------------

POTENCIA_BETA <- 12

CANDIDATOS_ENTRADA <- c(
  file.path("Resultados_WGCNA", "01_matriz_entrada", "matriz_entrada_WGCNA.rds"),
  "matriz_entrada_WGCNA.rds"
)

DIRECTORIO_SALIDA <- file.path("Resultados_WGCNA", "03_red_modulos")

# Parametros de deteccion de modulos (valores habituales de WGCNA)
TAMANO_MINIMO_MODULO <- 30     # genes minimos por modulo
DEEP_SPLIT           <- 2      # sensibilidad del corte (0-4)
ALTURA_FUSION        <- 0.25   # fusiona modulos con eigengenes correlacionados > 0.75
MAX_POUTLIERS        <- 0.10
MAXIMO_HILOS         <- 4
N_HUBS_POR_MODULO    <- 10

# Un solo bloque si los genes caben; evita dividir la red artificialmente.
TAMANO_BLOQUE_MAXIMO <- 20000

# ------------------------------ PAQUETES --------------------------------------

if (!requireNamespace("WGCNA", quietly = TRUE)) {
  stop("No se encontro WGCNA. Active el entorno con: conda activate wgcna")
}

suppressPackageStartupMessages(library(WGCNA))

# Evita que otras librerias sobrescriban cor() de WGCNA.
cor <- WGCNA::cor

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
      paste(normalizePath(CANDIDATOS_ENTRADA, mustWork = FALSE), collapse = "\n")
    )
  )
}

ARCHIVO_ENTRADA <- CANDIDATOS_ENTRADA[which(existe)[1]]
dir.create(DIRECTORIO_SALIDA, recursive = TRUE, showWarnings = FALSE)

cat("Archivo de entrada: ", ARCHIVO_ENTRADA, "\n", sep = "")
cat("Hilos utilizados: ", n_hilos, "\n", sep = "")
cat("Potencia beta: ", POTENCIA_BETA, "\n", sep = "")

# ------------------------------ CARGAR DATOS ----------------------------------

entrada <- readRDS(ARCHIVO_ENTRADA)

if (!is.list(entrada) || !"datExpr" %in% names(entrada)) {
  stop("El RDS no contiene el objeto datExpr esperado.")
}

datExpr  <- as.data.frame(entrada$datExpr, check.names = FALSE)
metadata <- entrada$metadata
anotacion <- entrada$anotacion

if (anyNA(datExpr) || any(!is.finite(as.matrix(datExpr)))) {
  stop("La matriz contiene valores faltantes o no finitos.")
}

if (!is.null(metadata) && !identical(rownames(datExpr), rownames(metadata))) {
  stop("El orden de las muestras no coincide entre datExpr y metadata.")
}

cat("Muestras: ", nrow(datExpr), " | Genes: ", ncol(datExpr), "\n", sep = "")

# --------------------------- CONSTRUIR LA RED ---------------------------------

set.seed(123)
inicio <- Sys.time()

red <- WGCNA::blockwiseModules(
  datExpr,
  power             = POTENCIA_BETA,
  networkType       = "signed",
  TOMType           = "signed",
  corType           = "bicor",
  maxPOutliers      = MAX_POUTLIERS,
  maxBlockSize      = TAMANO_BLOQUE_MAXIMO,
  minModuleSize     = TAMANO_MINIMO_MODULO,
  deepSplit         = DEEP_SPLIT,
  mergeCutHeight    = ALTURA_FUSION,
  pamRespectsDendro = FALSE,
  numericLabels     = TRUE,
  saveTOMs          = TRUE,
  saveTOMFileBase   = file.path(DIRECTORIO_SALIDA, paste0("TOM_beta", POTENCIA_BETA)),
  nThreads          = n_hilos,
  verbose           = 3
)

fin <- Sys.time()
cat("\nTiempo de construccion de la red: ",
    round(as.numeric(difftime(fin, inicio, units = "mins")), 1), " minutos\n", sep = "")

# --------------------------- MODULOS Y COLORES --------------------------------

etiquetas_modulo <- red$colors
colores_modulo   <- WGCNA::labels2colors(etiquetas_modulo)
names(colores_modulo) <- colnames(datExpr)

tamanos <- as.data.frame(table(colores_modulo), stringsAsFactors = FALSE)
colnames(tamanos) <- c("modulo", "n_genes")
tamanos <- tamanos[order(-tamanos$n_genes), ]

cat("\nModulos detectados (sin contar grey): ",
    sum(tamanos$modulo != "grey"), "\n", sep = "")
cat("Genes sin asignar (grey): ",
    sum(colores_modulo == "grey"), "\n", sep = "")

write.csv(
  tamanos,
  file.path(DIRECTORIO_SALIDA, "01_tamano_modulos.csv"),
  row.names = FALSE
)

# ------------------------------ EIGENGENES ------------------------------------

MEs <- WGCNA::moduleEigengenes(datExpr, colors = colores_modulo)$eigengenes
MEs <- WGCNA::orderMEs(MEs)
rownames(MEs) <- rownames(datExpr)

write.csv(
  data.frame(Sample_ID = rownames(MEs), MEs, check.names = FALSE),
  file.path(DIRECTORIO_SALIDA, "02_eigengenes_modulo_por_muestra.csv"),
  row.names = FALSE
)

# ------------------------ CONECTIVIDAD DE MODULO (kME) ------------------------

kME <- WGCNA::signedKME(
  datExpr,
  MEs,
  outputColumnName = "kME_",
  corFnc = "bicor",
  corOptions = paste0("use = 'p', maxPOutliers = ", MAX_POUTLIERS)
)
rownames(kME) <- colnames(datExpr)

# kME de cada gen en su propio modulo
kME_propio <- vapply(
  seq_along(colores_modulo),
  function(i) {
    col <- paste0("kME_", colores_modulo[i])
    if (col %in% colnames(kME)) kME[i, col] else NA_real_
  },
  numeric(1)
)

tabla_genes <- data.frame(
  gene_id_version = colnames(datExpr),
  modulo          = colores_modulo,
  etiqueta_numerica = etiquetas_modulo,
  kME_modulo_propio = kME_propio,
  check.names = FALSE
)

if (!is.null(anotacion) && "gene_id_version" %in% colnames(anotacion)) {
  anot <- anotacion[match(tabla_genes$gene_id_version, anotacion$gene_id_version), , drop = FALSE]
  anot$gene_id_version <- NULL
  tabla_genes <- cbind(tabla_genes, anot)
}

# Clasificacion lncRNA / mRNA segun el biotipo de GENCODE (objetivos 2 y 5)
BIOTIPOS_LNCRNA <- tolower(c(
  "lncRNA", "lincRNA", "antisense", "antisense_RNA", "sense_intronic",
  "sense_overlapping", "processed_transcript", "3prime_overlapping_ncRNA",
  "bidirectional_promoter_lncRNA", "macro_lncRNA", "non_coding"
))

col_biotipo <- intersect(
  c("gene_type", "gene_biotype", "biotype", "Biotype", "GeneType", "gene_type_simplificado"),
  colnames(tabla_genes)
)[1]

if (!is.na(col_biotipo)) {
  biotipo <- tolower(as.character(tabla_genes[[col_biotipo]]))
  tabla_genes$clase_RNA <- ifelse(
    biotipo == "protein_coding", "mRNA",
    ifelse(biotipo %in% BIOTIPOS_LNCRNA, "lncRNA", "otro")
  )
  cat("Columna de biotipo usada: ", col_biotipo, "\n", sep = "")
  print(table(tabla_genes$clase_RNA))
} else {
  tabla_genes$clase_RNA <- NA_character_
  warning("No se encontro columna de biotipo; no se clasificaran lncRNA/mRNA.")
}

tabla_genes_kME <- cbind(tabla_genes, kME, check.names = FALSE)

write.csv(
  tabla_genes_kME,
  file.path(DIRECTORIO_SALIDA, "03_genes_modulos_kME.csv"),
  row.names = FALSE
)

# Genes hub preliminares: mayor kME dentro de su propio modulo
modulos_reales <- setdiff(unique(colores_modulo), "grey")

hubs <- do.call(rbind, lapply(modulos_reales, function(m) {
  sub <- tabla_genes[tabla_genes$modulo == m, , drop = FALSE]
  sub <- sub[order(-sub$kME_modulo_propio), , drop = FALSE]
  head(sub, N_HUBS_POR_MODULO)
}))

write.csv(
  hubs,
  file.path(DIRECTORIO_SALIDA, "04_genes_hub_preliminares.csv"),
  row.names = FALSE
)

# Composicion de cada modulo (lncRNA / mRNA / otro) y lncRNA hub
if (!all(is.na(tabla_genes$clase_RNA))) {
  composicion <- as.data.frame.matrix(
    table(tabla_genes$modulo, tabla_genes$clase_RNA)
  )
  composicion <- data.frame(
    modulo = rownames(composicion),
    composicion,
    total = rowSums(composicion),
    check.names = FALSE
  )
  composicion <- composicion[order(-composicion$total), ]

  write.csv(
    composicion,
    file.path(DIRECTORIO_SALIDA, "04b_composicion_lncRNA_mRNA_por_modulo.csv"),
    row.names = FALSE
  )

  hubs_lnc <- do.call(rbind, lapply(modulos_reales, function(m) {
    sub <- tabla_genes[tabla_genes$modulo == m & tabla_genes$clase_RNA == "lncRNA", , drop = FALSE]
    sub <- sub[order(-sub$kME_modulo_propio), , drop = FALSE]
    head(sub, N_HUBS_POR_MODULO)
  }))

  write.csv(
    hubs_lnc,
    file.path(DIRECTORIO_SALIDA, "04c_lncRNA_hub_preliminares.csv"),
    row.names = FALSE
  )
}

# ------------------------------- GRAFICOS -------------------------------------

graficar_dendrograma_genes <- function() {
  for (b in seq_along(red$dendrograms)) {
    genes_bloque <- red$blockGenes[[b]]
    WGCNA::plotDendroAndColors(
      red$dendrograms[[b]],
      colores_modulo[genes_bloque],
      groupLabels = "Modulos",
      dendroLabels = FALSE,
      hang = 0.03,
      addGuide = TRUE,
      guideHang = 0.05,
      main = paste0("Dendrograma de genes y modulos (beta = ", POTENCIA_BETA,
                    if (length(red$dendrograms) > 1) paste0(", bloque ", b) else "", ")")
    )
  }
}

pdf(file.path(DIRECTORIO_SALIDA, "05_dendrograma_genes_modulos.pdf"), width = 12, height = 7)
graficar_dendrograma_genes()
dev.off()

png(file.path(DIRECTORIO_SALIDA, "05_dendrograma_genes_modulos.png"),
    width = 3600, height = 2100, res = 300)
graficar_dendrograma_genes()
dev.off()

graficar_eigengenes <- function() {
  if (ncol(MEs) < 2) {
    plot.new()
    text(0.5, 0.5, "Menos de dos modulos: no se puede agrupar eigengenes")
    return(invisible(NULL))
  }
  arbol_ME <- hclust(as.dist(1 - WGCNA::cor(MEs)), method = "average")
  par(mar = c(2, 4, 3, 1))
  plot(
    arbol_ME,
    main = "Agrupamiento de eigengenes de modulo",
    xlab = "", sub = "",
    ylab = "1 - correlacion"
  )
  abline(h = ALTURA_FUSION, col = "#B2182B", lty = 2)
}

pdf(file.path(DIRECTORIO_SALIDA, "06_dendrograma_eigengenes.pdf"), width = 10, height = 6)
graficar_eigengenes()
dev.off()

png(file.path(DIRECTORIO_SALIDA, "06_dendrograma_eigengenes.png"),
    width = 3000, height = 1800, res = 300)
graficar_eigengenes()
dev.off()

# ----------------------------- EXPORTACIONES ---------------------------------

resumen <- data.frame(
  elemento = c(
    "muestras", "genes", "potencia_beta", "tipo_red", "tipo_TOM",
    "correlacion", "maxPOutliers", "minModuleSize", "deepSplit",
    "mergeCutHeight", "numero_bloques", "modulos_sin_grey",
    "genes_grey", "tiempo_minutos"
  ),
  resultado = c(
    nrow(datExpr), ncol(datExpr), POTENCIA_BETA, "signed", "signed",
    "bicor", MAX_POUTLIERS, TAMANO_MINIMO_MODULO, DEEP_SPLIT,
    ALTURA_FUSION, length(red$dendrograms), length(modulos_reales),
    sum(colores_modulo == "grey"),
    round(as.numeric(difftime(fin, inicio, units = "mins")), 1)
  )
)

write.csv(
  resumen,
  file.path(DIRECTORIO_SALIDA, "07_resumen_red_WGCNA.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    red = red,
    colores_modulo = colores_modulo,
    etiquetas_modulo = etiquetas_modulo,
    MEs = MEs,
    kME = kME,
    tabla_genes = tabla_genes,
    datExpr = datExpr,
    metadata = metadata,
    anotacion = anotacion,
    configuracion = list(
      power = POTENCIA_BETA, networkType = "signed", TOMType = "signed",
      corType = "bicor", maxPOutliers = MAX_POUTLIERS,
      minModuleSize = TAMANO_MINIMO_MODULO, deepSplit = DEEP_SPLIT,
      mergeCutHeight = ALTURA_FUSION
    )
  ),
  file.path(DIRECTORIO_SALIDA, "red_modulos_WGCNA.rds")
)

capture.output(
  sessionInfo(),
  file = file.path(DIRECTORIO_SALIDA, "sessionInfo_red_WGCNA.txt")
)

cat("\n============================================================\n")
cat("RED WGCNA CONSTRUIDA CORRECTAMENTE\n")
cat("============================================================\n")
cat("Muestras:", nrow(datExpr), "\n")
cat("Genes:", ncol(datExpr), "\n")
cat("Potencia beta:", POTENCIA_BETA, "\n")
cat("Modulos (sin grey):", length(modulos_reales), "\n")
cat("Genes sin asignar (grey):", sum(colores_modulo == "grey"), "\n")
cat("Resultados:", DIRECTORIO_SALIDA, "\n")
cat("Siguiente paso: asociacion modulo-rasgo (paso 4).\n")
cat("============================================================\n")
