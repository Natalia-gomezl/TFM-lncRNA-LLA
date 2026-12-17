#!/usr/bin/env Rscript

# ==============================================================================
# TFM: preparacion de la matriz de entrada para WGCNA
# Cohorte principal: 45 muestras (37 LLA y 8 controles)
#
# Requiere: resultados de scripts/01_expresion_diferencial.R
#
# Este script:
#   1. Recupera el objeto VST guardado por el analisis de expresion diferencial.
#   2. Verifica metadatos, genes, muestras y valores faltantes.
#   3. Remueve el efecto de lote preservando el efecto biologico del grupo.
#   4. Aplica goodSamplesGenes() sin eliminar muestras automaticamente.
#   5. Genera el dendrograma de muestras.
#   6. Exporta la matriz muestras x genes lista para WGCNA.
#
# No construye todavia la red ni selecciona la potencia beta.
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# ----------------------------- CONFIGURACION ----------------------------------

# Ejecutar desde la carpeta raiz del repositorio:
#   Rscript scripts/02_preparar_matriz_WGCNA.R

INSTALAR_PAQUETES <- FALSE

DIRECTORIO_RESULTADOS <- "Resultados_expresion_diferencial"
CARPETA_PRINCIPAL <- file.path(
  DIRECTORIO_RESULTADOS,
  "B_principal_45_muestras"
)

ARCHIVO_VSD <- file.path(
  CARPETA_PRINCIPAL,
  "vsd_modelo_principal.rds"
)

ARCHIVO_ANOTACION <- file.path(
  DIRECTORIO_RESULTADOS,
  "02_anotacion_genes_gencode_v27.csv"
)

DIRECTORIO_SALIDA <- "Resultados_WGCNA/01_matriz_entrada"

# ------------------------------ PAQUETES --------------------------------------

if (INSTALAR_PAQUETES) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  if (!requireNamespace("limma", quietly = TRUE)) {
    BiocManager::install("limma", ask = FALSE, update = FALSE)
  }
  
  #BiocManager::install(
    #c("impute", "preprocessCore"),
    #ask = FALSE,
    #update = FALSE
  #)
  
  #install.packages("WGCNA", dependencies = TRUE)
  
  if (!requireNamespace("WGCNA", quietly = TRUE)) {
    install.packages("WGCNA")
  }
}

paquetes <- c("DESeq2", "limma", "WGCNA")
faltantes <- paquetes[
  !vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)
]

if (length(faltantes) > 0) {
  stop(
    paste0(
      "Faltan los paquetes: ", paste(faltantes, collapse = ", "),
      ". Cambie INSTALAR_PAQUETES a TRUE y ejecute nuevamente."
    )
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(WGCNA)
})

# Evita conflictos con otras funciones y permite paralelizacion segura.
WGCNA::allowWGCNAThreads()

# --------------------------- VALIDAR ARCHIVOS ---------------------------------

if (!file.exists(ARCHIVO_VSD)) {
  stop(
    paste0(
      "No se encontro el objeto VST: ", ARCHIVO_VSD,
      "\nEjecute el script desde la carpeta que contiene ",
      "Resultados_expresion_diferencial."
    )
  )
}

dir.create(DIRECTORIO_SALIDA, recursive = TRUE, showWarnings = FALSE)

# --------------------------- RECUPERAR DATOS ----------------------------------

vsd <- readRDS(ARCHIVO_VSD)
matriz_vst <- assay(vsd)
metadata <- as.data.frame(colData(vsd), check.names = FALSE)

if (!all(c("Group", "Batch") %in% colnames(metadata))) {
  stop("Los metadatos deben contener las columnas Group y Batch.")
}

if (is.null(rownames(metadata)) || any(rownames(metadata) == "")) {
  stop("Los metadatos no tienen identificadores de muestra en sus filas.")
}

if (!identical(colnames(matriz_vst), rownames(metadata))) {
  stop("El orden de las muestras no coincide entre la matriz VST y los metadatos.")
}

metadata$Group <- droplevels(factor(metadata$Group))
metadata$Batch <- droplevels(factor(metadata$Batch))

if (nlevels(metadata$Group) != 2) {
  stop("La columna Group debe contener exactamente dos grupos.")
}

if (anyNA(matriz_vst) || any(!is.finite(matriz_vst))) {
  stop("La matriz VST contiene valores faltantes o no finitos.")
}

if (anyDuplicated(rownames(matriz_vst))) {
  stop("La matriz contiene identificadores de genes duplicados.")
}

# ------------------------- AJUSTE DEL EFECTO DE LOTE --------------------------

# Se preserva el efecto de LLA/control mientras se remueve la variacion lineal
# atribuible al lote. Esta matriz se usara para correlaciones y WGCNA, no para
# volver a ejecutar DESeq2.
diseno_grupo <- model.matrix(~ Group, data = metadata)

matriz_ajustada <- limma::removeBatchEffect(
  matriz_vst,
  batch = metadata$Batch,
  design = diseno_grupo
)

if (!identical(dim(matriz_vst), dim(matriz_ajustada))) {
  stop("La matriz ajustada cambio inesperadamente de dimensiones.")
}

# WGCNA requiere muestras en filas y genes en columnas.
datExpr_inicial <- as.data.frame(
  t(matriz_ajustada),
  check.names = FALSE
)

# ---------------------- AUDITORIA PARA WGCNA ----------------------------------

control_calidad <- WGCNA::goodSamplesGenes(
  datExpr_inicial,
  verbose = 3
)

genes_descartados <- colnames(datExpr_inicial)[!control_calidad$goodGenes]
muestras_descartadas <- rownames(datExpr_inicial)[!control_calidad$goodSamples]

write.csv(
  data.frame(gene_id_version = genes_descartados),
  file.path(DIRECTORIO_SALIDA, "genes_descartados_goodSamplesGenes.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Sample_ID = muestras_descartadas),
  file.path(DIRECTORIO_SALIDA, "muestras_descartadas_goodSamplesGenes.csv"),
  row.names = FALSE
)

# No se eliminan muestras silenciosamente. Si apareciera alguna muestra no apta,
# el script se detiene para que la decision sea revisada antes de continuar.
if (length(muestras_descartadas) > 0) {
  stop(
    paste0(
      "WGCNA identifico muestras no aptas: ",
      paste(muestras_descartadas, collapse = ", "),
      ". Revise el archivo de salida antes de continuar."
    )
  )
}

datExpr <- datExpr_inicial[
  control_calidad$goodSamples,
  control_calidad$goodGenes,
  drop = FALSE
]

if (!identical(rownames(datExpr), rownames(metadata))) {
  stop("El orden final de las muestras no coincide con los metadatos.")
}

# ----------------------- DENDROGRAMA DE MUESTRAS ------------------------------

arbol_muestras <- hclust(
  dist(datExpr),
  method = "average"
)

pdf(
  file.path(DIRECTORIO_SALIDA, "01_dendrograma_muestras_WGCNA.pdf"),
  width = 12,
  height = 7
)
par(mar = c(5, 4, 4, 2) + 0.1)
plot(
  arbol_muestras,
  main = "Agrupamiento de muestras para WGCNA",
  xlab = "Muestras",
  sub = "Matriz VST ajustada por lote; se preservo el efecto del grupo",
  cex = 0.75,
  hang = -1
)
dev.off()

png(
  file.path(DIRECTORIO_SALIDA, "01_dendrograma_muestras_WGCNA.png"),
  width = 3600,
  height = 2100,
  res = 300
)
par(mar = c(5, 4, 4, 2) + 0.1)
plot(
  arbol_muestras,
  main = "Agrupamiento de muestras para WGCNA",
  xlab = "Muestras",
  sub = "Matriz VST ajustada por lote; se preservo el efecto del grupo",
  cex = 0.75,
  hang = -1
)
dev.off()

# ----------------------------- EXPORTACIONES ---------------------------------

metadata$Sample_ID_WGCNA <- rownames(metadata)
metadata_salida <- metadata[, c(
  "Sample_ID_WGCNA",
  setdiff(colnames(metadata), "Sample_ID_WGCNA")
), drop = FALSE]

write.csv(
  metadata_salida,
  file.path(DIRECTORIO_SALIDA, "02_metadata_WGCNA.csv"),
  row.names = FALSE
)

# Archivo de consulta humana. El RDS es preferible para continuar el analisis.
write.csv(
  data.frame(Sample_ID = rownames(datExpr), datExpr, check.names = FALSE),
  file.path(DIRECTORIO_SALIDA, "03_matriz_WGCNA_muestras_por_genes.csv"),
  row.names = FALSE
)

# Guardar tambien la matriz genes x muestras para trazabilidad.
write.csv(
  data.frame(
    gene_id_version = rownames(matriz_ajustada),
    matriz_ajustada,
    check.names = FALSE
  ),
  file.path(DIRECTORIO_SALIDA, "04_matriz_VST_ajustada_genes_por_muestras.csv"),
  row.names = FALSE
)

# Anotacion correspondiente a los genes que entran en WGCNA.
if (file.exists(ARCHIVO_ANOTACION)) {
  anotacion <- read.csv(
    ARCHIVO_ANOTACION,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if ("gene_id_version" %in% colnames(anotacion)) {
    anotacion_wgcna <- anotacion[
      match(colnames(datExpr), anotacion$gene_id_version),
      ,
      drop = FALSE
    ]
    write.csv(
      anotacion_wgcna,
      file.path(DIRECTORIO_SALIDA, "05_anotacion_genes_WGCNA.csv"),
      row.names = FALSE
    )
  } else {
    warning("La anotacion no contiene la columna gene_id_version.")
  }
} else {
  warning("No se encontro el archivo de anotacion; la matriz si fue creada.")
}

resumen <- data.frame(
  elemento = c(
    "muestras_iniciales",
    "genes_iniciales",
    "muestras_finales",
    "genes_finales",
    "muestras_LLA",
    "muestras_control",
    "genes_descartados_goodSamplesGenes",
    "transformacion",
    "ajuste_lote",
    "orientacion_matriz_WGCNA"
  ),
  resultado = c(
    nrow(datExpr_inicial),
    ncol(datExpr_inicial),
    nrow(datExpr),
    ncol(datExpr),
    sum(metadata$Group == "ALL"),
    sum(metadata$Group == "Control"),
    length(genes_descartados),
    "VST",
    "removeBatchEffect preservando Group",
    "muestras en filas; genes en columnas"
  )
)

write.csv(
  resumen,
  file.path(DIRECTORIO_SALIDA, "06_resumen_preparacion_WGCNA.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    datExpr = datExpr,
    metadata = metadata,
    anotacion = if (exists("anotacion_wgcna")) anotacion_wgcna else NULL,
    arbol_muestras = arbol_muestras,
    genes_descartados = genes_descartados
  ),
  file.path(DIRECTORIO_SALIDA, "matriz_entrada_WGCNA.rds")
)

capture.output(
  sessionInfo(),
  file = file.path(DIRECTORIO_SALIDA, "sessionInfo_preparacion_WGCNA.txt")
)

cat("\n============================================================\n")
cat("MATRIZ DE ENTRADA PARA WGCNA PREPARADA CORRECTAMENTE\n")
cat("============================================================\n")
cat("Muestras:", nrow(datExpr), "\n")
cat("Genes:", ncol(datExpr), "\n")
cat("Carpeta de resultados:", DIRECTORIO_SALIDA, "\n")
cat("Objeto para el siguiente paso: matriz_entrada_WGCNA.rds\n")
cat("Revise primero el dendrograma antes de construir la red.\n")
cat("============================================================\n")
