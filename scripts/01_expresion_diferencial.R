#!/usr/bin/env Rscript

# ==============================================================================
# TFM: expresion diferencial de lncRNA y mRNA en leucemia linfoblastica aguda
# Cohorte: 40 LLA y 10 controles
# Referencia: NCBI GRCh38Decoy, anotacion Ensembl 91 compatible con GENCODE v27
#
# El script realiza:
#   1. Lectura y validacion de las 50 tablas de conteo.
#   2. Integracion con grupo, lote y metricas de control de calidad.
#   3. Anotacion de genes con GENCODE v27.
#   4. Clasificacion de genes como lncRNA, mRNA u otros.
#   5. PCA, PERMANOVA, dispersion y evaluacion del efecto de lote.
#   6. Expresion diferencial con DESeq2, ajustando por lote.
#   7. Volcano etiquetado y heatmap balanceado de lncRNA.
#   8. Analisis completo, principal depurado y sensibilidad en lotes 3 y 4.
#
# IMPORTANTE:
# - No cambie los nombres de las muestras dentro de los archivos.
# - Ejecute el script desde la carpeta raiz del repositorio:
#     Rscript scripts/01_expresion_diferencial.R
# - Los datos de entrada NO se incluyen en el repositorio (ver datos/README.md).
# - La primera vez, cambie INSTALAR_PAQUETES a TRUE. Despues vuelva a FALSE.
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

# ----------------------------- CONFIGURACION ----------------------------------

INSTALAR_PAQUETES <- FALSE

ARCHIVO_ZIP <- file.path("datos", "tablas_conteo.zip")
ARCHIVO_METADATA <- file.path("datos", "QC_RNAseq.xlsx")
DIRECTORIO_CONTEOS <- file.path("datos", "tablas_conteo")
DIRECTORIO_SALIDA <- "Resultados_expresion_diferencial"

# Muestras identificadas como atipicas por asignacion, direccionalidad y PCA.
# Se conservan en el analisis exploratorio de 50 muestras y se retiran solamente
# del analisis principal y del analisis de sensibilidad.
MUESTRAS_ALERTA <- c("CTR7", "CTR10", "LLA12", "LLA45", "LLA62")

# Colores y etiquetas de los grupos en las figuras (iguales en todo el TFM).
# En los datos el grupo de casos se llama "ALL"; en las figuras se rotula "LLA".
COLORES_GRUPO <- c("Control" = "#4D4D4D", "ALL" = "#B2182B")
ETIQUETAS_GRUPO <- c("Control" = "Control", "ALL" = "LLA")

# Criterios principales. Pueden citarse en Metodos.
CONTEO_MINIMO <- 10L
MUESTRAS_MINIMAS <- 5L
ALPHA <- 0.05
LFC_MINIMO <- 1

URL_GTF_COMPLETO <- paste0(
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_27/",
  "gencode.v27.annotation.gtf.gz"
)
URL_GTF_LNCRNA <- paste0(
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_27/",
  "gencode.v27.long_noncoding_RNAs.gtf.gz"
)

# ------------------------------ PAQUETES --------------------------------------

paquetes_cran <- c(
  "readxl", "dplyr", "tibble", "ggplot2", "ggrepel", "pheatmap",
  "scales", "vegan"
)
paquetes_bioc <- c("DESeq2", "rtracklayer", "apeglm", "limma")

if (INSTALAR_PAQUETES) {
  faltantes_cran <- paquetes_cran[!vapply(paquetes_cran, requireNamespace,
                                          logical(1), quietly = TRUE)]
  if (length(faltantes_cran) > 0) {
    install.packages(faltantes_cran, repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  faltantes_bioc <- paquetes_bioc[!vapply(paquetes_bioc, requireNamespace,
                                          logical(1), quietly = TRUE)]
  if (length(faltantes_bioc) > 0) {
    BiocManager::install(faltantes_bioc, ask = FALSE, update = FALSE)
  }
}

paquetes_requeridos <- c(paquetes_cran, paquetes_bioc)
faltantes <- paquetes_requeridos[!vapply(paquetes_requeridos, requireNamespace,
                                         logical(1), quietly = TRUE)]
if (length(faltantes) > 0) {
  stop(
    "Faltan paquetes: ", paste(faltantes, collapse = ", "),
    "\nCambie INSTALAR_PAQUETES <- TRUE, ejecute una vez y vuelva a FALSE."
  )
}

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(vegan)
  library(DESeq2)
  library(rtracklayer)
  library(apeglm)
  library(limma)
})

dir.create(DIRECTORIO_SALIDA, recursive = TRUE, showWarnings = FALSE)

mensaje <- function(...) {
  cat(format(Sys.time(), "%H:%M:%S"), "-", ..., "\n")
}

quitar_version_ensembl <- function(x) sub("\\.[0-9]+$", "", x)

guardar_csv <- function(x, archivo) {
  write.csv(x, archivo, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

# --------------------------- LOCALIZAR ARCHIVOS -------------------------------

if (!dir.exists(DIRECTORIO_CONTEOS)) {
  if (!file.exists(ARCHIVO_ZIP)) {
    stop(
      "No se encontro el directorio de conteos ni el ZIP.\n",
      "Revise ARCHIVO_ZIP y DIRECTORIO_CONTEOS al inicio del script."
    )
  }
  mensaje("Extrayendo tablas de conteo...")
  dir.create(file.path("datos", "extraidos"), showWarnings = FALSE)
  unzip(ARCHIVO_ZIP, exdir = file.path("datos", "extraidos"))
  candidatos <- list.dirs(file.path("datos", "extraidos"), recursive = TRUE, full.names = TRUE)
  candidatos <- candidatos[
    vapply(candidatos, function(x) {
      length(list.files(x, pattern = "\\.counts\\.genes$")) > 0
    }, logical(1))
  ]
  if (length(candidatos) != 1) {
    stop("No fue posible identificar de manera unica la carpeta de conteos.")
  }
  DIRECTORIO_CONTEOS <- candidatos[1]
}

if (!file.exists(ARCHIVO_METADATA)) {
  stop("No se encontro el archivo de metadatos/QC: ", ARCHIVO_METADATA)
}

archivos_conteo <- list.files(
  DIRECTORIO_CONTEOS,
  pattern = "\\.counts\\.genes$",
  full.names = TRUE,
  recursive = TRUE
)

if (length(archivos_conteo) != 50) {
  stop("Se esperaban 50 tablas de conteo y se encontraron ",
       length(archivos_conteo), ".")
}

nombres_muestras <- sub("\\.counts\\.genes$", "", basename(archivos_conteo))
if (anyDuplicated(nombres_muestras)) {
  stop("Existen nombres de muestra duplicados en los archivos de conteo.")
}
names(archivos_conteo) <- nombres_muestras
archivos_conteo <- archivos_conteo[order(names(archivos_conteo))]

# ------------------------------ METADATOS -------------------------------------

mensaje("Leyendo metadatos y control de calidad...")
metadata <- readxl::read_excel(ARCHIVO_METADATA, sheet = "QC RNA-seq")

columnas_esperadas <- c(
  "Sample ID", "Group", "Batch", "Number of Reads", "Read Length",
  "% Abundant", "% Aligned", "Median CV Coverage Uniformity", "% Stranded"
)
columnas_faltantes <- setdiff(columnas_esperadas, names(metadata))
if (length(columnas_faltantes) > 0) {
  stop(
    "Faltan columnas en el Excel: ",
    paste(columnas_faltantes, collapse = ", ")
  )
}

metadata <- metadata[, columnas_esperadas]
names(metadata) <- c(
  "Sample_ID", "Group", "Batch", "Number_of_Reads", "Read_Length",
  "Pct_Abundant", "Pct_Aligned", "Coverage_Uniformity",
  "Pct_Stranded_reported"
)

metadata <- metadata |>
  dplyr::filter(Group %in% c("Control", "ALL")) |>
  dplyr::mutate(
    Sample_ID = as.character(Sample_ID),
    Group = factor(Group, levels = c("Control", "ALL")),
    Batch = factor(Batch)
  )

# DESeq2 requiere que los nombres de las filas del metadata sean los nombres
# de las muestras. Se convierte a data.frame porque los tibbles no conservan
# rownames de forma fiable.
metadata <- as.data.frame(metadata)

if (nrow(metadata) != 50) stop("El Excel debe contener 50 muestras validas.")
if (anyDuplicated(metadata$Sample_ID)) stop("Hay muestras duplicadas en el Excel.")

faltan_en_conteos <- setdiff(metadata$Sample_ID, names(archivos_conteo))
faltan_en_metadata <- setdiff(names(archivos_conteo), metadata$Sample_ID)
if (length(faltan_en_conteos) > 0 || length(faltan_en_metadata) > 0) {
  stop(
    "Los nombres del Excel y de las tablas no coinciden.\n",
    "Faltan en conteos: ", paste(faltan_en_conteos, collapse = ", "), "\n",
    "Faltan en metadata: ", paste(faltan_en_metadata, collapse = ", ")
  )
}

# Mantener el mismo orden en metadata y matriz.
metadata <- metadata[match(names(archivos_conteo), metadata$Sample_ID), ]
rownames(metadata) <- metadata$Sample_ID

# -------------------------- MATRIZ DE CONTEOS ---------------------------------

mensaje("Leyendo y validando las 50 tablas de conteo...")

leer_conteo <- function(archivo) {
  x <- read.delim(
    archivo,
    header = FALSE,
    col.names = c("gene_id", "count"),
    colClasses = c("character", "numeric"),
    check.names = FALSE
  )
  if (ncol(x) != 2 || nrow(x) == 0) stop("Archivo invalido: ", archivo)
  if (anyDuplicated(x$gene_id)) stop("Genes duplicados en: ", archivo)
  if (any(is.na(x$count)) || any(x$count < 0) || any(x$count %% 1 != 0)) {
    stop("Conteos invalidos en: ", archivo)
  }
  x
}

lista_conteos <- lapply(archivos_conteo, leer_conteo)
genes_referencia <- lista_conteos[[1]]$gene_id

orden_identico <- vapply(
  lista_conteos,
  function(x) identical(x$gene_id, genes_referencia),
  logical(1)
)
if (!all(orden_identico)) {
  stop("No todos los archivos tienen los mismos genes en el mismo orden.")
}

matriz_completa <- do.call(cbind, lapply(lista_conteos, `[[`, "count"))
rownames(matriz_completa) <- genes_referencia
colnames(matriz_completa) <- names(lista_conteos)
storage.mode(matriz_completa) <- "integer"

filas_especiales <- intersect(c("no_feature", "ambiguous"),
                              rownames(matriz_completa))
if (length(filas_especiales) != 2) {
  stop("No se encontraron las filas no_feature y ambiguous.")
}

matriz_genes <- matriz_completa[
  !rownames(matriz_completa) %in% filas_especiales,
  , drop = FALSE
]

qc_conteos <- data.frame(
  Sample_ID = colnames(matriz_genes),
  Assigned = colSums(matriz_genes),
  No_feature = as.numeric(matriz_completa["no_feature", ]),
  Ambiguous = as.numeric(matriz_completa["ambiguous", ]),
  Genes_detected = colSums(matriz_genes > 0),
  check.names = FALSE
) |>
  dplyr::mutate(
    Counted_total = Assigned + No_feature + Ambiguous,
    Pct_assigned = Assigned / Counted_total,
    Pct_no_feature = No_feature / Counted_total,
    QC_status = ifelse(Sample_ID %in% MUESTRAS_ALERTA, "Alerta", "Conservar")
  ) |>
  dplyr::left_join(as.data.frame(metadata), by = "Sample_ID")

guardar_csv(qc_conteos, file.path(DIRECTORIO_SALIDA,
                                  "01_control_calidad_conteos.csv"))

pdf(file.path(DIRECTORIO_SALIDA, "01_porcentaje_asignado_por_muestra.pdf"),
    width = 12, height = 7)
print(
  ggplot(qc_conteos,
         aes(x = reorder(Sample_ID, Pct_assigned), y = Pct_assigned,
             fill = QC_status)) +
    geom_col() +
    coord_flip() +
    facet_wrap(~ Group, scales = "free_y", ncol = 2,
               labeller = as_labeller(ETIQUETAS_GRUPO)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    scale_fill_manual(values = c("Conservar" = "#4472C4", "Alerta" = "#C00000")) +
    labs(x = "Muestra", y = "Lecturas asignadas a genes",
         fill = "Evaluacion", title = "Asignacion de lecturas por muestra") +
    theme_bw(base_size = 11)
)
dev.off()

# ---------------------------- ANOTACION GENCODE -------------------------------

mensaje("Preparando anotacion GENCODE v27...")
dir.create(file.path(DIRECTORIO_SALIDA, "anotacion"), showWarnings = FALSE)
gtf_completo <- file.path(DIRECTORIO_SALIDA, "anotacion",
                          "gencode.v27.annotation.gtf.gz")
gtf_lncrna <- file.path(DIRECTORIO_SALIDA, "anotacion",
                        "gencode.v27.long_noncoding_RNAs.gtf.gz")

if (!file.exists(gtf_completo)) {
  mensaje("Descargando anotacion completa GENCODE v27...")
  download.file(URL_GTF_COMPLETO, gtf_completo, mode = "wb", quiet = FALSE)
}
if (!file.exists(gtf_lncrna)) {
  mensaje("Descargando anotacion de lncRNA GENCODE v27...")
  download.file(URL_GTF_LNCRNA, gtf_lncrna, mode = "wb", quiet = FALSE)
}

gtf <- import(gtf_completo)
gtf <- gtf[gtf$type == "gene"]
anotacion <- data.frame(
  gene_id_original_gtf = as.character(gtf$gene_id),
  gene_id = quitar_version_ensembl(as.character(gtf$gene_id)),
  gene_name = as.character(gtf$gene_name),
  gene_type = as.character(gtf$gene_type),
  stringsAsFactors = FALSE
) |>
  dplyr::distinct(gene_id, .keep_all = TRUE)

gtf_lnc <- import(gtf_lncrna)
gtf_lnc <- gtf_lnc[gtf_lnc$type == "gene"]
ids_lncrna <- unique(quitar_version_ensembl(as.character(gtf_lnc$gene_id)))

anotacion <- anotacion |>
  dplyr::mutate(
    clase = case_when(
      gene_id %in% ids_lncrna ~ "lncRNA",
      gene_type == "protein_coding" ~ "mRNA",
      TRUE ~ "otro"
    )
  )

mapa_conteos <- data.frame(
  gene_id_version = rownames(matriz_genes),
  gene_id = quitar_version_ensembl(rownames(matriz_genes)),
  stringsAsFactors = FALSE
) |>
  dplyr::left_join(anotacion, by = "gene_id")

if (anyDuplicated(mapa_conteos$gene_id)) {
  stop("Al retirar versiones aparecieron identificadores Ensembl duplicados.")
}

guardar_csv(mapa_conteos,
            file.path(DIRECTORIO_SALIDA, "02_anotacion_genes_gencode_v27.csv"))

resumen_anotacion <- mapa_conteos |>
  dplyr::count(clase, name = "numero_genes")
guardar_csv(resumen_anotacion,
            file.path(DIRECTORIO_SALIDA, "02_resumen_anotacion.csv"))

# Conservar solamente los genes pertinentes a los objetivos del TFM.
genes_objetivo <- mapa_conteos$gene_id_version[
  mapa_conteos$clase %in% c("lncRNA", "mRNA")
]
matriz_objetivo <- matriz_genes[genes_objetivo, , drop = FALSE]

# ------------------------- FUNCIONES DE ANALISIS ------------------------------

validar_diseno <- function(meta) {
  mm <- model.matrix(~ Batch + Group, data = meta)
  if (qr(mm)$rank < ncol(mm)) {
    stop("El diseno ~ Batch + Group no tiene rango completo en este subconjunto.")
  }
}

agregar_anotacion <- function(tabla) {
  tabla |>
    dplyr::mutate(
      gene_id_version = rownames(tabla),
      gene_id = quitar_version_ensembl(gene_id_version)
    ) |>
    dplyr::left_join(
      mapa_conteos |>
        dplyr::select(gene_id, gene_name, gene_type, clase),
      by = "gene_id"
    ) |>
    dplyr::select(gene_id_version, gene_id, gene_name, gene_type, clase,
                  dplyr::everything())
}

crear_volcan <- function(resultados, archivo, titulo, n_etiquetas = 0L) {
  plot_df <- resultados |>
    dplyr::mutate(
      menos_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
      categoria = case_when(
        !is.na(padj) & padj < ALPHA & log2FoldChange >= LFC_MINIMO ~ "Aumentado",
        !is.na(padj) & padj < ALPHA & log2FoldChange <= -LFC_MINIMO ~ "Disminuido",
        TRUE ~ "No significativo"
      )
    )

  etiquetados <- plot_df[0, , drop = FALSE]
  if (n_etiquetas > 0) {
    top_aumentados <- plot_df |>
      dplyr::filter(
        categoria == "Aumentado",
        !is.na(gene_name),
        gene_name != ""
      ) |>
      dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange))) |>
      dplyr::slice_head(n = n_etiquetas)

    top_disminuidos <- plot_df |>
      dplyr::filter(
        categoria == "Disminuido",
        !is.na(gene_name),
        gene_name != ""
      ) |>
      dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange))) |>
      dplyr::slice_head(n = n_etiquetas)

    etiquetados <- dplyr::bind_rows(top_aumentados, top_disminuidos)
  }

  g <- ggplot(plot_df, aes(log2FoldChange, menos_log10_padj,
                           color = categoria)) +
    geom_point(alpha = 0.55, size = 1.2) +
    geom_vline(xintercept = c(-LFC_MINIMO, LFC_MINIMO), linetype = 2,
               color = "grey45") +
    geom_hline(yintercept = -log10(ALPHA), linetype = 2, color = "grey45") +
    scale_color_manual(values = c(
      "Aumentado" = "#B2182B",
      "Disminuido" = "#2166AC",
      "No significativo" = "grey70"
    )) +
    labs(title = titulo, x = "log2 fold change (LLA vs control)",
         y = "-log10(FDR)", color = "Resultado") +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")

  if (nrow(etiquetados) > 0) {
    g <- g +
      geom_point(
        data = etiquetados,
        aes(log2FoldChange, menos_log10_padj),
        inherit.aes = FALSE,
        shape = 21,
        fill = "yellow",
        color = "black",
        size = 2.8,
        stroke = 0.6
      ) +
      ggrepel::geom_text_repel(
        data = etiquetados,
        aes(log2FoldChange, menos_log10_padj, label = gene_name),
        inherit.aes = FALSE,
        seed = 123,
        size = 3.2,
        fontface = "italic",
        box.padding = 0.5,
        point.padding = 0.3,
        min.segment.length = 0,
        max.overlaps = Inf,
        segment.color = "grey40"
      )
  }

  ggsave(archivo, g, width = 8, height = 6)

  archivo_png <- sub("\\.pdf$", ".png", archivo)
  ggsave(archivo_png, g, width = 8, height = 6, dpi = 300)

  if (nrow(etiquetados) > 0) {
    guardar_csv(
      etiquetados |>
        dplyr::select(
          gene_id_version, gene_id, gene_name, gene_type,
          log2FoldChange, padj, categoria
        ),
      sub("\\.pdf$", "_genes_etiquetados.csv", archivo)
    )
  }
}

ejecutar_deseq <- function(muestras, nombre_analisis, guardar_objetos = FALSE) {
  mensaje("Iniciando ", nombre_analisis, " con ", length(muestras), " muestras...")
  carpeta <- file.path(DIRECTORIO_SALIDA, nombre_analisis)
  dir.create(carpeta, recursive = TRUE, showWarnings = FALSE)

  meta <- droplevels(metadata[muestras, , drop = FALSE])
  meta$Group <- relevel(meta$Group, ref = "Control")
  validar_diseno(meta)

  counts <- matriz_objetivo[, muestras, drop = FALSE]
  conservar <- rowSums(counts >= CONTEO_MINIMO) >= MUESTRAS_MINIMAS
  counts_filtrados <- counts[conservar, , drop = FALSE]
  if (nrow(counts_filtrados) == 0) stop("El filtrado elimino todos los genes.")

  dds <- DESeqDataSetFromMatrix(
    countData = counts_filtrados,
    colData = meta,
    design = ~ Batch + Group
  )
  dds <- DESeq(dds, quiet = TRUE)

  resultados_sin_shrink <- results(
    dds,
    contrast = c("Group", "ALL", "Control"),
    alpha = ALPHA
  )

  nombre_coef <- grep("Group.*ALL.*Control", resultsNames(dds), value = TRUE)
  if (length(nombre_coef) == 1) {
    resultados <- lfcShrink(dds, coef = nombre_coef, type = "apeglm", quiet = TRUE)
  } else {
    warning("No se encontro un coeficiente unico para apeglm; se usaran resultados sin shrinkage.")
    resultados <- resultados_sin_shrink
  }

  tabla <- as.data.frame(resultados) |>
    agregar_anotacion() |>
    dplyr::mutate(
      significativo = !is.na(padj) & padj < ALPHA &
        abs(log2FoldChange) >= LFC_MINIMO,
      direccion = case_when(
        significativo & log2FoldChange > 0 ~ "Aumentado en LLA",
        significativo & log2FoldChange < 0 ~ "Disminuido en LLA",
        TRUE ~ "No significativo"
      )
    ) |>
    dplyr::arrange(padj)

  guardar_csv(tabla, file.path(carpeta, "resultados_todos_lncRNA_mRNA.csv"))
  guardar_csv(dplyr::filter(tabla, clase == "lncRNA"),
              file.path(carpeta, "resultados_lncRNA.csv"))
  guardar_csv(dplyr::filter(tabla, clase == "mRNA"),
              file.path(carpeta, "resultados_mRNA.csv"))
  guardar_csv(dplyr::filter(tabla, significativo),
              file.path(carpeta, "resultados_significativos.csv"))
  guardar_csv(dplyr::filter(tabla, clase == "lncRNA", significativo),
              file.path(carpeta, "lncRNA_significativos.csv"))
  guardar_csv(dplyr::filter(tabla, clase == "mRNA", significativo),
              file.path(carpeta, "mRNA_significativos.csv"))

  conteos_normalizados <- counts(dds, normalized = TRUE)
  conteos_normalizados <- data.frame(
    gene_id_version = rownames(conteos_normalizados),
    conteos_normalizados,
    check.names = FALSE
  )
  guardar_csv(conteos_normalizados,
              file.path(carpeta, "conteos_normalizados_DESeq2.csv"))

  # Transformacion VST para PCA y distancias. No usar estos valores como entrada
  # del modelo de expresion diferencial.
  vsd <- vst(dds, blind = FALSE)
  pca <- prcomp(t(assay(vsd)))
  porcentaje <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  # colData(vsd) ya contiene Sample_ID. Agregarlo otra vez produciria nombres
  # duplicados y ggplot2 no puede trabajar con ellos.
  pca_df <- as.data.frame(colData(vsd), check.names = FALSE)
  pca_df$PC1 <- pca$x[rownames(pca_df), 1]
  pca_df$PC2 <- pca$x[rownames(pca_df), 2]
  pca_df <- pca_df[, c("Sample_ID", "PC1", "PC2",
                       setdiff(names(pca_df), c("Sample_ID", "PC1", "PC2"))),
                   drop = FALSE]
  guardar_csv(pca_df, file.path(carpeta, "PCA_coordenadas.csv"))

  g_pca <- ggplot(pca_df, aes(PC1, PC2, color = Group, shape = Batch)) +
    geom_point(size = 3.2, alpha = 0.9) +
    geom_text(aes(label = Sample_ID), size = 2.5, vjust = -0.8,
              check_overlap = TRUE) +
    scale_color_manual(values = COLORES_GRUPO, labels = ETIQUETAS_GRUPO) +
    labs(
      color = "Grupo", shape = "Lote",
      title = paste("PCA -", nombre_analisis),
      x = paste0("PC1 (", porcentaje[1], "%)"),
      y = paste0("PC2 (", porcentaje[2], "%)")
    ) +
    theme_bw(base_size = 11)
  ggsave(file.path(carpeta, "PCA_VST.pdf"), g_pca, width = 8.5, height = 6.5)
  ggsave(file.path(carpeta, "PCA_VST.png"), g_pca,
         width = 8.5, height = 6.5, dpi = 300)

  # Evaluacion formal del efecto de lote sobre la expresion global.
  # La PERMANOVA se calcula sobre distancias euclidianas de la matriz VST.
  matriz_vst_muestras <- t(assay(vsd))
  distancia_vst <- dist(matriz_vst_muestras, method = "euclidean")
  meta_permanova <- as.data.frame(colData(vsd))
  meta_permanova <- meta_permanova[rownames(matriz_vst_muestras), , drop = FALSE]

  set.seed(123)
  permanova <- vegan::adonis2(
    distancia_vst ~ Group + Batch,
    data = meta_permanova,
    permutations = 999,
    by = "margin"
  )
  tabla_permanova <- as.data.frame(permanova)
  tabla_permanova$Variable <- rownames(tabla_permanova)
  rownames(tabla_permanova) <- NULL
  tabla_permanova <- tabla_permanova |>
    dplyr::select(Variable, dplyr::everything())
  guardar_csv(
    tabla_permanova,
    file.path(carpeta, "estadistica_PERMANOVA_grupo_lote.csv")
  )
  capture.output(
    permanova,
    file = file.path(carpeta, "estadistica_PERMANOVA_grupo_lote.txt")
  )

  # Comprobar homogeneidad de dispersion entre lotes. Una p significativa
  # indica que la PERMANOVA debe interpretarse con cautela.
  dispersion_lote <- vegan::betadisper(distancia_vst, meta_permanova$Batch)
  set.seed(123)
  prueba_dispersion_lote <- vegan::permutest(
    dispersion_lote,
    permutations = 999
  )
  capture.output(
    anova(dispersion_lote),
    prueba_dispersion_lote,
    file = file.path(carpeta, "estadistica_dispersion_lote.txt")
  )

  tabla_dispersion <- stats::aggregate(
    dispersion_lote$distances,
    by = list(Batch = dispersion_lote$group),
    FUN = mean
  )
  names(tabla_dispersion)[2] <- "Distancia_media_centroide"
  guardar_csv(
    tabla_dispersion,
    file.path(carpeta, "dispersion_media_por_lote.csv")
  )

  # PCA ajustado por lote exclusivamente para visualizacion. Estos valores no
  # se utilizan como entrada del modelo de expresion diferencial.
  diseno_conservar_grupo <- model.matrix(~ Group, data = meta_permanova)
  matriz_vst_sin_lote <- limma::removeBatchEffect(
    assay(vsd),
    batch = meta_permanova$Batch,
    design = diseno_conservar_grupo
  )
  pca_ajustado <- prcomp(t(matriz_vst_sin_lote))
  porcentaje_ajustado <- round(
    100 * pca_ajustado$sdev^2 / sum(pca_ajustado$sdev^2),
    1
  )
  pca_ajustado_df <- meta_permanova
  pca_ajustado_df$PC1 <- pca_ajustado$x[rownames(pca_ajustado_df), 1]
  pca_ajustado_df$PC2 <- pca_ajustado$x[rownames(pca_ajustado_df), 2]
  pca_ajustado_df <- pca_ajustado_df[, c(
    "Sample_ID", "PC1", "PC2",
    setdiff(names(pca_ajustado_df), c("Sample_ID", "PC1", "PC2"))
  ), drop = FALSE]
  guardar_csv(
    pca_ajustado_df,
    file.path(carpeta, "PCA_ajustado_lote_coordenadas.csv")
  )

  g_pca_ajustado <- ggplot(
    pca_ajustado_df,
    aes(PC1, PC2, color = Group, shape = Batch)
  ) +
    geom_point(size = 3.2, alpha = 0.9) +
    geom_text(aes(label = Sample_ID), size = 2.5, vjust = -0.8,
              check_overlap = TRUE) +
    scale_color_manual(values = COLORES_GRUPO, labels = ETIQUETAS_GRUPO) +
    labs(
      color = "Grupo", shape = "Lote",
      title = paste("PCA ajustado por lote -", nombre_analisis),
      subtitle = "Ajuste utilizado exclusivamente para visualizacion",
      x = paste0("PC1 (", porcentaje_ajustado[1], "%)"),
      y = paste0("PC2 (", porcentaje_ajustado[2], "%)")
    ) +
    theme_bw(base_size = 11)
  ggsave(file.path(carpeta, "PCA_ajustado_lote.pdf"), g_pca_ajustado,
         width = 8.5, height = 6.5)
  ggsave(file.path(carpeta, "PCA_ajustado_lote.png"), g_pca_ajustado,
         width = 8.5, height = 6.5, dpi = 300)

  distancias <- as.matrix(dist(t(assay(vsd))))
  anotacion_columnas <- data.frame(
    Grupo = factor(ETIQUETAS_GRUPO[as.character(colData(vsd)$Group)],
                   levels = c("Control", "LLA")),
    Lote = colData(vsd)$Batch,
    row.names = colnames(vsd)
  )
  colores_anotacion <- list(
    Grupo = c("Control" = unname(COLORES_GRUPO["Control"]),
              "LLA" = unname(COLORES_GRUPO["ALL"]))
  )
  paleta_heatmap <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)
  pdf(file.path(carpeta, "distancia_entre_muestras.pdf"), width = 10, height = 9)
  pheatmap(
    distancias,
    annotation_col = anotacion_columnas,
    annotation_row = anotacion_columnas,
    annotation_colors = colores_anotacion,
    main = paste("Distancias entre muestras -", nombre_analisis),
    border_color = NA
  )
  dev.off()

  crear_volcan(
    dplyr::filter(tabla, clase == "lncRNA"),
    file.path(carpeta, "volcan_lncRNA.pdf"),
    paste("Expresion diferencial de lncRNA -", nombre_analisis),
    n_etiquetas = 5L
  )
  crear_volcan(
    dplyr::filter(tabla, clase == "mRNA"),
    file.path(carpeta, "volcan_mRNA.pdf"),
    paste("Expresion diferencial de mRNA -", nombre_analisis)
  )

  pdf(file.path(carpeta, "MA_plot.pdf"), width = 7, height = 6)
  plotMA(resultados, alpha = ALPHA,
         main = paste("MA plot -", nombre_analisis), ylim = c(-6, 6))
  dev.off()

  # Heatmap balanceado: hasta 10 lncRNA aumentados y 10 disminuidos, todos
  # significativos, seleccionados por menor FDR dentro de cada direccion.
  candidatos_aumentados <- tabla |>
    dplyr::filter(
      clase == "lncRNA", significativo, log2FoldChange > 0, !is.na(padj)
    ) |>
    dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange))) |>
    dplyr::slice_head(n = 10)
  candidatos_disminuidos <- tabla |>
    dplyr::filter(
      clase == "lncRNA", significativo, log2FoldChange < 0, !is.na(padj)
    ) |>
    dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange))) |>
    dplyr::slice_head(n = 10)
  candidatos_lnc <- dplyr::bind_rows(
    candidatos_aumentados,
    candidatos_disminuidos
  )
  if (nrow(candidatos_lnc) >= 2) {
    ids_heatmap <- candidatos_lnc$gene_id_version
    mat_heat <- assay(vsd)[ids_heatmap, , drop = FALSE]
    etiquetas <- ifelse(
      is.na(candidatos_lnc$gene_name) | candidatos_lnc$gene_name == "",
      candidatos_lnc$gene_id,
      candidatos_lnc$gene_name
    )
    rownames(mat_heat) <- make.unique(etiquetas)
    guardar_csv(
      candidatos_lnc,
      file.path(carpeta, "heatmap_lncRNA_seleccionados.csv")
    )
    pdf(file.path(carpeta, "heatmap_top20_lncRNA_balanceado.pdf"),
        width = 10, height = 9)
    pheatmap(
      mat_heat,
      scale = "row",
      annotation_col = anotacion_columnas,
      annotation_colors = colores_anotacion,
      color = paleta_heatmap,
      show_colnames = TRUE,
      fontsize_col = 7,
      fontsize_row = 8,
      border_color = NA,
      main = paste("Top lncRNA aumentados y disminuidos -", nombre_analisis)
    )
    dev.off()
  }

  resumen <- data.frame(
    analisis = nombre_analisis,
    muestras = ncol(dds),
    casos_LLA = sum(meta$Group == "ALL"),
    controles = sum(meta$Group == "Control"),
    genes_antes_filtrado = nrow(counts),
    genes_despues_filtrado = nrow(dds),
    lncRNA_evaluados = sum(tabla$clase == "lncRNA"),
    mRNA_evaluados = sum(tabla$clase == "mRNA"),
    lncRNA_significativos = sum(tabla$clase == "lncRNA" & tabla$significativo,
                               na.rm = TRUE),
    mRNA_significativos = sum(tabla$clase == "mRNA" & tabla$significativo,
                             na.rm = TRUE),
    FDR = ALPHA,
    log2FC_minimo = LFC_MINIMO,
    R2_grupo_PERMANOVA = tabla_permanova$R2[
      tabla_permanova$Variable == "Group"
    ],
    p_grupo_PERMANOVA = tabla_permanova$`Pr(>F)`[
      tabla_permanova$Variable == "Group"
    ],
    R2_lote_PERMANOVA = tabla_permanova$R2[
      tabla_permanova$Variable == "Batch"
    ],
    p_lote_PERMANOVA = tabla_permanova$`Pr(>F)`[
      tabla_permanova$Variable == "Batch"
    ]
  )
  guardar_csv(resumen, file.path(carpeta, "resumen_analisis.csv"))

  if (guardar_objetos) {
    saveRDS(dds, file.path(carpeta, "dds_modelo_principal.rds"))
    saveRDS(vsd, file.path(carpeta, "vsd_modelo_principal.rds"))
  }

  invisible(list(dds = dds, vsd = vsd, resultados = tabla, resumen = resumen))
}

# ----------------------------- TRES ANALISIS ----------------------------------

# A. Exploratorio: conserva las 50 muestras para documentar el efecto de las
# cinco muestras tecnicamente atipicas.
muestras_completas <- metadata$Sample_ID
analisis_completo <- ejecutar_deseq(
  muestras_completas,
  "A_exploratorio_50_muestras"
)

# B. Principal: excluye las cinco muestras definidas a priori por la revision
# integrada de asignacion, direccionalidad, correlacion y PCA.
muestras_principales <- setdiff(metadata$Sample_ID, MUESTRAS_ALERTA)
analisis_principal <- ejecutar_deseq(
  muestras_principales,
  "B_principal_45_muestras",
  guardar_objetos = TRUE
)

# C. Sensibilidad: conserva solamente lotes con casos y controles y retira las
# cinco alertas. Permite evaluar la robustez frente a la confusion grupo-lote.
muestras_sensibilidad <- metadata |>
  dplyr::filter(Batch %in% c("3", "4"), !Sample_ID %in% MUESTRAS_ALERTA) |>
  pull(Sample_ID)
analisis_sensibilidad <- ejecutar_deseq(
  muestras_sensibilidad,
  "C_sensibilidad_lotes_3_4"
)

# ------------------------- COMPARACION DE RESULTADOS --------------------------

mensaje("Comparando el analisis principal y el de sensibilidad...")
comparacion <- analisis_principal$resultados |>
  dplyr::select(
    gene_id_version, gene_id, gene_name, gene_type, clase,
    log2FC_principal = log2FoldChange,
    padj_principal = padj,
    significativo_principal = significativo
  ) |>
  full_join(
    analisis_sensibilidad$resultados |>
      dplyr::select(
        gene_id_version,
        log2FC_sensibilidad = log2FoldChange,
        padj_sensibilidad = padj,
        significativo_sensibilidad = significativo
      ),
    by = "gene_id_version"
  ) |>
  dplyr::mutate(
    misma_direccion = sign(log2FC_principal) == sign(log2FC_sensibilidad),
    resultado_robusto = significativo_principal &
      significativo_sensibilidad &
      misma_direccion &
      !is.na(log2FC_sensibilidad)
  ) |>
  dplyr::arrange(padj_principal)

guardar_csv(
  comparacion,
  file.path(DIRECTORIO_SALIDA,
            "03_comparacion_principal_vs_sensibilidad.csv")
)
guardar_csv(
  dplyr::filter(comparacion, clase == "lncRNA", resultado_robusto),
  file.path(DIRECTORIO_SALIDA,
            "03_lncRNA_prioritarios_robustos.csv")
)

# Resumen de robustez con el criterio exigente: significativo en ambos analisis
# y con la misma direccion del cambio.
comparacion_lnc <- comparacion |>
  dplyr::filter(clase == "lncRNA")

resumen_robustez_lnc <- data.frame(
  lncRNA_significativos_principal = sum(
    comparacion_lnc$significativo_principal,
    na.rm = TRUE
  ),
  lncRNA_significativos_ambos = sum(
    comparacion_lnc$significativo_principal &
      comparacion_lnc$significativo_sensibilidad,
    na.rm = TRUE
  ),
  lncRNA_robustos_misma_direccion = sum(
    comparacion_lnc$resultado_robusto,
    na.rm = TRUE
  ),
  robustos_aumentados = sum(
    comparacion_lnc$resultado_robusto &
      comparacion_lnc$log2FC_principal > 0,
    na.rm = TRUE
  ),
  robustos_disminuidos = sum(
    comparacion_lnc$resultado_robusto &
      comparacion_lnc$log2FC_principal < 0,
    na.rm = TRUE
  )
)
resumen_robustez_lnc$porcentaje_robusto <-
  100 * resumen_robustez_lnc$lncRNA_robustos_misma_direccion /
  resumen_robustez_lnc$lncRNA_significativos_principal

guardar_csv(
  resumen_robustez_lnc,
  file.path(DIRECTORIO_SALIDA, "04_resumen_robustez_lncRNA.csv")
)

# Concordancia de los cambios de expresion entre el analisis principal y el
# analisis de sensibilidad restringido a los lotes 3 y 4.
datos_concordancia <- comparacion_lnc |>
  dplyr::filter(
    significativo_principal,
    !is.na(log2FC_principal),
    !is.na(log2FC_sensibilidad)
  ) |>
  dplyr::mutate(
    Clasificacion = ifelse(
      resultado_robusto,
      "Robusto en ambos analisis",
      "No confirmado en sensibilidad"
    )
  )

g_concordancia <- ggplot(
  datos_concordancia,
  aes(log2FC_principal, log2FC_sensibilidad, color = Clasificacion)
) +
  geom_hline(yintercept = 0, color = "grey75") +
  geom_vline(xintercept = 0, color = "grey75") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey35") +
  geom_point(alpha = 0.65, size = 1.7) +
  scale_color_manual(values = c(
    "Robusto en ambos analisis" = "#1B7837",
    "No confirmado en sensibilidad" = "#BDBDBD"
  )) +
  labs(
    title = "Concordancia de lncRNA entre analisis",
    subtitle = "Principal frente a sensibilidad en lotes 3 y 4",
    x = "log2FC del analisis principal",
    y = "log2FC del analisis de sensibilidad",
    color = "Resultado"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

ggsave(
  file.path(DIRECTORIO_SALIDA, "04_concordancia_lncRNA.pdf"),
  g_concordancia,
  width = 7.5,
  height = 6.5
)
ggsave(
  file.path(DIRECTORIO_SALIDA, "04_concordancia_lncRNA.png"),
  g_concordancia,
  width = 7.5,
  height = 6.5,
  dpi = 300
)

resumen_total <- bind_rows(
  analisis_completo$resumen,
  analisis_principal$resumen,
  analisis_sensibilidad$resumen
)
guardar_csv(resumen_total,
            file.path(DIRECTORIO_SALIDA, "00_resumen_tres_analisis.csv"))

captura <- capture.output(sessionInfo())
writeLines(captura, file.path(DIRECTORIO_SALIDA, "sessionInfo.txt"))

mensaje("Analisis finalizado correctamente.")
mensaje("Resultados guardados en: ", normalizePath(DIRECTORIO_SALIDA))
