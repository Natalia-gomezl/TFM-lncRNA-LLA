# Redes de coexpresión lncRNA–mRNA en leucemia linfoblástica aguda pediátrica

Código del Trabajo Fin de Máster **"Análisis de redes de coexpresión de lncRNA y mRNA para la identificación de módulos funcionales en pacientes pediátricos colombianos con leucemia linfoblástica aguda"**. Máster Universitario en Bioinformática, Universidad Internacional de La Rioja (UNIR), 2026.

**Autora:** Natalia Gómez Lopera

## Resumen

Se analizaron datos de RNA-seq de médula ósea de pacientes pediátricos colombianos con leucemia linfoblástica aguda (LLA) y de controles no leucémicos. El conjunto principal tiene 45 muestras: 37 LLA y 8 controles. El análisis tuvo cuatro partes:

1. Expresión diferencial de lncRNA y mRNA con DESeq2, ajustada por lote, con un análisis de sensibilidad restringido a los lotes 3 y 4.
2. Construcción de una red de coexpresión ponderada con WGCNA que integra lncRNA y mRNA.
3. Asociación de los módulos con variables clínicas y moleculares.
4. Inferencia funcional y priorización de lncRNA candidatos.

## Disponibilidad de los datos

Los datos de secuenciación y la información clínica **no se incluyen** en este repositorio, para proteger la confidencialidad de los pacientes. En [`datos/README.md`](datos/README.md) se describen los archivos de entrada y su formato. Los resultados agregados (a nivel de genes y módulos) están en [`material_suplementario/`](material_suplementario/).

## Estructura

```
├── scripts/                     Scripts de R, en el orden en que se ejecutan
├── datos/                       Datos de entrada (no se publican; ver su README)
├── material_suplementario/      Tablas suplementarias del TFM (Excel)
├── .gitignore                   Impide subir datos y resultados por muestra
└── LICENSE
```

Los scripts escriben sus resultados en `Resultados_expresion_diferencial/` y `Resultados_WGCNA/`. Estas carpetas no se suben al repositorio porque contienen matrices de expresión por muestra.

## Flujo de análisis

| Paso | Script | Entrada | Salida principal |
|---|---|---|---|
| 0 | Preprocesamiento en BaseSpace (Illumina), no incluido | FASTQ | Tablas de conteo por gen |
| 1 | `01_expresion_diferencial.R` | Tablas de conteo y QC | Resultados de DESeq2 (50, 45 y 24 muestras), lncRNA robustos, objeto VST |
| 2 | `02_preparar_matriz_WGCNA.R` | VST del análisis principal | Matriz ajustada por lote para WGCNA |
| 3 | `03_seleccionar_potencia_WGCNA.R` | Matriz WGCNA | Ajuste a topología libre de escala por potencia β |
| 4 | `04_construir_red_WGCNA.R` | Matriz WGCNA | Módulos, eigengenes, kME, genes hub, composición lncRNA/mRNA |
| 5 | *pendiente*: asociación módulo–rasgo | Eigengenes y variables clínicas | Correlaciones, FDR y Wilcoxon; MM y GS |
| 6 | *pendiente*: priorización de lncRNA | MM, GS y kWithin | lncRNA candidatos (LLA vs. control y dentro de LLA) |
| 7 | *pendiente*: inferencia funcional y figuras | Red y anotación | GO de módulos y de lncRNA, vecinos cis, red para Cytoscape |
| 8 | `08_preservacion_modulos_WGCNA.R` | Red completa | Preservación de los módulos en la red de solo LLA (Zsummary) |

### Preprocesamiento (paso 0)

El preprocesamiento de las lecturas se realizó en la plataforma BaseSpace de Illumina, siguiendo el flujo descrito por Perez-Arismendi et al., y no forma parte de este repositorio. El análisis de este TFM parte de las tablas de conteo por gen que se generaron allí. El flujo incluyó:

- FastQC v0.11.9 y Trimmomatic v0.39 (Q20).
- Alineamiento con STAR v2.7.10b contra Homo sapiens (PAR-masked)/GRCh38Decoy.
- Procesamiento con SAMtools v1.10.
- Cuantificación con featureCounts v2.0.2 (`-s 2`).
- Anotación: Ensembl 91 / GENCODE v27.

### Parámetros principales

- **Filtrado:** ≥ 10 conteos en ≥ 5 muestras.
- **Expresión diferencial:** diseño `~ Batch + Group`, FDR < 0,05 y |log2FC| ≥ 1 (moderado con apeglm).
- **lncRNA:** genes incluidos en `gencode.v27.long_noncoding_RNAs.gtf`.
- **WGCNA:** matriz VST ajustada por lote con `limma::removeBatchEffect` (se preserva el grupo); red y TOM con signo; correlación bicor (`maxPOutliers = 0,10`); β = 12; `minModuleSize = 30`; `deepSplit = 2`; `mergeCutHeight = 0,25`.
- **Muestras excluidas del análisis principal** por criterios técnicos: CTR7, CTR10, LLA12, LLA45 y LLA62.
- **Semilla aleatoria:** 123.

## Cómo ejecutarlo

1. Clonar el repositorio y colocar los datos de entrada en `datos/`.
2. Desde la carpeta raíz del repositorio, ejecutar los scripts en orden:

```bash
Rscript scripts/01_expresion_diferencial.R
Rscript scripts/02_preparar_matriz_WGCNA.R
Rscript scripts/03_seleccionar_potencia_WGCNA.R
Rscript scripts/04_construir_red_WGCNA.R
nohup Rscript scripts/08_preservacion_modulos_WGCNA.R > log_08_preservacion.txt 2>&1 &
```

La primera vez, cambie `INSTALAR_PAQUETES <- TRUE` al inicio de los scripts 01 a 03 para instalar los paquetes.

## Requisitos

R v4.3.3. Paquetes principales:

- **Bioconductor:** DESeq2, apeglm, rtracklayer, limma.
- **CRAN:** WGCNA, vegan, ggplot2, ggrepel, pheatmap, readxl, dplyr, tibble, scales.
- **Enriquecimiento funcional:** clusterProfiler.

## Cómo citar

Gómez Lopera N. *Análisis de redes de coexpresión de lncRNA y mRNA para la identificación de módulos funcionales en pacientes pediátricos colombianos con leucemia linfoblástica aguda*. Trabajo Fin de Máster, Máster Universitario en Bioinformática, Universidad Internacional de La Rioja; 2026.

## Licencia

El código se distribuye bajo la licencia MIT (ver [`LICENSE`](LICENSE)).
