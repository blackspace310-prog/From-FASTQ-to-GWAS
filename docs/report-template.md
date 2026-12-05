# From FASTQ to GWAS: variantes asociadas al crecimiento de *S. cerevisiae*

> Plantilla para completar despues de ejecutar el pipeline. Sustituye todos
> los campos `[PENDIENTE]` por resultados medidos. No reportes asociaciones ni
> anotaciones que no hayan sido verificadas.

## Resumen

[PENDIENTE: pregunta, datos usados, herramientas, N emparejado, numero de SNPs,
resultado principal y conclusion prudente.]

## Introduccion

Describe la variacion genetica de *S. cerevisiae*, la pregunta biologica del
fenotipo YPDCAFEIN40 y la razon para separar el analisis exploratorio desde
FASTQ del GWAS poblacional publicado. Cita Peter et al. (2018).

## Materiales y metodos

### Fuentes y seleccion de muestras

Registra la fecha de descarga y version de la referencia. Para FASTQ, informa
el accession ENA (ERP014555 / PRJEB13017), las muestras procesadas y los
criterios de seleccion. Para el GWAS, describe los archivos
`1011GWASMatrix.tar.gz` y `phenoMatrix_35ConditionsNormalizedByYPD.tab.gz`,
la definicion del rasgo YPDCAFEIN40 y las limitaciones de ploidia.

### QC, alineamiento y variantes

Documenta fastp, BWA-MEM, SAMtools, BCFtools, ploidia diploide, umbrales de
DP/GQ/QUAL/missingness, retencion antes/despues y base SnpEff construida desde
GCF_000146045.2. Indica como verificaste los 16 cromosomas nucleares.

### Integracion y asociacion

Describe el join por ID de muestra, los archivos matched/excluded y la
validacion contra FAM. Para la rama poblacional, informa MAF, MAC, missingness,
pruning, PCs usados y el modelo lineal PLINK 2. Define
`alpha_Bonferroni = 0.05 / M`, donde M es el numero de SNPs evaluados.

## Resultados

Incluye las seis figuras de `results/population/figures/`, las metricas de
QC, el numero de muestras integradas, variantes retenidas, PCA y los top 10
SNPs de `results/population/top_variants.tsv`.

| Metrica | Resultado |
|---|---:|
| Muestras con fenotipo y genotipo | [PENDIENTE] |
| Muestras excluidas | [PENDIENTE] |
| SNPs antes del QC | [PENDIENTE] |
| SNPs despues del QC | [PENDIENTE] |
| SNPs evaluados (M) | [PENDIENTE] |
| Umbral Bonferroni | [PENDIENTE] |

Para cada variante candidata, informa `CHROM:POS:REF:ALT`, gen, consecuencia,
alelo de efecto, N, beta, SE y p. Si no hay hits Bonferroni-significativos,
describe los resultados como exploratorios. Consulta SGD para un maximo de
tres genes y registra las consultas y la fecha.

## Discusion

Interpreta el PCA, la posible estructura poblacional, el QQ plot, el tamano
de muestra y las limitaciones del panel. No interpretes asociacion como
causalidad. Separa claramente resultados confirmatorios y exploratorios.

## Conclusiones

[PENDIENTE: responder la pregunta biologica basandose solo en resultados
observados y especificar que trabajo futuro seria necesario.]

## Referencias

- Peter, J. et al. (2018). Genome evolution across 1,011 *Saccharomyces
  cerevisiae* isolates. *Nature*, 556, 339-344.
  https://doi.org/10.1038/s41586-018-0030-5
- ENA ERP014555 / PRJEB13017.
- NCBI Assembly GCF_000146045.2.
- PLINK 2, Snakemake y SnpEff; registra las versiones realmente usadas.
