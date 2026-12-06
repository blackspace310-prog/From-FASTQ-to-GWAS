# From FASTQ to GWAS: pipeline ligero para 1002 Yeast Genomes

Pipeline reproducible en Snakemake para *Saccharomyces cerevisiae*. Sigue la
version reducida de tres dias: dos ramas independientes, 10 muestras FASTQ
para aprender el procesamiento y el panel publicado de genotipos para el GWAS
poblacional. Los genotipos de ambas ramas nunca se concatenan.

## Alcance y fuentes

### Rama exploratoria: FASTQ

- Estudio ENA **ERP014555**, consultable en su API como **PRJEB13017**. El
  manifiesto incluido registra 949 corridas paired-end de 918 BioSamples.
- `config/config.yaml` limita por defecto esta rama a una corrida por cada una
  de 10 BioSamples distintos. Para una prueba inicial, establecer
  `fastq_sample_limit: 2`.
- fastp (Q20, longitud minima 50 bp), BWA-MEM, SAMtools y BCFtools preparan un
  VCF multimuestreo para los 16 cromosomas nucleares. La anotacion se realiza
  con una base SnpEff construida desde la referencia NCBI.
- Esta rama es demostrativa: diez muestras no bastan para un GWAS confirmatorio.

### Rama principal: GWAS poblacional

- `1011GWASMatrix.tar.gz` aporta los genotipos PLINK publicados; la matriz
  fenotipica `phenoMatrix_35ConditionsNormalizedByYPD.tab.gz` aporta los
  rasgos normalizados por YPD. Ambos se descargan del repositorio 1002 Genomes.
- Se selecciona un solo fenotipo cuantitativo, **YPDCAFEIN40** (crecimiento en
  medio YPD con cafeina a 40, segun el nombre del archivo fuente).
- Los identificadores de muestra coinciden entre FAM y la matriz fenotipica.
  La integracion se realiza por IID, no por el orden de las filas; se escriben
  las tablas de muestras emparejadas y excluidas. La tabla de mapeo deja
  `run_accession` vacio cuando el panel publicado no proporciona un enlace
  directo a una corrida ENA; no se inventan correspondencias.
- El panel contiene 1,011 individuos y el rasgo seleccionado 971 valores. La
  version actual usa todas las muestras con genotipo y fenotipo disponibles;
  no se filtra por ploidia porque el archivo PLINK no incluye una etiqueta de
  ploidia fiable. Documentar esta limitacion al interpretar los resultados.
- QC poblacional: bialelicos de los cromosomas 1-16, MAF >= 0.05, MAC >= 5,
  missingness de muestra y variante <= 10%; PCA despues de LD pruning y
  regresion lineal PLINK 2 ajustada por PC1-PC3.
- El archivo PLINK publica alelos como codigos `1`/`2`, no como bases
  `A/C/G/T`. Por ello, el GWAS conserva el identificador de marcador y usa
  `CHROM:POS:PLINK_ID`; `REF`/`ALT` quedan vacios cuando las bases no estan
  disponibles y los codigos originales se conservan en `PLINK_REF`/
  `PLINK_ALT`. No se debe interpretar el codigo numerico como alelo de
  referencia ni usarlo para anotacion funcional.

Fuentes oficiales:

- ENA ERP014555 / PRJEB13017:
  https://www.ebi.ac.uk/ena/browser/view/PRJEB13017
- Matriz publicada y fenotipos:
  http://1002genomes.u-strasbg.fr/files/
- Descripcion oficial de los formatos y codificacion de la matriz:
  http://1002genomes.u-strasbg.fr/files/filesDescription.txt
- Peter et al. (2018), *Genome evolution across 1,011 Saccharomyces cerevisiae
  isolates*, Nature, https://doi.org/10.1038/s41586-018-0030-5
- Referencia S288C R64, NCBI **GCF_000146045.2**:
  https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/

## Requisitos

- Linux o Windows con WSL2; Conda/Mamba y Snakemake.
- 4-8 nucleos, 8-16 GB RAM y 30-60 GB libres recomendados. Los FASTQ/BAM son
  voluminosos; no se guardan en Git.
- Internet para descargar las matrices publicadas, FASTQ y referencia.

## Instalacion y ejecucion

Desde la raiz del proyecto en WSL:

```bash
conda env create -f environment.yaml
conda activate yeast1002

# DAG final y dry-run; no descarga datos ni ejecuta herramientas
snakemake --dry-run --cores 4
snakemake --dag | dot -Tsvg > docs/dag_final.svg

# Pipeline completo: poblacion, FASTQ exploratorio, seis figuras y reportes
snakemake --cores 4
```

En equipos con suficientes recursos, se pueden ejecutar dos alineamientos a la
vez con `snakemake --cores 12 --set-threads align=6`. Para mover temporales
grandes a otro volumen, configura el recurso `tmpdir`, por ejemplo:
`snakemake --cores 12 --set-threads align=6 --default-resources "tmpdir='/ruta/al/temporal'"`

Si la descarga de FASTQ de ENA es lenta, se puede predescargar el mismo
subconjunto desde el espejo SRA de NCBI y convertirlo a los archivos que
Snakemake espera:

```bash
python scripts/download_sra_mirror.py \
  --manifest metadata/samples.tsv \
  --output-dir results/fastq \
  --sample-limit 10 --jobs 1 --threads 1
snakemake --cores 4
```

La herramienta usa SRA Toolkit (incluido en `environment.yaml`), elige una
corrida por BioSample con el mismo orden del Snakefile y valida los FASTQ
comprimidos. La descarga secuencial evita acumular temporales grandes. Los
archivos grandes siguen excluidos de Git.

El objetivo por defecto procesa ambas ramas. Para ejecutar por etapas y
conservar los DAG acumulativos:

```bash
mkdir -p docs
snakemake --dag day1 | dot -Tsvg > docs/dag_day1.svg
snakemake --cores 4 day1
snakemake --dag day2 | dot -Tsvg > docs/dag_day2.svg
snakemake --cores 4 day2
snakemake --dag day3 | dot -Tsvg > docs/dag_day3.svg
snakemake --cores 4 day3
```

`day1` construye QC y alineamientos; `day2` agrega llamado, filtrado y
anotacion; `day3` agrega integracion, PCA, GWAS y visualizaciones. El DAG
final tambien incluye la rama de genotipos publicados. `snakemake --cores 4
fastq_branch` ejecuta solo el flujo exploratorio FASTQ hasta el VCF anotado.
Para ejecutar el GWAS didactico desde el VCF FASTQ, primero completa
`metadata/fastq_sample_mapping.tsv` con una correspondencia verificada entre
BioSample, ID fenotipico, corrida ENA e ID de genotipo publicado; despues usa
`snakemake --cores 4 fastq_gwas`. El pipeline comprueba la correspondencia
contra el manifiesto, los nombres del VCF, el FAM y el fenotipo y se detiene si
hay IDs ambiguos o faltantes.
El informe con resultados reales del GWAS esta en
[`docs/informe_final.md`](docs/informe_final.md); la estructura reutilizable
esta en [`docs/report-template.md`](docs/report-template.md).

Para obtener de nuevo el manifiesto actualizado de ENA:

```bash
python scripts/fetch_manifest.py --output metadata/samples.tsv
```

## Resultados principales

- `results/qc/`: informes fastp y MultiQC.
- `results/fastq/` y `results/qc/clean/`: lecturas temporales, eliminadas
  automaticamente por Snakemake tras el procesamiento para limitar el uso de
  disco.
- `results/alignment/`: BAM ordenados, deduplicados e indexados.
- `results/variants/`: VCF crudo, filtrado y anotado con SnpEff.
- `results/variants/annotation/`: tabla de variantes/anotaciones y resumen HTML.
- `results/population/`: genotipos QC, fenotipos PLINK, mapeo y auditoria de
  muestras, PCA, GWAS, top 10 SNPs y resumen.
- `results/population/figures/`: variantes antes/despues, consecuencias
  funcionales, PCA, Manhattan, QQ y fenotipo por dosis del SNP lider.
- `docs/figures/`: copias versionadas de las figuras incluidas en el informe:
  resultados poblacionales y resumen de la rama FASTQ.

El archivo de asociacion incluye CHROM, POS, SNP_ID, tipo de identificador,
alelo de efecto, N, BETA, SE y P. Si el origen proporciona bases A/C/G/T,
`SNP_ID` usa `CHROM:POS:REF:ALT`; para el panel publicado, se conserva
`CHROM:POS:PLINK_ID` sin inventar REF/ALT. La significancia se calcula como
Bonferroni `0.05/M`, con M igual al numero de SNPs efectivamente evaluados.
La ausencia de hits significativos no es un fallo del pipeline.

## Datos y limitaciones

- `metadata/samples.tsv` es un manifiesto de corridas, no una lista de
  individuos independientes. La seleccion de FASTQ usa una corrida por
  BioSample para evitar pseudorreplicacion.
- La matriz PLINK publicada fue inspeccionada: 1,011 FAM y 83,794 marcadores.
  Los 925 marcadores del cromosoma 17 se excluyen; el QC analiza los
  marcadores de los cromosomas nucleares 1-16. La descripcion oficial indica
  que la matriz puede incluir CNVs ademas de SNPs; sin metadatos de tipo para
  cada marcador, los resultados se reportan como marcadores, no como una lista
  validada de SNPs.
  971 IDs se emparejan con el fenotipo YPDCAFEIN40 y 40 quedan excluidos antes
  del QC de genotipos.
- La tabla generada `results/population/sample_id_mapping.tsv` relaciona IDs
  de genotipo y fenotipo. No enlaza artificialmente esos IDs con los BioSamples
  ENA; para GWAS exploratorio con FASTQ se necesita un crosswalk verificado
  desde los datos suplementarios del estudio.
- El GWAS usa el panel SNP publicado, no el VCF FASTQ. La asociacion no implica
  causalidad; revisar estructura poblacional, QC, anotacion y multiples
  comparaciones antes de interpretar biologicamente.
- La matriz publicada usa codigos de alelos no nucleotidicos; hasta encontrar
  una tabla de correspondencia fiable, los marcadores del GWAS no se anotan
  como cambios REF/ALT ni se les asigna una consecuencia SnpEff.

## Pruebas

```bash
python -m unittest discover -s tests -v
```

Las pruebas unitarias no descargan FASTQ ni sustituyen un dry-run y una
ejecucion de Snakemake en Linux/WSL.

## Validacion de esta entrega

- 13 pruebas unitarias pasan en el entorno Conda del proyecto.
- `snakemake --dry-run --cores 4` valida el DAG completo.
- La rama poblacional se ejecuto con los datos oficiales y sus resultados
  resumidos y tres figuras estan en el informe.
- La rama FASTQ se completo para 10 corridas predescargadas desde el espejo SRA:
  29,7-40,0 millones de lecturas pasan fastp por muestra (Q30 medio 94,3%);
  el mapeo medio es 92,4% y la cobertura media del genoma es 95,4%, con
  profundidad media de 232x. Se obtuvieron 203.851 llamadas crudas y 165.769
  SNPs bialelicos tras filtrado; las anotaciones SnpEff y las metricas estan
  resumidas en el informe. Los FASTQ/BAM y demas resultados voluminosos siguen
  excluidos de Git.
- Las 16 pruebas unitarias pasan; `snakemake --dry-run` confirma que el DAG
  completo esta actualizado tras la ejecucion.

Los archivos de `results/` se excluyen deliberadamente de Git por su tamano.
Se reconstruyen ejecutando el workflow; los manifiestos, scripts, parametros,
DAGs, pruebas e informe quedan versionados.
