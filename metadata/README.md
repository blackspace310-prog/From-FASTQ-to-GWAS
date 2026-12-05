# Fuentes y mapeo de identificadores

## FASTQ ENA

`samples.tsv` contiene corridas paired-end del proyecto ERP014555. La API de
ENA indexa este mismo estudio con el accession PRJEB13017. `sample_id` es el
BioSample ENA y `run_accession` identifica una corrida; no son IDs de la matriz
fenotipica.

El flujo limita el experimento FASTQ a una corrida por cada BioSample. Si se
requieren otras muestras, regenerar el manifiesto o ajustar
`fastq_sample_limit` en `config/config.yaml`.

## Genotipos y fenotipos publicados

El pipeline descarga `1011GWASMatrix.tar.gz` y
`phenoMatrix_35ConditionsNormalizedByYPD.tab.gz` desde
http://1002genomes.u-strasbg.fr/files/. El rasgo seleccionado por defecto es
`YPDCAFEIN40`. Los IDs del FAM y de la matriz de fenotipos coinciden y se unen
por identificador de muestra.

Las tablas generadas se guardan bajo `results/population/`:

- `sample_id_mapping.tsv`: `canonical_id`, `phenotype_id`, `run_accession` y
  `published_vcf_id`.
- `matched_samples.tsv`: observaciones que se usarán en el GWAS.
- `excluded_samples.tsv`: muestras excluidas y motivo.

`run_accession` se mantiene vacio para el panel publicado salvo que exista una
correspondencia ENA verificada. No inferir IDs por orden de filas ni completar
la tabla con valores aproximados.

Para analizar el GWAS exploratorio desde FASTQ hace falta un crosswalk manual
verificado entre BioSample ENA y el ID del panel publicado; el panel de
genotipos por si solo no proporciona ese enlace. Hasta disponer de ese
crosswalk, no combinar ni comparar registros de las dos ramas como si fueran
los mismos individuos.
