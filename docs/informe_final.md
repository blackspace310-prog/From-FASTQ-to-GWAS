# GWAS exploratorio del crecimiento de *Saccharomyces cerevisiae* en cafeina

## Resumen

Se implemento un flujo reproducible en Snakemake para estudiar la asociacion
entre marcadores geneticos y el crecimiento de *S. cerevisiae* en YPD con
cafeina a 40, usando el rasgo cuantitativo `YPDCAFEIN40`. El analisis principal
utilizo la matriz publicada de 1.011 aislados del proyecto 1002 Genomes y la
matriz de fenotipos normalizados por YPD. Tras control de calidad quedaron
1.008 aislados y 82.721 marcadores nucleares; 968 aislados tuvieron datos
utilizables para la regresion lineal ajustada por los tres primeros
componentes principales (PCs). El umbral Bonferroni fue
`6,0444 x 10^-7`; 28.444 marcadores quedaron por debajo de ese umbral. Sin
embargo, la inflacion genomica fue muy alta (lambda GC = 28,53), por lo que la
cantidad de asociaciones nominalmente significativas no se interpreta como
evidencia confirmatoria. El resultado principal es una senal exploratoria
fuertemente afectada por estructura poblacional, parentesco u otras
limitaciones del modelo y de los datos publicados.

## Introduccion

La levadura *S. cerevisiae* presenta diversidad genetica y fenotipica entre
aislados. La coleccion de 1.011 genomas permite investigar si la variacion
genetica se asocia con rasgos medidos en distintas condiciones de cultivo
(Peter et al., 2018). Este trabajo usa la condicion `YPDCAFEIN40` como caso de
estudio y construye un flujo que separa dos objetivos: reproducir el GWAS con
el panel publicado y procesar lecturas FASTQ como ejercicio de control de
calidad, alineamiento, llamado y anotacion de variantes.

Las dos ramas no se mezclan. La matriz PLINK publicada sustenta el GWAS
poblacional. La rama FASTQ es exploratoria y no se usa para asignar
identificadores de genotipo o fenotipo a BioSamples por inferencia. Esa
separacion es importante: una corrida ENA, un BioSample y un aislado de la
matriz publicada no son identificadores intercambiables sin un crosswalk
verificado.

## Materiales y metodos

### Fuentes y fenotipo

Los genotipos proceden de `1011GWASMatrix.tar.gz` y los fenotipos de
`phenoMatrix_35ConditionsNormalizedByYPD.tab.gz`, distribuidos por el
repositorio 1002 Genomes. Se selecciono `YPDCAFEIN40`, un valor cuantitativo
normalizado por YPD para crecimiento en medio con cafeina a 40, segun el
identificador de la matriz fuente. La integracion se hizo por identificador
de individuo (IID), no por el orden de las filas. Los archivos de auditoria
del flujo registran las muestras emparejadas y excluidas.

La matriz de genotipos contiene 1.011 individuos y 83.794 marcadores. Cuarenta
individuos sin valor para el rasgo quedaron fuera del emparejamiento inicial.
La matriz de marcadores usa codigos de alelos numericos (`1` y `2`), no bases
nucleotidicas. Por ello, no se asignan REF/ALT ni consecuencias funcionales a
los marcadores del GWAS; se conservan los codigos originales y el ID de
PLINK.

### Control de calidad y asociacion

Se conservaron los cromosomas nucleares 1-16. Los 925 marcadores del
cromosoma 17 se excluyeron. El control de calidad poblacional aplico
missingness maxima de 10% por muestra y marcador, frecuencia minima del alelo
menor (MAF) de 0,05 y conteo minimo del alelo menor (MAC) de 5. Para PCA, se
aplico pruning por desequilibrio de ligamiento con ventana de 50 marcadores,
paso de 5 y umbral r2 de 0,2; se calcularon diez PCs. La regresion lineal
cuantitativa de PLINK 2 incluyo PC1-PC3 como covariables. El numero de
marcadores evaluados se uso para calcular
`alpha_Bonferroni = 0,05 / M`.

El flujo Snakemake tambien ofrece una rama FASTQ con fastp, BWA-MEM,
SAMtools, BCFtools y SnpEff contra la referencia S288C R64
(`GCF_000146045.2`). Esa anotacion corresponde a variantes llamadas desde
lecturas y no resuelve los alelos codificados de la matriz publicada. La
seleccion predeterminada es una corrida por cada uno de diez BioSamples.
fastp aplica Q20 y longitud minima de 50 bp; BWA-MEM alinea las lecturas,
SAMtools ordena, marca duplicados e indexa los BAM, y BCFtools llama variantes
diploides tras filtrar por calidad de mapeo/base de 20, DP de 5, GQ de 20,
QUAL de 30, bialelia y missingness maxima de 10%. El GWAS exploratorio FASTQ
requiere un crosswalk explicito y comprobado.

## Resultados

| Metrica | Resultado |
|---|---:|
| Individuos en FAM inicial | 1.011 |
| Marcadores iniciales | 83.794 |
| Marcadores del cromosoma 17 excluidos | 925 |
| Individuos emparejados inicialmente con `YPDCAFEIN40` | 971 |
| Individuos retenidos tras QC y con fenotipo | 968 |
| Marcadores nucleares tras QC | 82.721 |
| Marcadores evaluados, M | 82.721 |
| Umbral Bonferroni, 0,05/M | 6,0444 x 10^-7 |
| Marcadores bajo el umbral | 28.444 (34,39%) |
| Varianza explicada por PC1 / PC2 | 32,45% / 12,31% |
| Lambda GC aproximada | 28,53 |

El panel presenta una estructura marcada en los dos primeros componentes
principales (Figura 1). Aunque el modelo incluyo tres PCs, la distribucion de
valores p conserva una inflacion extrema (Figura 3); la lambda GC estimada es
muy superior a 1. Por tanto, el umbral Bonferroni no corrige por si mismo la
confusion por estructura poblacional, parentesco, mezcla de tipos de marcador
u otras desviaciones del modelo.

El marcador con menor valor p fue `3:66729:rs7195`
(p = 3,3104 x 10^-35; beta = -0,0872038; SE = 0,0067631; N = 968). En el
archivo fuente, los alelos aparecen como codigos `2` y `1`, y el alelo de
efecto informado es `1`. Estos codigos no identifican una base ni una
variante REF/ALT. La magnitud del valor p y su paso por Bonferroni se reportan
como estadistica descriptiva, no como una asociacion biologica validada.

![PCA de los genotipos publicados](./figures/pca.png)

**Figura 1.** PCA de 1.008 individuos tras QC. Los porcentajes indican la
fraccion de varianza explicada por cada componente.

![Grafico Manhattan de YPDCAFEIN40](./figures/manhattan.png)

**Figura 2.** Valores p de la regresion lineal por cromosoma. La linea
discontinua muestra el umbral Bonferroni; la inflacion global limita la
interpretacion de los marcadores sobre el umbral.

![Grafico QQ de YPDCAFEIN40](./figures/qq.png)

**Figura 3.** Comparacion de valores p observados y esperados bajo la
hipotesis nula. La desviacion sistematica respecto de la diagonal concuerda
con lambda GC = 28,53.

![Fenotipo por dosis del marcador lider](./figures/genotype_phenotype.png)

**Figura 4.** Distribucion del fenotipo segun la dosis del marcador lider del
GWAS publicado. La figura es descriptiva y no resuelve la inflacion genomica.

![Marcadores antes y despues del QC poblacional](./figures/variants_before_after.png)

**Figura 5.** Marcadores del panel PLINK publicado antes y despues del QC
poblacional (82.869 frente a 82.721). Esta figura no corresponde a las variantes
llamadas desde FASTQ.

### Rama exploratoria FASTQ

Se procesaron las 10 corridas paired-end seleccionadas, una por BioSample.
fastp retuvo entre 29,7 y 40,0 millones de lecturas por muestra; la fraccion
de lecturas retenidas fue 98,0-98,9% y la tasa Q30 posterior al filtrado fue
93,9-96,1% (media 94,3%). SAMtools reporto una tasa de mapeo de 89,8-97,2%
(media 92,4%), cobertura de 95,0-96,0% de las bases de referencia y profundidad
media de 191-272x (media 232x).

| Metrica FASTQ | Resultado |
|---|---:|
| Corridas / BioSamples | 10 / 10 |
| Lecturas post-fastp por muestra | 29,7-40,0 millones (media 34,2 millones) |
| Tasa Q30 post-fastp | 93,9-96,1% (media 94,3%) |
| Lecturas que sobreviven al filtrado | 98,0-98,9% |
| Lecturas mapeadas | 89,8-97,2% (media 92,4%) |
| Bases cubiertas al menos una vez | 95,0-96,0% (media 95,4%) |
| Profundidad media por muestra | 191-272x (media 232x) |
| Variantes crudas | 203.851: 192.016 SNPs y 11.835 indels |
| Variantes tras filtros | 165.769 SNPs bialelicos |
| Variantes anotadas | 165.769 |

![Consecuencias funcionales SnpEff](./figures/functional_consequences.png)

**Figura 6.** Consecuencias funcionales asignadas por SnpEff. Los conteos de
consecuencia corresponden a anotaciones por transcrito y pueden contar una
misma variante mas de una vez.

La anotacion uso SnpEff contra la referencia S288C R64. La base se construyo
sin las comprobaciones CDS/proteina (`-noCheckCds -noCheckProtein`) porque no
se suministraron esos FASTA; por ello, las consecuencias son exploratorias y
deben interpretarse con esa limitacion. La salida completa de anotaciones y
los reportes MultiQC quedan en `results/`, excluidos de Git por su tamano.

## Discusion

El panel ofrece potencia estadistica, pero la estructura entre aislados es
visible y la regresion lineal corregida por PC1-PC3 no fue suficiente para
controlar la inflacion. Que el 34,39% de los marcadores supere un umbral de
significancia corregido es incompatible con una lectura simple de miles de
efectos independientes confirmados. La senal puede reflejar estructura o
parentesco residual, propiedades del rasgo normalizado, marcadores
correlacionados o caracteristicas de la matriz publicada. El QQ plot y lambda
GC son advertencias centrales, no detalles secundarios.

Hay limitaciones adicionales. La fuente publicada no ofrece aqui una
correspondencia confiable entre codigos `1`/`2` y nucleotidos, y su descripcion
indica que puede incluir SNPs y CNVs sin una etiqueta de tipo fiable por
marcador. No se asignaron genes ni consecuencias funcionales al marcador
lider. Tampoco se filtro por ploidia: el archivo PLINK no incluye una etiqueta
fiable para hacerlo. Los valores N de la tabla GWAS pueden variar por datos
faltantes de genotipo.

La rama FASTQ se completo como demostracion del procesamiento y la anotacion,
pero no sustituye al panel poblacional ni produce un GWAS confirmatorio. Diez
muestras no constituyen una poblacion adecuada para estimar asociaciones.
Asimismo, sin un crosswalk documentado no se deben unir sus genotipos a los
fenotipos del panel.

Para una continuacion biologica se recomienda usar un modelo que represente
parentesco y estructura poblacional, validar la codificacion y el tipo de cada
marcador, revisar ploidia, y replicar asociaciones en una cohorte
independiente. La anotacion funcional debe hacerse solo despues de recuperar
alelos y coordenadas compatibles con una referencia.

## Conclusiones

El pipeline reproduce un GWAS poblacional para `YPDCAFEIN40` y genera
resultados estadisticos y visualizaciones trazables. Se observo una estructura
genetica marcada y una inflacion genomica extrema; por ello, no se concluye
que el marcador lider ni los demas hits sean variantes causales o
asociaciones robustas. El resultado responsable es exploratorio y requiere un
modelo de asociacion mas adecuado, verificacion de marcadores y replicacion
antes de cualquier interpretacion funcional.

## Referencias

- Peter, J. et al. (2018). Genome evolution across 1,011 *Saccharomyces
  cerevisiae* isolates. *Nature*, 556, 339-344.
  https://doi.org/10.1038/s41586-018-0030-5
- 1002 Genomes Project. Matriz de genotipos y fenotipos.
  http://1002genomes.u-strasbg.fr/files/
- European Nucleotide Archive. ERP014555 / PRJEB13017.
  https://www.ebi.ac.uk/ena/browser/view/PRJEB13017
- NCBI. *S. cerevisiae* S288C, Assembly GCF_000146045.2.
  https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/
- Herramientas utilizadas: Snakemake 8.25.5, PLINK 2
  (25 Jun 2024), fastp 0.23.4, BWA 0.7.18, SAMtools 1.20, BCFtools 1.20,
  SnpEff 5.2 y MultiQC 1.25.2. El entorno reproducible se define en
  [environment.yaml](../environment.yaml).
