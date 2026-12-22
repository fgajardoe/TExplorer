# texplorer-pipeline

Este pipeline calcula el índice de Jaccard entre familias de elementos transponibles (TE) y genes con expresión diferencial.

El índice mide si una familia de TE aparece cerca de un conjunto de genes más de lo que se espera por coincidencia de conjuntos.

```
J = |A ∩ B| / |A ∪ B|
```

- `A`: transcritos del conjunto de genes DE.
- `B`: transcritos que tienen al menos una inserción de esa familia de TE en la región examinada.

## Estructura del repositorio

```
texplorer-pipeline/
├── Snakefile                 # Workflow principal
├── *.yaml                    # Configuraciones de cada corrida
├── scr/                      # Scripts del análisis
├── lib/                      # Funciones compartidas de R
├── data/                     # Datos de anotación y bases auxiliares
├── .snakemake/               # Metadatos y logs de Snakemake
├── *.tsv                     # Tablas de expresión diferencial
├── *.lst                     # Listas de genes y transcritos
├── *.RData                   # Tablas intermedias y resultados
└── *.pdf                     # Figuras
```

Git conserva el código y la configuración. Las tablas, figuras y carpetas pesadas quedan fuera del repositorio.

## Archivos de código

| Ruta | Función |
|---|---|
| `Snakefile` | Define las reglas del workflow |
| `*.yaml` | Define prefijo, entradas y parámetros |
| `scr/buildTable.R` | Cruza TEs con regiones de transcritos |
| `scr/calcJaccardIndex.v2.R` | Calcula el índice de Jaccard |
| `scr/unifyTEtables.R` | Une las tablas con Jaccard |
| `scr/plotHistograms.R` | Genera histogramas |
| `scr/plotBoxplots.R` | Genera diagramas de caja |
| `lib/TEabundance.R` | Construye tablas y matrices de abundancia de TE |
| `lib/TEcorrelations.R` | Calcula el índice de Jaccard |
| `lib/base-complement.R` | Carga objetos R |

## Entradas

| Archivo | Contenido |
|---|---|
| `danRer11.txdb` | Anotación de transcritos de pez cebra |
| `danRer11.rmgr` | Anotación de inserciones de TE |
| `danRer11.TEclassification.RData` | Clasificación de familias, superfamilias y órdenes |
| `gene-longest-isoform-equivalence.eq` | Equivalencia entre gen e isoforma más larga |
| `*.tsv` | Tabla de expresión diferencial con columna `logFC` |

## Parámetros de configuración

Cada archivo YAML define una corrida.

| Parámetro | Valor usado | Significado |
|---|---|---|
| `prefix` | nombre de la corrida | Prefijo de todos los archivos de salida |
| `flankingRegionSize` | `1000` | Tamaño del flanco en pares de bases |
| `FocusOnRegions` | `upstream`, `downstream` | Regiones examinadas |
| `TEorientationAwareForJaccardCalculation` | `T` | Calcula sentido y antisentido por separado |
| `TEorders` | `LINE,SINE,DNA,LTR` | Órdenes de TE incluidos |
| `TElevel` | `TEfam` | Nivel de resumen: familia de TE |

## Regiones del análisis

Las corridas de este repositorio usan solo regiones flanqueantes:

- 1000 bp río arriba del inicio del transcrito
- 1000 bp río abajo del final del transcrito

`scr/buildTable.R` también puede construir tablas para `transcripts`, `exons`, `introns` y `promoters`. Esas regiones no forman parte de las configuraciones actuales.

## Flujo del workflow

Snakemake ejecuta estas reglas:

1. `makeTEtable`  
   Cruza cada transcrito con las inserciones de TE en el flanco de 1000 bp. Produce una tabla por región.

2. `produceListsForUpAndDownRegulatedGenes`  
   Lee la tabla DE. Asigna a `UpRegulated` los genes con `logFC > 0` y a `DownRegulated` los genes restantes.

3. `getLongestIsoformTxIDfromGeneNamesLst`  
   Convierte cada nombre de gen al identificador de su isoforma más larga.

4. `getJaccardDEuniverse`  
   Une las listas de transcritos sobreexpresados y subexpresados. Ese conjunto es el universo del cálculo.

5. `calcTEjaccardFromLst`  
   Calcula el índice de Jaccard para cada familia de TE. El cálculo se hace por región, por orientación y por tipo de regulación.

6. `unifyTEtables`  
   Une las cuatro tablas resultantes en `prefix.UnifiedTEtable.RData`.

7. `plotHistograms` y `plotBoxplots`  
   Generan las figuras finales.

La regla `all` pide estos dos archivos:

- `prefix.jaccardHistograms.pdf`
- `prefix.jaccardBoxplots.pdf`

## Cálculo del índice de Jaccard

Para cada familia de TE, el pipeline construye dos vectores binarios sobre el universo de transcritos DE:

- Un transcrito vale `1` si pertenece al conjunto de genes sobreexpresados o subexpresados.
- Un transcrito vale `1` si tiene al menos una inserción de esa familia en el flanco.

Luego calcula el índice de Jaccard entre ambos vectores.

El cálculo se repite para:

- región río arriba y región río abajo
- inserciones en sentido y en antisentido
- genes sobreexpresados y genes subexpresados

## Salidas

| Archivo | Contenido |
|---|---|
| `prefix.TEtable.upstream-regions.flank-1000bp.RData` | Cruces TE-transcrito río arriba |
| `prefix.TEtable.downstream-regions.flank-1000bp.RData` | Cruces TE-transcrito río abajo |
| `prefix.UpRegulated.lst` | Genes sobreexpresados |
| `prefix.DownRegulated.lst` | Genes subexpresados |
| `prefix.*.mrnaId.lst` | Transcritos de la isoforma más larga |
| `prefix.allDE.mrnaId.lst` | Universo de transcritos DE |
| `prefix.TEtable.*.wJaccardFor*.RData` | Tablas con el índice de Jaccard |
| `prefix.UnifiedTEtable.RData` | Tabla unificada |
| `prefix.jaccardHistograms.pdf` | Histogramas del índice |
| `prefix.jaccardBoxplots.pdf` | Diagramas de caja del índice |

## Configuraciones

| Archivo | Conjunto de genes |
|---|---|
| `Milash-et-al-60hpf.yaml` | Genes DE de Milash a 60 hpf |
| `Milash-et-al-72hpf.yaml` | Genes DE de Milash a 72 hpf |
| `Long-et-al-HypoxiaDE.yaml` | Genes DE por hipoxia de Long |
| `Long-et-al-ColdDE.yaml` | Genes DE por frío de Long |
| `Random-ctrl.yaml` | Control con genes al azar |
| `Intercept.yaml` | Referencia con todos los genes |

`Random-ctrl` e `Intercept` usan listas de genes preparadas. El YAML de esas corridas nombra una tabla DE auxiliar.

## Ejecución

El workflow usa Docker con la imagen `fgajardoe/r-custom:latest`.

```bash
cd /home/felip/dump/texplorer-pipeline
snakemake --configfile Milash-et-al-72hpf.yaml --cores 3
```

Cambia el archivo YAML para ejecutar otra configuración.

## Scripts fuera del workflow activo

Estos archivos están en el repositorio. El `Snakefile` actual no los llama.

| Archivo | Función original |
|---|---|
| `scr/buildAbundanceMatrices.R` | Construye matrices de abundancia |
| `scr/calcJaccardIndex.R` | Versión anterior del cálculo de Jaccard |
| `scr/calcJaccardIndexAtSuperfamLevel.R` | Cálculo a nivel de superfamilia |
| `scr/calcJaccardIndexUsingAllTranscripts.R` | Cálculo con todos los transcritos |
| `scr/compareUpstreamVsDownstreamJaccardIndexByTEfam.R` | Comparación río arriba contra río abajo |

La regla `compareJaccardDistributions` también está en el `Snakefile`, pero la regla `all` no la usa.
