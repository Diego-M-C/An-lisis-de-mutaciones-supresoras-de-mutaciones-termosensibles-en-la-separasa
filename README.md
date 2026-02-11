Genomic Analysis Pipeline for Saccharomyces cerevisiae W303
Overview
Automated bash pipeline for paired-end NGS data analysis in Saccharomyces cerevisiae (W303 strain), designed to identify suppressor mutations from FASTQ files to annotated variant tables.

Features
Quality Control: FastQC reports (pre/post-trimming)

Read Trimming: Trimmomatic adapter removal and quality filtering

Alignment: BWA-MEM mapping to W303 reference genome

Variant Calling: FreeBayes-based SNP/indel detection

Functional Annotation: SnpEff variant annotation (W303 database)

Comparative Analysis: Automatic mutation comparison across sample groups

Output Formats: CSV/TSV tables with detailed variant information

Requirements
Software Dependencies
bash
# Alignment and processing
bwa (>= 0.7.17)
samtools (>= 1.10)
freebayes (>= 1.3.0)

# Quality control
fastqc (>= 0.11.9)
trimmomatic (>= 0.39)

# Variant processing
bgzip (htslib)
tabix (htslib)

# Annotation
java (>= 1.8)
SnpEff (>= 5.0)

# Optional
multiqc (for consolidated QC reports)
python3 (>= 3.6)
Reference Data
W303 Reference Genome: genomas_referencia/W303.fasta

SnpEff W303 Database: $HOME/snpEff/data/W303/

Build with: java -jar ~/snpEff/snpEff.jar build -gff3 -v -noCheckProtein -noCheckCds W303

Trimmomatic Adapters: TruSeq3-PE.fa (Illumina adapters)

Directory Structure
text
project/
├── genomas_control/           # Control samples (baseline)
│   ├── sample1_R1.fq
│   └── sample1_R2.fq
├── genomas_control_terminal/  # Terminal control samples
│   ├── sample2_R1.fq
│   └── sample2_R2.fq
├── genomas_mutacion/          # Mutant samples (experimental)
│   ├── sample3_R1.fq
│   └── sample3_R2.fq
├── genomas_referencia/
│   └── W303.fasta
├── TruSeq3-PE.fa
└── script_analisis_genomico_W303_corregido.sh
Usage
Basic Execution
bash
bash script_analisis_genomico_W303_corregido.sh
Advanced Options
bash
# Dry-run mode (preview commands without execution)
bash script_analisis_genomico_W303_corregido.sh --dry-run

# Verbose mode (detailed execution logs)
bash script_analisis_genomico_W303_corregido.sh --verbose

# Combined options
bash script_analisis_genomico_W303_corregido.sh --dry-run --verbose
Configuration
Edit script header to adjust:

bash
THREADS=8              # Number of CPU threads
SNPEFF_DIR="$HOME/snpEff"
SNPEFF_DB="W303"
Pipeline Workflow
1. Pre-flight Checks
Validates tool availability and versions

Verifies reference genome and database integrity

Checks input directory structure

2. Reference Indexing
BWA index generation

Samtools FASTA indexing

3. Per-Sample Processing
text
FASTQ (R1/R2)
    ↓
FastQC (initial QC)
    ↓
Trimmomatic (adapter removal, quality trimming)
    ↓
FastQC (post-trimming QC)
    ↓
BWA-MEM (alignment to W303)
    ↓
SAMtools (SAM→BAM conversion, sorting)
    ↓
SAMtools fixmate & markdup (duplicate marking)
    ↓
SAMtools flagstat/stats (alignment statistics)
    ↓
FreeBayes (variant calling)
    ↓
bgzip + tabix (VCF compression/indexing)
    ↓
SnpEff (functional annotation)
4. Comparative Analysis
Python script (compare_vcfs.py) generates:

Exclusive mutations: Variants in mutants absent from controls

Strict exclusive mutations: Variants absent from both control groups

Shared mutations: Presence/absence matrix across all mutant samples

Output Files
Directory Structure
text
resultados/
├── vcf_individuales/          # Raw variant calls
│   ├── sample.vcf.gz
│   └── sample.vcf.gz.tbi
├── vcf_anotados/              # SnpEff annotated variants
│   ├── sample_ann.vcf
│   └── sample_stats.csv
├── tablas_csv/                # Comparative tables (CSV)
│   ├── mutaciones_exclusivas_[sample].csv
│   ├── mutaciones_exclusivas_estrictas_[sample].csv
│   └── mutaciones_compartidas_mutantes.csv
└── tablas_tsv/                # Comparative tables (TSV)

qc_reports/
├── fastqc_inicial/
└── fastqc_post_trimming/

logs/
├── pipeline_completo_[timestamp].log
├── errores_detallados_[timestamp].log
├── software_versions.txt
└── alignment_stats/
    ├── [sample]_flagstat.txt
    └── [sample]_stats.txt

temporales/                    # Intermediate files (can be deleted)
├── bam/
├── sam/
└── trimmed/
Table Columns
CSV/TSV tables include:

Column	Description
chrom_original	Original chromosome identifier
chrom	Standardized chromosome name
pos	Genomic position (1-based)
ref	Reference allele
alt	Alternative allele
nuc_change	Nucleotide change notation (c.posREF>ALT)
qual	Variant quality score
depth	Read depth at position
gene	Gene name (common + systematic)
gene_systematic	Systematic gene ID
gene_pos	Position within gene
effect	Variant effect (missense, synonymous, etc.)
impact	Impact prediction (HIGH, MODERATE, LOW, MODIFIER)
aa_change	Amino acid change
Trimmomatic Parameters
text
ILLUMINACLIP:TruSeq3-PE.fa:2:30:10
LEADING:3
TRAILING:3
SLIDINGWINDOW:4:20
MINLEN:36
FreeBayes Parameters
text
--min-base-quality 20      # Minimum base quality
--min-mapping-quality 30   # Minimum mapping quality
--min-coverage 10          # Minimum read depth
-p 1                       # Ploidy (haploid)
Troubleshooting
Common Issues
Missing SnpEff database:

bash
cd $HOME/snpEff
java -jar snpEff.jar build -gff3 -v -noCheckProtein -noCheckCds W303
Low variant count (<10):

Check alignment statistics in logs/alignment_stats/

Verify read quality in FastQC reports

Ensure correct reference genome

Memory errors:

Reduce THREADS value

Increase Java heap size: -Xmx4g → -Xmx8g

Missing files:

Run with --verbose to identify problematic steps

Check error log: logs/errores_detallados_[timestamp].log

Performance
Runtime: ~15-30 min per sample (8 threads, 30x coverage)

Disk Space: ~5-10 GB per sample (including temporaries)

Memory: ~4-8 GB RAM

Citation
If using this pipeline, please cite:

BWA: Li H. (2013) Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997

FreeBayes: Garrison E, Marth G. (2012) Haplotype-based variant detection from short-read sequencing. arXiv:1207.3907

SnpEff: Cingolani P, et al. (2012) A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. Fly 6(2):80-92

Author
Diego Muñoz Casinos
Biomedical Engineer | Bioinformatician
Date: 2025-10-25

License
This pipeline is provided as-is for research purposes.

Pipeline de Análisis Genómico para Saccharomyces cerevisiae W303
Descripción General
Pipeline automatizado en bash para análisis de datos NGS paired-end en Saccharomyces cerevisiae (cepa W303), diseñado para identificar mutaciones supresoras desde archivos FASTQ hasta tablas de variantes anotadas.

Características
Control de Calidad: Informes FastQC (pre/post-trimming)

Recorte de Lecturas: Eliminación de adaptadores y filtrado de calidad con Trimmomatic

Alineamiento: Mapeo con BWA-MEM al genoma de referencia W303

Detección de Variantes: Identificación de SNPs/indels con FreeBayes

Anotación Funcional: Anotación de variantes con SnpEff (base de datos W303)

Análisis Comparativo: Comparación automática de mutaciones entre grupos de muestras

Formatos de Salida: Tablas CSV/TSV con información detallada de variantes

Requisitos
Dependencias de Software
bash
# Alineamiento y procesamiento
bwa (>= 0.7.17)
samtools (>= 1.10)
freebayes (>= 1.3.0)

# Control de calidad
fastqc (>= 0.11.9)
trimmomatic (>= 0.39)

# Procesamiento de variantes
bgzip (htslib)
tabix (htslib)

# Anotación
java (>= 1.8)
SnpEff (>= 5.0)

# Opcional
multiqc (para informes consolidados de QC)
python3 (>= 3.6)
Datos de Referencia
Genoma de Referencia W303: genomas_referencia/W303.fasta

Base de Datos SnpEff W303: $HOME/snpEff/data/W303/

Construir con: java -jar ~/snpEff/snpEff.jar build -gff3 -v -noCheckProtein -noCheckCds W303

Adaptadores Trimmomatic: TruSeq3-PE.fa (adaptadores Illumina)

Estructura de Directorios
text
proyecto/
├── genomas_control/           # Muestras control (línea base)
│   ├── muestra1_R1.fq
│   └── muestra1_R2.fq
├── genomas_control_terminal/  # Muestras control terminal
│   ├── muestra2_R1.fq
│   └── muestra2_R2.fq
├── genomas_mutacion/          # Muestras mutantes (experimentales)
│   ├── muestra3_R1.fq
│   └── muestra3_R2.fq
├── genomas_referencia/
│   └── W303.fasta
├── TruSeq3-PE.fa
└── script_analisis_genomico_W303_corregido.sh
Uso
Ejecución Básica
bash
bash script_analisis_genomico_W303_corregido.sh
Opciones Avanzadas
bash
# Modo dry-run (previsualizar comandos sin ejecutar)
bash script_analisis_genomico_W303_corregido.sh --dry-run

# Modo verbose (logs de ejecución detallados)
bash script_analisis_genomico_W303_corregido.sh --verbose

# Opciones combinadas
bash script_analisis_genomico_W303_corregido.sh --dry-run --verbose
Configuración
Editar la cabecera del script para ajustar:

bash
THREADS=8              # Número de hilos de CPU
SNPEFF_DIR="$HOME/snpEff"
SNPEFF_DB="W303"
Flujo de Trabajo del Pipeline
1. Verificaciones Previas
Valida disponibilidad y versiones de herramientas

Verifica integridad del genoma de referencia y base de datos

Comprueba estructura de directorios de entrada

2. Indexación de Referencia
Generación de índice BWA

Indexación FASTA con Samtools

3. Procesamiento por Muestra
text
FASTQ (R1/R2)
    ↓
FastQC (QC inicial)
    ↓
Trimmomatic (eliminación de adaptadores, recorte por calidad)
    ↓
FastQC (QC post-trimming)
    ↓
BWA-MEM (alineamiento a W303)
    ↓
SAMtools (conversión SAM→BAM, ordenamiento)
    ↓
SAMtools fixmate & markdup (marcado de duplicados)
    ↓
SAMtools flagstat/stats (estadísticas de alineamiento)
    ↓
FreeBayes (detección de variantes)
    ↓
bgzip + tabix (compresión/indexación VCF)
    ↓
SnpEff (anotación funcional)
4. Análisis Comparativo
El script Python (compare_vcfs.py) genera:

Mutaciones exclusivas: Variantes en mutantes ausentes en controles

Mutaciones exclusivas estrictas: Variantes ausentes en ambos grupos control

Mutaciones compartidas: Matriz de presencia/ausencia en todas las muestras mutantes

Archivos de Salida
Estructura de Directorios
text
resultados/
├── vcf_individuales/          # Llamadas de variantes en bruto
│   ├── muestra.vcf.gz
│   └── muestra.vcf.gz.tbi
├── vcf_anotados/              # Variantes anotadas con SnpEff
│   ├── muestra_ann.vcf
│   └── muestra_stats.csv
├── tablas_csv/                # Tablas comparativas (CSV)
│   ├── mutaciones_exclusivas_[muestra].csv
│   ├── mutaciones_exclusivas_estrictas_[muestra].csv
│   └── mutaciones_compartidas_mutantes.csv
└── tablas_tsv/                # Tablas comparativas (TSV)

qc_reports/
├── fastqc_inicial/
└── fastqc_post_trimming/

logs/
├── pipeline_completo_[timestamp].log
├── errores_detallados_[timestamp].log
├── software_versions.txt
└── alignment_stats/
    ├── [muestra]_flagstat.txt
    └── [muestra]_stats.txt

temporales/                    # Archivos intermedios (se pueden eliminar)
├── bam/
├── sam/
└── trimmed/
Columnas de las Tablas
Las tablas CSV/TSV incluyen:

Columna	Descripción
chrom_original	Identificador de cromosoma original
chrom	Nombre de cromosoma estandarizado
pos	Posición genómica (base 1)
ref	Alelo de referencia
alt	Alelo alternativo
nuc_change	Notación de cambio nucleotídico (c.posREF>ALT)
qual	Puntuación de calidad de variante
depth	Profundidad de lectura en la posición
gene	Nombre del gen (común + sistemático)
gene_systematic	ID sistemático del gen
gene_pos	Posición dentro del gen
effect	Efecto de la variante (missense, synonymous, etc.)
impact	Predicción de impacto (HIGH, MODERATE, LOW, MODIFIER)
aa_change	Cambio de aminoácido
Parámetros de Trimmomatic
text
ILLUMINACLIP:TruSeq3-PE.fa:2:30:10
LEADING:3
TRAILING:3
SLIDINGWINDOW:4:20
MINLEN:36
Parámetros de FreeBayes
text
--min-base-quality 20      # Calidad mínima de base
--min-mapping-quality 30   # Calidad mínima de mapeo
--min-coverage 10          # Profundidad mínima de lectura
-p 1                       # Ploidía (haploide)
Resolución de Problemas
Problemas Comunes
Base de datos SnpEff faltante:

bash
cd $HOME/snpEff
java -jar snpEff.jar build -gff3 -v -noCheckProtein -noCheckCds W303
Número bajo de variantes (<10):

Verificar estadísticas de alineamiento en logs/alignment_stats/

Revisar calidad de lecturas en informes FastQC

Asegurar genoma de referencia correcto

Errores de memoria:

Reducir valor de THREADS

Aumentar tamaño del heap de Java: -Xmx4g → -Xmx8g

Archivos faltantes:

Ejecutar con --verbose para identificar pasos problemáticos

Revisar log de errores: logs/errores_detallados_[timestamp].log

Rendimiento
Tiempo de ejecución: ~15-30 min por muestra (8 hilos, cobertura 30x)

Espacio en disco: ~5-10 GB por muestra (incluyendo temporales)

Memoria: ~4-8 GB RAM

Citas
Si utiliza este pipeline, por favor cite:

BWA: Li H. (2013) Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997

FreeBayes: Garrison E, Marth G. (2012) Haplotype-based variant detection from short-read sequencing. arXiv:1207.3907

SnpEff: Cingolani P, et al. (2012) A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. Fly 6(2):80-92

Autor
Diego Muñoz Casinos
Ingeniero Biomédico | Bioinformático
Fecha: 2025-10-25

Licencia
Este pipeline se proporciona tal cual para fines de investigación.
