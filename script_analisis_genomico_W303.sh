#!/bin/bash
# =====================================================================
# PIPELINE DE ANÁLISIS GENÓMICO - Saccharomyces cerevisiae W303
# Fecha: 2025-10-25
# Autor: Diego Muñoz Casinos
# 
# DESCRIPCIÓN:
# Script para análisis automatizado de datos paired-end NGS adaptado a S. cerevisiae (W303)
# desde archivos FASTQ hasta tablas finales de mutaciones supresoras
# 
# FUNCIONALIDAD:
# - Control de calidad con FastQC
# - Trimming con Trimmomatic
# - Alineamiento con BWA-MEM a genoma W303
# - Variant calling con FreeBayes
# - Anotación funcional con SnpEff (base de datos W303)
# - Comparación de mutaciones y generación de tablas CSV/TSV
# 
# REQUISITOS:
# - Base de datos SnpEff W303 en: $HOME/snpEff/data/W303/
# - Genoma de referencia W303.fasta en: genomas_referencia/
# - Archivo de adaptadores: TruSeq3-PE.fa
# 
# USO:
# bash script_analisis_genomico_W303_corregido.sh [--dry-run] [--verbose]
# =====================================================================

set -euo pipefail

# ======================== CONFIGURACIÓN GLOBAL ========================

# Número de threads a utilizar
THREADS=8

# Directorio donde se encuentra SnpEff (ajustar según instalación)
SNPEFF_DIR="$HOME/snpEff"

# Base de datos SnpEff para W303 (construida previamente)
SNPEFF_DB="W303"

# Colores para output
readonly RED='\033[0;31m'
readonly GREEN='\033[0;32m'
readonly YELLOW='\033[1;33m'
readonly BLUE='\033[0;34m'
readonly MAGENTA='\033[0;35m'
readonly CYAN='\033[0;36m'
readonly NC='\033[0m' # No Color

# Variables de modo
DRY_RUN=false
VERBOSE=false

# ====================== FUNCIONES DE UTILIDAD =========================

# Función de logging avanzada (CORREGIDA)
log_message() {
    local level=$1
    shift
    local message="$@"
    local timestamp=$(date '+%Y-%m-%d %H:%M:%S')
    local log_file="${LOG_FILE:-pipeline.log}"

    case $level in
        INFO)
            echo -e "${BLUE}[$timestamp] [INFO]${NC} $message" | tee -a "$log_file"
            ;;
        SUCCESS)
            echo -e "${GREEN}[$timestamp] [SUCCESS]${NC} $message" | tee -a "$log_file"
            ;;
        WARNING)
            echo -e "${YELLOW}[$timestamp] [WARNING]${NC} $message" | tee -a "$log_file"
            ;;
        ERROR)
            echo -e "${RED}[$timestamp] [ERROR]${NC} $message" | tee -a "$log_file"
            ;;
        STEP)
            echo -e "${MAGENTA}[$timestamp] [STEP]${NC} $message" | tee -a "$log_file"
            ;;
    esac
}

# Función para mostrar barra de progreso
show_progress() {
    local current=$1
    local total=$2
    local task=$3
    local percent=$((current * 100 / total))
    local bar_length=50
    local filled=$((percent * bar_length / 100))
    
    printf "\r${CYAN}[%-${bar_length}s] %d%% - %s${NC}" \
        "$(printf '#%.0s' $(seq 1 $filled))" \
        "$percent" \
        "$task"
    
    if [ $current -eq $total ]; then
        echo ""
    fi
}

# Función para verificar existencia y contenido de directorios
check_directory() {
    local dir=$1
    local extension=$2
    local description=$3
    
    if [ ! -d "$dir" ]; then
        log_message ERROR "Directorio no encontrado: $dir"
        return 1
    fi
    
    local file_count=$(ls -1 "$dir"/*.$extension 2>/dev/null | wc -l)
    if [ $file_count -eq 0 ]; then
        log_message ERROR "No se encontraron archivos *.$extension en $dir"
        return 1
    fi
    
    log_message SUCCESS "Directorio $description verificado: $file_count archivos *.$extension"
    return 0
}

# Función para verificar herramientas necesarias
check_required_tools() {
    local tools=("bwa" "samtools" "freebayes" "fastqc" "trimmomatic" "bgzip" "tabix" "java")
    local missing_tools=()
    
    log_message INFO "Verificando herramientas necesarias..."
    
    for tool in "${tools[@]}"; do
        if ! command -v $tool &> /dev/null; then
            missing_tools+=($tool)
            log_message ERROR "Herramienta no encontrada: $tool"
        else
            if [ "$VERBOSE" = true ]; then
                local version=$($tool --version 2>&1 | head -n1 || echo "versión desconocida")
                log_message INFO "$tool detectado: $version"
            fi
        fi
    done
    
    # Verificar SnpEff
    if [ ! -f "$SNPEFF_DIR/snpEff.jar" ]; then
        log_message ERROR "SnpEff no encontrado en $SNPEFF_DIR"
        missing_tools+=("SnpEff")
    fi
    
    # Verificar base de datos W303
    if [ ! -f "$SNPEFF_DIR/data/W303/snpEffectPredictor.bin" ]; then
        log_message ERROR "Base de datos SnpEff W303 no encontrada en $SNPEFF_DIR/data/W303/"
        log_message INFO "Construya la base de datos con: java -jar ~/snpEff/snpEff.jar build -gff3 -v -noCheckProtein -noCheckCds W303"
        missing_tools+=("SnpEff-W303-DB")
    fi
    
    if [ ${#missing_tools[@]} -gt 0 ]; then
        log_message ERROR "Faltan herramientas: ${missing_tools[*]}"
        log_message INFO "Ejecute primero: bash verificacion_herramientas.sh"
        exit 1
    fi
    
    log_message SUCCESS "Todas las herramientas verificadas correctamente"
}

# Función para verificar integridad de archivos
check_file_integrity() {
    local file=$1
    if [ ! -s "$file" ]; then
        log_message ERROR "Archivo vacío o inexistente: $file"
        return 1
    fi
    return 0
}

# Función para ejecutar comandos (respeta dry-run)
execute_command() {
    local cmd="$@"
    
    if [ "$VERBOSE" = true ]; then
        log_message INFO "Ejecutando: $cmd"
    fi
    
    if [ "$DRY_RUN" = true ]; then
        log_message INFO "[DRY-RUN] $cmd"
        return 0
    else
        eval $cmd
        return $?
    fi
}

# Función para limpiar archivos temporales
cleanup_temp_files() {
    local pattern=$1
    log_message INFO "Limpiando archivos temporales: $pattern"
    rm -f $pattern
}

# Banner del pipeline
show_banner() {
    echo ""
    echo "=================================================================="
    echo "     PIPELINE DE ANÁLISIS GENÓMICO - Saccharomyces cerevisiae"
    echo "=================================================================="
    echo ""
    echo "  Análisis de Mutaciones Supresoras - Datos Paired-End"
    echo "  Genoma de Referencia: W303"
    echo "  Base de Datos SnpEff: W303"
    echo "  Versión: 1.1 (Corregido)"
    echo "  Threads: $THREADS"
    echo "  Fecha de ejecución: $(date '+%Y-%m-%d %H:%M:%S')"
    echo ""
    echo "=================================================================="
    echo ""
}

# ====================== INICIO DEL PIPELINE ===========================

# Procesar argumentos de línea de comandos
while [[ $# -gt 0 ]]; do
    case $1 in
        --dry-run)
            DRY_RUN=true
            shift
            ;;
        --verbose|-v)
            VERBOSE=true
            shift
            ;;
        --help|-h)
            echo "Uso: $0 [--dry-run] [--verbose|-v] [--help|-h]"
            echo ""
            echo "Opciones:"
            echo "  --dry-run       Muestra los comandos sin ejecutarlos"
            echo "  --verbose       Muestra información detallada de ejecución"
            echo "  --help          Muestra esta ayuda"
            echo ""
            echo "Requisitos previos:"
            echo "  - Base de datos SnpEff W303 en: $HOME/snpEff/data/W303/"
            echo "  - Genoma W303.fasta en: genomas_referencia/"
            echo "  - Archivo TruSeq3-PE.fa en directorio actual"
            exit 0
            ;;
        *)
            echo "Opción desconocida: $1"
            echo "Use --help para ver las opciones disponibles"
            exit 1
            ;;
    esac
done

# Mostrar banner
show_banner

# Directorio de trabajo (donde se ejecuta el script)
WORK_DIR=$(pwd)

# Crear archivo de log principal ANTES de usar log_message
mkdir -p "$WORK_DIR/logs"
LOG_FILE="$WORK_DIR/logs/pipeline_completo_$(date +%Y%m%d_%H%M%S).log"
ERROR_LOG="$WORK_DIR/logs/errores_detallados_$(date +%Y%m%d_%H%M%S).log"
SOFTWARE_VERSIONS="$WORK_DIR/logs/software_versions.txt"

log_message INFO "Directorio de trabajo: $WORK_DIR"

# Crear estructura de directorios para resultados
log_message STEP "Creando estructura de directorios..."
mkdir -p "$WORK_DIR/resultados/vcf_individuales"
mkdir -p "$WORK_DIR/resultados/vcf_anotados"
mkdir -p "$WORK_DIR/resultados/tablas_csv"
mkdir -p "$WORK_DIR/resultados/tablas_tsv"
mkdir -p "$WORK_DIR/temporales/bam"
mkdir -p "$WORK_DIR/temporales/sam"
mkdir -p "$WORK_DIR/temporales/trimmed"
mkdir -p "$WORK_DIR/logs/alignment_stats"
mkdir -p "$WORK_DIR/qc_reports/fastqc_inicial"
mkdir -p "$WORK_DIR/qc_reports/fastqc_post_trimming"

log_message SUCCESS "Estructura de directorios creada"

# Registro de versiones de software (versión corregida sin timeout)
log_message INFO "Registrando versiones de software..."
{
    echo "=================================================================="
    echo "VERSIONES DE SOFTWARE - $(date '+%Y-%m-%d %H:%M:%S')"
    echo "=================================================================="
    echo ""
    
    # Usar timeout para evitar congelamientos
    echo "BWA: $(command -v bwa > /dev/null && echo 'instalado' || echo 'no disponible')"
    echo "Samtools: $(timeout 2 samtools --version 2>&1 | head -n1 || echo 'timeout o no disponible')"
    echo "FreeBayes: $(timeout 2 freebayes --version 2>&1 | head -n1 || echo 'timeout o no disponible')"
    echo "FastQC: $(timeout 2 fastqc --version 2>&1 || echo 'timeout o no disponible')"
    echo "Trimmomatic: $(timeout 2 trimmomatic -version 2>&1 || echo 'timeout o no disponible')"
    echo "bgzip: $(command -v bgzip > /dev/null && echo 'instalado' || echo 'no disponible')"
    echo "tabix: $(command -v tabix > /dev/null && echo 'instalado' || echo 'no disponible')"
    echo "Java: $(timeout 2 java -version 2>&1 | head -n1 || echo 'timeout o no disponible')"
    echo "SnpEff: $(timeout 3 java -jar $SNPEFF_DIR/snpEff.jar -version 2>&1 | head -n1 || echo 'timeout o no disponible')"
    echo "SnpEff DB: W303 (custom build)"
    echo ""
} > "$SOFTWARE_VERSIONS"
log_message SUCCESS "Versiones de software registradas en $SOFTWARE_VERSIONS"

# Verificar herramientas
check_required_tools

# ==================== VERIFICACIÓN DE DIRECTORIOS =====================

log_message STEP "Verificando directorios de entrada..."

# Verificar existencia de directorios requeridos
required_dirs=("genomas_control" "genomas_control_terminal" "genomas_mutacion" "genomas_referencia")
for dir in "${required_dirs[@]}"; do
    if [ ! -d "$WORK_DIR/$dir" ]; then
        log_message ERROR "Directorio requerido no encontrado: $dir"
        log_message INFO "Cree el directorio y coloque los archivos apropiados"
        exit 1
    fi
done

# Verificar contenido de directorios
check_directory "$WORK_DIR/genomas_control" "fq" "genomas control" || exit 1
check_directory "$WORK_DIR/genomas_control_terminal" "fq" "genomas control terminal" || exit 1
check_directory "$WORK_DIR/genomas_mutacion" "fq" "genomas mutación" || exit 1

# Verificar archivo de adaptadores Trimmomatic
if [ ! -f "$WORK_DIR/TruSeq3-PE.fa" ]; then
    log_message ERROR "Archivo de adaptadores TruSeq3-PE.fa no encontrado en $WORK_DIR"
    log_message INFO "Copie el archivo TruSeq3-PE.fa al directorio del proyecto"
    exit 1
fi
log_message SUCCESS "Archivo de adaptadores TruSeq3-PE.fa verificado"

# Verificar genoma de referencia W303
REF_GENOME="$WORK_DIR/genomas_referencia/W303.fasta"
REF_NAME="W303"

if [ ! -f "$REF_GENOME" ]; then
    log_message ERROR "Genoma de referencia W303 no encontrado: $REF_GENOME"
    log_message INFO "Descargue el genoma W303.fasta y colóquelo en genomas_referencia/"
    exit 1
fi

log_message SUCCESS "Genoma de referencia W303 verificado: $REF_GENOME"
log_message SUCCESS "Todos los directorios de entrada verificados"

# ================ INDEXACIÓN DEL GENOMA DE REFERENCIA =================

log_message STEP "Verificando índices del genoma de referencia W303..."

if [ ! -f "${REF_GENOME}.bwt" ]; then
    log_message INFO "Indexando genoma de referencia con BWA..."
    execute_command "bwa index $REF_GENOME 2>> $ERROR_LOG"
    log_message SUCCESS "Indexación con BWA completada"
else
    log_message INFO "Índices BWA ya existen"
fi

if [ ! -f "${REF_GENOME}.fai" ]; then
    log_message INFO "Indexando genoma de referencia con Samtools..."
    execute_command "samtools faidx $REF_GENOME 2>> $ERROR_LOG"
    log_message SUCCESS "Indexación con Samtools completada"
else
    log_message INFO "Índice Samtools ya existe"
fi

# ============== FUNCIÓN PARA PROCESAR UNA MUESTRA =====================

process_sample() {
    local R1=$1
    local R2=$2
    local sample_type=$3  # "control", "control_terminal", o "mutacion"
    
    # Extraer nombre base de la muestra
    local sample_name=$(basename "$R1" | sed 's/_R1\.fq$//')
    local log_prefix="[$sample_type:$sample_name]"
    
    log_message INFO "$log_prefix Procesando muestra..."
    
    # Definir rutas de archivos
    local trimmed_R1="$WORK_DIR/temporales/trimmed/${sample_name}_trimmed_R1.fq"
    local trimmed_R2="$WORK_DIR/temporales/trimmed/${sample_name}_trimmed_R2.fq"
    local trimmed_R1_unpaired="$WORK_DIR/temporales/trimmed/${sample_name}_trimmed_R1_unpaired.fq"
    local trimmed_R2_unpaired="$WORK_DIR/temporales/trimmed/${sample_name}_trimmed_R2_unpaired.fq"
    local sam_file="$WORK_DIR/temporales/sam/${sample_name}.sam"
    local bam_unsorted="$WORK_DIR/temporales/bam/${sample_name}.unsorted.bam"
    local bam_sorted="$WORK_DIR/temporales/bam/${sample_name}.sorted.bam"
    local vcf_file="$WORK_DIR/resultados/vcf_individuales/${sample_name}.vcf"
    local vcf_gz="$WORK_DIR/resultados/vcf_individuales/${sample_name}.vcf.gz"
    local vcf_ann="$WORK_DIR/resultados/vcf_anotados/${sample_name}_ann.vcf"
    
    # 1. FastQC inicial
    log_message INFO "$log_prefix Ejecutando FastQC inicial..."
    execute_command "fastqc -q -t $THREADS -o $WORK_DIR/qc_reports/fastqc_inicial $R1 $R2 2>> $ERROR_LOG"
    
    # 2. Trimming con Trimmomatic
    log_message INFO "$log_prefix Ejecutando trimming con Trimmomatic..."
    local trimmomatic_cmd="trimmomatic PE -threads $THREADS -phred33 \
        $R1 $R2 \
        $trimmed_R1 $trimmed_R1_unpaired \
        $trimmed_R2 $trimmed_R2_unpaired \
        ILLUMINACLIP:TruSeq3-PE.fa:2:30:10 \
        LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36 \
        2>> $ERROR_LOG"
    
    execute_command "$trimmomatic_cmd"
    
    # Verificar integridad post-trimming
    check_file_integrity "$trimmed_R1" || return 1
    check_file_integrity "$trimmed_R2" || return 1
    
    # 3. FastQC post-trimming
    log_message INFO "$log_prefix Ejecutando FastQC post-trimming..."
    execute_command "fastqc -q -t $THREADS -o $WORK_DIR/qc_reports/fastqc_post_trimming $trimmed_R1 $trimmed_R2 2>> $ERROR_LOG"
    
    # 4. Alineamiento con BWA-MEM
    log_message INFO "$log_prefix Ejecutando alineamiento con BWA-MEM..."
    local start_time=$(date +%s)
    
    local bwa_cmd="bwa mem -t $THREADS -M \
        -R '@RG\tID:${sample_name}\tSM:${sample_name}\tPL:ILLUMINA\tLB:${sample_name}' \
        $REF_GENOME $trimmed_R1 $trimmed_R2 \
        2>> $ERROR_LOG > $sam_file"
    
    execute_command "$bwa_cmd"
    
    local end_time=$(date +%s)
    local elapsed=$((end_time - start_time))
    log_message SUCCESS "$log_prefix Alineamiento completado en ${elapsed}s"
    
    check_file_integrity "$sam_file" || return 1
    
    # 5. Conversión SAM a BAM, ordenamiento e indexación
    log_message INFO "$log_prefix Convirtiendo SAM a BAM y ordenando..."
    execute_command "samtools view -@ $THREADS -Sb $sam_file -o $bam_unsorted 2>> $ERROR_LOG"
    execute_command "samtools sort -@ $THREADS -o $bam_sorted $bam_unsorted 2>> $ERROR_LOG"
    execute_command "samtools index -@ $THREADS $bam_sorted 2>> $ERROR_LOG"
    
    check_file_integrity "$bam_sorted" || return 1
    
    #6. Marcar duplicados (requiere fixmate primero)
    log_message INFO "$log_prefix Ejecutando fixmate y marcando duplicados..."
    
    # Paso 1: Ordenar por nombre (requerido para fixmate)
    local bam_namesort="$WORK_DIR/temporales/bam/${sample_name}.namesort.bam"
    execute_command "samtools sort -@ $THREADS -n -o $bam_namesort $bam_unsorted 2>> $ERROR_LOG"

    #Paso 2: Fixmate 
    local bam_fixmate="$WORK_DIR/temporales/bam/${sample_name}.fixmate.bam"
    execute_command "samtools fixmate -@ $THREADS -m $bam_namesort $bam_fixmate 2>> $ERROR_LOG"

    #Paso 3: ordenar por coordenadas
    execute_command "samtools sort -@ $THREADS -o $bam_sorted $bam_fixmate 2>> $ERROR_LOG"

    #Paso 4: Marcar duplicados
    local bam_markdup="$WORK_DIR/temporales/bam/${sample_name}.sorted.markdup.bam"
    execute_command "samtools markdup -@ $THREADS $bam_sorted $bam_markdup 2>> $ERROR_LOG"

    #Paso 5: Indexar
    execute_command "samtools index -@ $THREADS $bam_markdup 2>> $ERROR_LOG"

    #Limpiar archivos intermedios
    rm -f $bam_namesort $bam_fixmate

    
    # 7. Estadísticas de alineamiento
    log_message INFO "$log_prefix Generando estadísticas de alineamiento..."
    execute_command "samtools flagstat $bam_markdup > $WORK_DIR/logs/alignment_stats/${sample_name}_flagstat.txt 2>> $ERROR_LOG"
    execute_command "samtools stats $bam_markdup > $WORK_DIR/logs/alignment_stats/${sample_name}_stats.txt 2>> $ERROR_LOG"
    
    # 8. Variant calling con FreeBayes
    log_message INFO "$log_prefix Ejecutando variant calling con FreeBayes..."
    local freebayes_cmd="freebayes -f $REF_GENOME -p 1 \
        --min-base-quality 20 \
        --min-mapping-quality 30 \
        --min-coverage 10 \
        $bam_markdup > $vcf_file 2>> $ERROR_LOG"
    
    execute_command "$freebayes_cmd"
    check_file_integrity "$vcf_file" || return 1
    
    # Contar variantes
    local variant_count=$(grep -v "^#" "$vcf_file" | wc -l)
    log_message INFO "$log_prefix Variantes detectadas: $variant_count"
    
    if [ $variant_count -lt 10 ]; then
        log_message WARNING "$log_prefix Número anormalmente bajo de variantes (<10)"
    elif [ $variant_count -gt 100000 ]; then
        log_message WARNING "$log_prefix Número anormalmente alto de variantes (>100,000)"
    fi
    
    # 9. Comprimir e indexar VCF
    log_message INFO "$log_prefix Comprimiendo e indexando VCF..."
    execute_command "bgzip -c $vcf_file > $vcf_gz 2>> $ERROR_LOG"
    execute_command "tabix -p vcf $vcf_gz 2>> $ERROR_LOG"
    
    # 10. Anotación con SnpEff (usando base de datos W303)
    log_message INFO "$log_prefix Anotando variantes con SnpEff (base de datos: W303)..."
    local snpeff_cmd="java -Xmx4g -jar $SNPEFF_DIR/snpEff.jar ann -v $SNPEFF_DB \
        -csvStats $WORK_DIR/resultados/vcf_anotados/${sample_name}_stats.csv \
        $vcf_gz > $vcf_ann 2>> $ERROR_LOG"
    
    execute_command "$snpeff_cmd"
    check_file_integrity "$vcf_ann" || return 1
    
    log_message SUCCESS "$log_prefix Muestra procesada completamente"
    
    # Limpiar archivos temporales intermedios
    if [ "$DRY_RUN" = false ]; then
        rm -f $sam_file $bam_unsorted $trimmed_R1_unpaired $trimmed_R2_unpaired
    fi
    
    return 0
}

# ============== PROCESAMIENTO DE TODAS LAS MUESTRAS ===================

log_message STEP "Iniciando procesamiento de muestras..."

# Obtener listas de archivos R1
control_R1_files=($WORK_DIR/genomas_control/*_R1.fq)
control_terminal_R1_files=($WORK_DIR/genomas_control_terminal/*_R1.fq)
mutacion_R1_files=($WORK_DIR/genomas_mutacion/*_R1.fq)

total_samples=$((${#control_R1_files[@]} + ${#control_terminal_R1_files[@]} + ${#mutacion_R1_files[@]}))
current_sample=0

log_message INFO "Total de muestras a procesar: $total_samples"

# Procesar controles
log_message INFO "Procesando genomas control..."
for R1 in "${control_R1_files[@]}"; do
    R2="${R1/_R1.fq/_R2.fq}"
    current_sample=$((current_sample + 1))
    show_progress $current_sample $total_samples "$(basename $R1)"
    process_sample "$R1" "$R2" "control"
done

# Procesar controles terminales
log_message INFO "Procesando genomas control terminal..."
for R1 in "${control_terminal_R1_files[@]}"; do
    R2="${R1/_R1.fq/_R2.fq}"
    current_sample=$((current_sample + 1))
    show_progress $current_sample $total_samples "$(basename $R1)"
    process_sample "$R1" "$R2" "control_terminal"
done

# Procesar mutaciones
log_message INFO "Procesando genomas con mutación..."
for R1 in "${mutacion_R1_files[@]}"; do
    R2="${R1/_R1.fq/_R2.fq}"
    current_sample=$((current_sample + 1))
    show_progress $current_sample $total_samples "$(basename $R1)"
    process_sample "$R1" "$R2" "mutacion"
done

log_message SUCCESS "Todas las muestras procesadas"

# ================ COMPARACIÓN Y GENERACIÓN DE TABLAS ==================

log_message STEP "Generando tablas de comparación de mutaciones..."

# Script Python para comparación de VCFs y generación de tablas
cat > "$WORK_DIR/temporales/compare_vcfs.py" << 'PYTHON_SCRIPT'
#!/usr/bin/env python3
import sys
import os
import glob
from collections import defaultdict
import csv
import re

# ==================== MAPEO COMPLETO DE CROMOSOMAS ====================
CHROM_MAP = {
    'chrI':     'gi|696449507|gb|JRIU01000009.1|',
    'chrII':    'gi|696449503|gb|JRIU01000010.1|',
    'chrIII':   'gi|696449447|gb|JRIU01000026.1|',
    'chrIV':    'gi|696449444|gb|JRIU01000027.1|',
    'chrV':     'gi|696449428|gb|JRIU01000031.1|',
    'chrVI':    'gi|696449424|gb|JRIU01000032.1|',
    'chrVII':   'gi|696449531|gb|JRIU01000003.1|',
    'chrVIII':  'gi|696449473|gb|JRIU01000018.1|',
    'chrIX':    'gi|696449470|gb|JRIU01000019.1|',
    'chrX':     'gi|696449512|gb|JRIU01000008.1|',
    'chrXI':    'gi|696449519|gb|JRIU01000006.1|',
    'chrXII':   'gi|696449527|gb|JRIU01000004.1|',
    'chrXIII':  'gi|696449494|gb|JRIU01000012.1|',
    'chrXIV':   'gi|696449463|gb|JRIU01000021.1|',
    'chrXV':    'gi|696449516|gb|JRIU01000007.1|',
    'chrXVI':   'gi|696449306|gb|JRIU01000062.1|',
    'chrMito':  'gi|696449538|gb|JRIU01000001.1|',

    'gi|696449507|gb|JRIU01000009.1|':   'chrI',
    'gi|696449503|gb|JRIU01000010.1|':   'chrII',
    'gi|696449447|gb|JRIU01000026.1|':   'chrIII',
    'gi|696449444|gb|JRIU01000027.1|':   'chrIV',
    'gi|696449428|gb|JRIU01000031.1|':   'chrV',
    'gi|696449424|gb|JRIU01000032.1|':   'chrVI',
    'gi|696449531|gb|JRIU01000003.1|':   'chrVII',
    'gi|696449473|gb|JRIU01000018.1|':   'chrVIII',
    'gi|696449470|gb|JRIU01000019.1|':   'chrIX',
    'gi|696449512|gb|JRIU01000008.1|':   'chrX',
    'gi|696449519|gb|JRIU01000006.1|':   'chrXI',
    'gi|696449527|gb|JRIU01000004.1|':   'chrXII',
    'gi|696449494|gb|JRIU01000012.1|':   'chrXIII',
    'gi|696449463|gb|JRIU01000021.1|':   'chrXIV',
    'gi|696449516|gb|JRIU01000007.1|':   'chrXV',
    'gi|696449306|gb|JRIU01000062.1|':   'chrXVI',
    'gi|696449538|gb|JRIU01000001.1|':   'chrMito',

    'gi|696449407|gb|JRIU01000036.1|': 'chrVII',
    'gi|696449403|gb|JRIU01000037.1|': 'chrVIII',
    'gi|696449384|gb|JRIU01000041.1|': 'chrIX',
    'gi|696449380|gb|JRIU01000042.1|': 'chrX',
    'gi|696449376|gb|JRIU01000043.1|': 'chrXI',
    'gi|696449349|gb|JRIU01000050.1|': 'chrXII',
    'gi|696449341|gb|JRIU01000052.1|': 'chrXIII',
    'gi|696449329|gb|JRIU01000055.1|': 'chrXIV',
    'gi|696449321|gb|JRIU01000057.1|': 'chrXV',
    'gi|696449299|gb|JRIU01000064.1|': 'chrXVI',
}

GENE_NAME_MAP = {}

def load_gene_names(work_dir):
    global GENE_NAME_MAP
    possible_paths = [
        os.path.join(work_dir, 'gene_names_map.txt'),
        '/mnt/c/Users/Diego/Desktop/analisis_scer_tfm/gene_names_map.txt',
    ]
    gene_map_file = None
    for path in possible_paths:
        if os.path.exists(path):
            gene_map_file = path
            break
    if gene_map_file:
        try:
            with open(gene_map_file, 'r') as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        systematic = parts[0].strip()
                        common = parts[1].strip()
                        if common and common != systematic:
                            GENE_NAME_MAP[systematic] = common
            print(f"✓ Cargado mapeo de {len(GENE_NAME_MAP)} nombres de genes")
        except Exception as e:
            print(f"⚠ Error: {e}")

def extract_sample_name(fastq_path):
    basename = os.path.basename(fastq_path)
    return re.sub(r'_R[12]\.fq$', '', basename)

def find_vcf_for_sample(sample_name, vcf_dir):
    vcf_pattern = os.path.join(vcf_dir, f"{sample_name}_ann.vcf")
    matching = glob.glob(vcf_pattern)
    return matching[0] if matching else None

def parse_vcf(vcf_file):
    variants = {}
    with open(vcf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 8:
                continue
            chrom, pos, ref, alt, qual, info = fields[0], fields[1], fields[3], fields[4], fields[5], fields[7]
            
            # Extraer profundidad de lectura (DP) del campo INFO
            depth = 'N/A'
            for item in info.split(';'):
                if item.startswith('DP='):
                    depth = item.replace('DP=', '')
                    break
            
            chrom_std = CHROM_MAP.get(chrom, chrom)
            nuc_change = f"c.{pos}{ref}>{alt}"
            gene_systematic = gene_common = effect = impact = aa_change = gene_pos = 'N/A'
            
            for item in info.split(';'):
                if item.startswith('ANN='):
                    ann = item.replace('ANN=', '').split('|')
                    if len(ann) > 10:
                        effect, impact, gene_systematic = ann[1], ann[2], ann[3]
                        if len(ann) > 4 and ann[4]:
                            gene_common = ann[4]
                        gene_pos = ann[9] if len(ann) > 9 else 'N/A'
                        aa_change = ann[10] if len(ann) > 10 else 'N/A'
                    break
            
            if gene_common and gene_common != gene_systematic:
                gene_name = f"{gene_common} ({gene_systematic})"
            elif gene_systematic != 'N/A':
                standard = GENE_NAME_MAP.get(gene_systematic, '')
                gene_name = f"{standard} ({gene_systematic})" if standard else gene_systematic
            else:
                gene_name = 'N/A'
            
            key = f"{chrom}:{pos}:{ref}:{alt}"
            variants[key] = {
                'chrom_original': chrom, 'chrom': chrom_std, 'pos': pos,
                'ref': ref, 'alt': alt, 'qual': qual, 'depth': depth, 'nuc_change': nuc_change,
                'gene': gene_name, 'gene_systematic': gene_systematic, 'gene_pos': gene_pos,
                'effect': effect, 'impact': impact, 'aa_change': aa_change
            }
    return variants

def main():
    work_dir = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
    load_gene_names(work_dir)
    
    vcf_dir = os.path.join(work_dir, 'resultados/vcf_anotados')
    
    # Buscar archivos .fq directamente en cada carpeta (sin recursión)
    ctrl_fq = glob.glob(os.path.join(work_dir, 'genomas_control', '*_R1.fq'))
    ctrl_term_fq = glob.glob(os.path.join(work_dir, 'genomas_control_terminal', '*_R1.fq'))
    mut_fq = glob.glob(os.path.join(work_dir, 'genomas_mutacion', '*_R1.fq'))
    
    ctrl_samples = [extract_sample_name(f) for f in ctrl_fq]
    ctrl_term_samples = [extract_sample_name(f) for f in ctrl_term_fq]
    mut_samples = sorted([extract_sample_name(f) for f in mut_fq])
    
    print(f"\n{'='*60}")
    print(f"MUESTRAS DETECTADAS")
    print(f"{'='*60}")
    print(f"Controls: {len(ctrl_samples)} → {', '.join(ctrl_samples)}")
    print(f"Control terminal: {len(ctrl_term_samples)} → {', '.join(ctrl_term_samples)}")
    print(f"Mutaciones: {len(mut_samples)} → {', '.join(mut_samples)}")
    print(f"{'='*60}\n")
    
    ctrl_vars, ctrl_term_vars, mut_vars = {}, {}, {}
    
    for s in ctrl_samples:
        vcf = find_vcf_for_sample(s, vcf_dir)
        if vcf:
            ctrl_vars[s] = parse_vcf(vcf)
        else:
            print(f"⚠ VCF no encontrado: {s}")
    
    for s in ctrl_term_samples:
        vcf = find_vcf_for_sample(s, vcf_dir)
        if vcf:
            ctrl_term_vars[s] = parse_vcf(vcf)
        else:
            print(f"⚠ VCF no encontrado: {s}")
    
    for s in mut_samples:
        vcf = find_vcf_for_sample(s, vcf_dir)
        if vcf:
            mut_vars[s] = parse_vcf(vcf)
        else:
            print(f"⚠ VCF no encontrado: {s}")
    
    all_ctrl = set()
    for v in ctrl_vars.values():
        all_ctrl.update(v.keys())
    
    all_ctrl_term = set()
    for v in ctrl_term_vars.values():
        all_ctrl_term.update(v.keys())
    
    all_combined = all_ctrl.union(all_ctrl_term)
    
    csv_dir = os.path.join(work_dir, 'resultados/tablas_csv')
    tsv_dir = os.path.join(work_dir, 'resultados/tablas_tsv')
    os.makedirs(csv_dir, exist_ok=True)
    os.makedirs(tsv_dir, exist_ok=True)
    
    fieldnames = ['chrom_original', 'chrom', 'pos', 'ref', 'alt', 'nuc_change', 'qual', 'depth',
                  'gene', 'gene_systematic', 'gene_pos', 'effect', 'impact', 'aa_change']
    
    for mut_s in mut_samples:
        if mut_s not in mut_vars:
            print(f"⚠ Saltando {mut_s}: sin VCF")
            continue
        
        excl = [v for k, v in mut_vars[mut_s].items() if k not in all_ctrl]
        strict = [v for k, v in mut_vars[mut_s].items() if k not in all_combined]
        
        for fmt, ext in [('csv', 'csv'), ('tsv', 'tsv')]:
            out_dir = csv_dir if fmt == 'csv' else tsv_dir
            delim = ',' if fmt == 'csv' else '\t'
            
            with open(os.path.join(out_dir, f'mutaciones_exclusivas_{mut_s}.{ext}'), 'w', newline='', encoding='utf-8') as f:
                w = csv.DictWriter(f, fieldnames=fieldnames, delimiter=delim if fmt == 'tsv' else ',')
                w.writeheader()
                w.writerows(excl)
            
            with open(os.path.join(out_dir, f'mutaciones_exclusivas_estrictas_{mut_s}.{ext}'), 'w', newline='', encoding='utf-8') as f:
                w = csv.DictWriter(f, fieldnames=fieldnames, delimiter=delim if fmt == 'tsv' else ',')
                w.writeheader()
                w.writerows(strict)
        
        print(f"✓ {mut_s}: {len(excl)} exclusivas, {len(strict)} estrictas")
    
    all_mut_vars = defaultdict(lambda: defaultdict(int))
    for mut_s in mut_samples:
        if mut_s in mut_vars:
            for k, v in mut_vars[mut_s].items():
                if k not in all_combined:
                    all_mut_vars[k][mut_s] = 1
                    if 'data' not in all_mut_vars[k]:
                        all_mut_vars[k]['data'] = v
    
    pres_fields = fieldnames + mut_samples
    pres_data = []
    for k, info in all_mut_vars.items():
        row = info['data'].copy()
        for s in mut_samples:
            row[s] = info.get(s, 0)
        pres_data.append(row)
    
    for fmt, ext in [('csv', 'csv'), ('tsv', 'tsv')]:
        out_dir = csv_dir if fmt == 'csv' else tsv_dir
        delim = '\t' if fmt == 'tsv' else ','
        with open(os.path.join(out_dir, f'mutaciones_compartidas_mutantes.{ext}'), 'w', newline='', encoding='utf-8') as f:
            w = csv.DictWriter(f, fieldnames=pres_fields, delimiter=delim)
            w.writeheader()
            w.writerows(pres_data)
    
    print(f"\n✓ Tabla compartidas: {len(pres_data)} variantes")
    print(f"✓ Tablas en:\n  {csv_dir}\n  {tsv_dir}")

if __name__ == '__main__':
    main()

PYTHON_SCRIPT

chmod +x "$WORK_DIR/temporales/compare_vcfs.py"

# Ejecutar script de comparación
log_message INFO "Ejecutando comparación de VCFs..."
python3 "$WORK_DIR/temporales/compare_vcfs.py" "$WORK_DIR" 2>> $ERROR_LOG
log_message SUCCESS "Tablas de comparación generadas"

# ================ GENERAR INFORME MULTIQC (OPCIONAL) ==================

if command -v multiqc &> /dev/null; then
    log_message INFO "Generando informe consolidado con MultiQC..."
    mkdir -p "$WORK_DIR/resultados/multiqc_report"
    execute_command "multiqc $WORK_DIR/qc_reports -o $WORK_DIR/resultados/multiqc_report -f 2>> $ERROR_LOG"
    log_message SUCCESS "Informe MultiQC generado"
fi

# ======================= RESUMEN FINAL ================================

echo ""
echo "=================================================================="
echo "                     PIPELINE COMPLETADO"
echo "=================================================================="
echo ""

end_pipeline=$(date +%s)
start_pipeline=$(date -r "$LOG_FILE" +%s)
total_time=$((end_pipeline - start_pipeline))
hours=$((total_time / 3600))
minutes=$(((total_time % 3600) / 60))
seconds=$((total_time % 60))

log_message SUCCESS "Tiempo total de ejecución: ${hours}h ${minutes}m ${seconds}s"
log_message INFO "Muestras procesadas: $total_samples"
log_message INFO "Threads utilizados: $THREADS"
log_message INFO "Genoma de referencia: W303"
log_message INFO "Base de datos SnpEff: W303"

echo ""
log_message INFO "Resultados guardados en:"
echo "  - VCF individuales: $WORK_DIR/resultados/vcf_individuales/"
echo "  - VCF anotados: $WORK_DIR/resultados/vcf_anotados/"
echo "  - Tablas CSV: $WORK_DIR/resultados/tablas_csv/"
echo "  - Tablas TSV: $WORK_DIR/resultados/tablas_tsv/"
echo "  - Logs: $WORK_DIR/logs/"
echo "  - QC reports: $WORK_DIR/qc_reports/"
echo ""
log_message INFO "Log completo: $LOG_FILE"
echo "=================================================================="
echo ""

exit 0
