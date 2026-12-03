#!/bin/bash

set -euo pipefail

# ========================================
# 1. Input parameters
# ========================================

manifest="$1"
result_dir="$2"
adapter="$3"
min_contig="$4"
group_manifest="$5"
raw_data_path="$6"
run_dir="$7"
trim_threads="$8"

# Slurm resources
threads="$SLURM_CPUS_PER_TASK"
group_id="$SLURM_ARRAY_TASK_ID"

# Java memory limits
bbmap_mem=$((SLURM_MEM_PER_NODE * 75 / 100 / 1024))
qualimap_mem=$((SLURM_MEM_PER_NODE * 75 / 100 / 1024))

# Additional SAMtools threads
samtools_threads=$((threads - 1))

echo "========================================"
echo "Characterization group: $group_id"
echo "Allocated CPUs: $threads"
echo "BBMap memory: ${bbmap_mem}G"
echo "Qualimap memory: ${qualimap_mem}G"
echo "Started: $(date)"
echo "========================================"
# ========================================
# 2. Identify samples in the current group
# ========================================

group_info=$(awk -F '\t' -v id="$group_id" \
    'NR > 1 && $1 == id {print; exit}' \
    "$group_manifest")

if [[ -z "$group_info" ]]; then
    echo "ERROR: Group $group_id not found."
    exit 1
fi

IFS=$'\t' read -r current_group start_line end_line n_samples \
    <<< "$group_info"

echo "Group ID: $current_group"
echo "Start line: $start_line"
echo "End line: $end_line"
echo "Number of samples: $n_samples"

actual_samples=$(sed -n "${start_line},${end_line}p" \
    "$manifest" | wc -l)

if (( actual_samples != n_samples || n_samples < 1 )); then
    echo "ERROR: Invalid sample group."
    exit 1
fi
# ========================================
# 3. Define output directories
# ========================================

# Input files
paired="$result_dir/Trim/trimmed_paired_sequence"
filtered_dir="$result_dir/SPAdes/filtered_contigs"

# Output directories
mapping_dir="$result_dir/bbmap"
qualimap_dir="$result_dir/QC/Qualimap"
annotation_dir="$result_dir/Annotation"

# Status directories
assembly_status_dir="$run_dir/status/assembly"
mapping_status_dir="$run_dir/status/mapping"
qualimap_status_dir="$run_dir/status/qualimap"
annotation_status_dir="$run_dir/status/annotation"

# Performance records
timing_file="$run_dir/timing/characterization_group_${group_id}.tsv"

printf "Sample\tSoftware\tElapsed_seconds\tStatus\n" \
    > "$timing_file"

    # ========================================
# 4. Load mapping software
# ========================================

module purge

module load StdEnv/2023
module load bbmap/39.06
module load samtools/1.22.1

module list

# ========================================
# 5. Mapping and coverage analysis
# ========================================

while IFS=$'\t' read -r sampleName x1 x2 <&3; do

    echo "========================================"
    echo "Processing sample: $sampleName"
    echo "Started: $(date)"
    echo "========================================"

    assembly_status="$assembly_status_dir/${sampleName}.status"
    mapping_status="$mapping_status_dir/${sampleName}.status"

    # Check assembly status
    if [[ ! -s "$assembly_status" ]] ||
        ! grep -qx "SUCCESS" "$assembly_status"; then

        printf "SKIPPED: Assembly incomplete\n" > "$mapping_status"

        continue
    fi

    # Input files
    r1="$paired/${sampleName}_R1_001_paired.fastq.gz"
    r2="$paired/${sampleName}_R2_001_paired.fastq.gz"

    ref="$filtered_dir/${sampleName}_filtered_contigs.fasta"

    if [[ ! -s "$r1" || ! -s "$r2" || ! -s "$ref" ]]; then

        printf "FAILED: Missing input files\n" > "$mapping_status"

        continue
    fi

    # Sample-specific mapping directory
    mapdir="$mapping_dir/$sampleName"

    mkdir -p "$mapdir"

    # Output files
    bam="$mapdir/${sampleName}_mapped.bam"
    sorted_bam="$mapdir/${sampleName}_sorted.bam"

    coverage_file="$mapdir/${sampleName}_coverage.tsv"
    flagstat_file="$mapdir/${sampleName}_flagstat.txt"

    printf "RUNNING\n" > "$mapping_status"

        # ----------------------------------------
    # Step 1: BBMap mapping
    # ----------------------------------------

    echo "BBMap started: $(date)"

    start_time=$(date +%s)

    if bbmap.sh \
        -Xmx"${bbmap_mem}g" \
        in1="$r1" \
        in2="$r2" \
        ref="$ref" \
        threads="$threads" \
        nodisk=t \
        covstats="$mapdir/${sampleName}_covstats.txt" \
        covhist="$mapdir/${sampleName}_covhist.tsv" \
        bincov="$mapdir/${sampleName}_bincov.txt" \
        out="$bam" </dev/null; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    if [[ ! -s "$bam" ]]; then
        step_status="FAILED"
    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tBBMap\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    if [[ "$step_status" == "FAILED" ]]; then

        printf "FAILED: BBMap\n" > "$mapping_status"

        continue
    fi

        # ----------------------------------------
    # Step 2: SAMtools sorting
    # ----------------------------------------

    echo "SAMtools sorting started: $(date)"

    start_time=$(date +%s)

    if samtools sort \
        -@ "$samtools_threads" \
        -m 1G \
        -o "$sorted_bam" \
        "$bam"; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    if [[ ! -s "$sorted_bam" ]] ||
        ! samtools quickcheck "$sorted_bam"; then

        step_status="FAILED"

    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tSAMtools_sort\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    if [[ "$step_status" == "FAILED" ]]; then

        printf "FAILED: SAMtools sorting\n" > "$mapping_status"

        continue
    fi

        # ----------------------------------------
    # Step 3: SAMtools indexing
    # ----------------------------------------

    echo "SAMtools indexing started: $(date)"

    start_time=$(date +%s)

    if samtools index \
        -@ "$samtools_threads" \
        "$sorted_bam"; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    if [[ ! -s "${sorted_bam}.bai" ]]; then
        step_status="FAILED"
    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tSAMtools_index\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    if [[ "$step_status" == "FAILED" ]]; then

        printf "FAILED: SAMtools indexing\n" > "$mapping_status"

        continue
    fi
        # ----------------------------------------
    # Step 4: SAMtools coverage
    # ----------------------------------------

    echo "SAMtools coverage started: $(date)"

    start_time=$(date +%s)

    if samtools coverage \
        "$sorted_bam" > "$coverage_file"; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    if [[ ! -s "$coverage_file" ]]; then
        step_status="FAILED"
    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tSAMtools_coverage\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    if [[ "$step_status" == "FAILED" ]]; then

        printf "FAILED: SAMtools coverage\n" > "$mapping_status"

        continue
    fi
        # ----------------------------------------
    # Step 5: SAMtools flagstat
    # ----------------------------------------

    echo "SAMtools flagstat started: $(date)"

    start_time=$(date +%s)

    if samtools flagstat \
        -@ "$samtools_threads" \
        "$sorted_bam" > "$flagstat_file"; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    if [[ ! -s "$flagstat_file" ]]; then
        step_status="FAILED"
    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tSAMtools_flagstat\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    if [[ "$step_status" == "FAILED" ]]; then

        printf "FAILED: SAMtools flagstat\n" > "$mapping_status"

        continue
    fi
        # ----------------------------------------
    # Step 6: Genome-level coverage statistics
    # ----------------------------------------

    if awk -F '\t' '
        NR > 1 && NF >= 7 {

            len = $3 - $2 + 1

            total_length += len
            covered_bases += $5
            weighted_depth += len * $7

        }

        END {

            if (total_length > 0) {

                printf "Mean_depth\t%.2f\n",
                    weighted_depth / total_length

                printf "Genome_covered_pct\t%.4f\n",
                    covered_bases / total_length * 100

            } else {

                exit 1

            }

        }
    ' "$coverage_file" \
        > "$mapdir/${sampleName}_coverage_summary.tsv"; then

        printf "SUCCESS\n" > "$mapping_status"

    else

        printf "FAILED: Coverage summary\n" > "$mapping_status"

        continue

    fi

    echo "Mapping completed for $sampleName"
    echo "Finished: $(date)"

done 3< <(sed -n "${start_line},${end_line}p" "$manifest")
# ========================================
# 6. Qualimap
# ========================================

echo "========================================"
echo "Qualimap started: $(date)"
echo "========================================"

qualimap_available=0

if module purge &&
   module load StdEnv/2023 &&
   module load qualimap/2.3; then

    qualimap_available=1

    module list

else

    echo "WARNING: Qualimap environment could not be loaded."

fi
while IFS=$'\t' read -r sampleName x1 x2 <&3; do

    mapping_status="$mapping_status_dir/${sampleName}.status"

    qualimap_status="$qualimap_status_dir/${sampleName}.status"

    sorted_bam="$mapping_dir/$sampleName/${sampleName}_sorted.bam"

    # Check mapping status
    if [[ ! -s "$mapping_status" ]] ||
        ! grep -qx "SUCCESS" "$mapping_status"; then

        printf "SKIPPED: Mapping incomplete\n" > "$qualimap_status"

        continue
    fi

    # Check software availability
    if (( qualimap_available == 0 )); then

        printf "SKIPPED: Qualimap unavailable\n" > "$qualimap_status"

        continue
    fi

    # Check BAM input
    if [[ ! -s "$sorted_bam" ]]; then

        printf "FAILED: Missing sorted BAM\n" > "$qualimap_status"

        continue
    fi

    printf "RUNNING\n" > "$qualimap_status"

    echo "Qualimap started for $sampleName: $(date)"

    start_time=$(date +%s)

    if (
        unset DISPLAY

        qualimap bamqc \
            -bam "$sorted_bam" \
            -nt "$threads" \
            -outdir "$qualimap_dir/$sampleName" \
            --java-mem-size="${qualimap_mem}G" \
            </dev/null
    ); then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    if [[ ! -s "$qualimap_dir/$sampleName/genome_results.txt" ]]; then

        step_status="FAILED"

    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tQualimap\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    printf "%s\n" "$step_status" > "$qualimap_status"

    echo "Qualimap finished for $sampleName: $(date)"

done 3< <(sed -n "${start_line},${end_line}p" "$manifest")
# ========================================
# 7. Prokka annotation
# ========================================

echo "========================================"
echo "Annotation started: $(date)"
echo "========================================"

module purge

module load StdEnv/2020
module load gcc/9.3.0
module load prokka/1.14.5

module list

while IFS=$'\t' read -r sampleName x1 x2 <&3; do

    assembly_status="$assembly_status_dir/${sampleName}.status"

    annotation_status="$annotation_status_dir/${sampleName}.status"

    ref="$filtered_dir/${sampleName}_filtered_contigs.fasta"

    # Check assembly status
    if [[ ! -s "$assembly_status" ]] ||
        ! grep -qx "SUCCESS" "$assembly_status"; then

        printf "SKIPPED: Assembly incomplete\n" > "$annotation_status"

        continue
    fi

    # Check filtered contigs
    if [[ ! -s "$ref" ]]; then

        printf "FAILED: Missing filtered contigs\n" > "$annotation_status"

        continue
    fi

    printf "RUNNING\n" > "$annotation_status"

    echo "========================================"
    echo "Prokka started for $sampleName: $(date)"
    echo "========================================"

    start_time=$(date +%s)

    if "$EBROOTPROKKA/bin/prokka" \
        --dbdir "$EBROOTPROKKA/db" \
        --outdir "$annotation_dir/$sampleName" \
        --prefix "$sampleName" \
        --cpus "$threads" \
        --kingdom Bacteria \
        "$ref" </dev/null; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    # Check required annotation files
    if [[ ! -s "$annotation_dir/$sampleName/${sampleName}.gff" ||
          ! -s "$annotation_dir/$sampleName/${sampleName}.faa" ||
          ! -s "$annotation_dir/$sampleName/${sampleName}.gbk" ||
          ! -s "$annotation_dir/$sampleName/${sampleName}.txt" ]]; then

        step_status="FAILED"

    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tProkka\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    printf "%s\n" "$step_status" > "$annotation_status"

    echo "Prokka finished for $sampleName: $(date)"

done 3< <(sed -n "${start_line},${end_line}p" "$manifest")
# ========================================
# 8. Group completion summary
# ========================================

mapping_success=0
qualimap_success=0
annotation_success=0

while IFS=$'\t' read -r sampleName x1 x2 <&3; do

    if grep -qx "SUCCESS" \
        "$mapping_status_dir/${sampleName}.status" 2>/dev/null; then

        mapping_success=$((mapping_success + 1))

    fi

    if grep -qx "SUCCESS" \
        "$qualimap_status_dir/${sampleName}.status" 2>/dev/null; then

        qualimap_success=$((qualimap_success + 1))

    fi

    if grep -qx "SUCCESS" \
        "$annotation_status_dir/${sampleName}.status" 2>/dev/null; then

        annotation_success=$((annotation_success + 1))

    fi

done 3< <(sed -n "${start_line},${end_line}p" "$manifest")

echo "========================================"
echo "Group $group_id characterization summary"
echo "========================================"

echo "Total samples: $n_samples"
echo "Mapping success: $mapping_success / $n_samples"
echo "Qualimap success: $qualimap_success / $n_samples"
echo "Annotation success: $annotation_success / $n_samples"

echo "Timing file: $timing_file"
echo "Finished: $(date)"
echo "========================================"

if (( mapping_success == 0 && annotation_success == 0 )); then

    echo "ERROR: No successful mapping or annotation."

    exit 1

fi
