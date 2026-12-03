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
headcrop="${9}"
crop="${10}"
slidingwindow="${11}"
min_read_length="${12}"

# Slurm resources
threads="$SLURM_CPUS_PER_TASK"
group_id="$SLURM_ARRAY_TASK_ID"

# SPAdes memory limit (90% of allocated memory)
spades_mem=$((SLURM_MEM_PER_NODE / 1024 * 90 / 100))

echo "========================================"
echo "Assembly group: $group_id"
echo "Allocated CPUs: $threads"
echo "Trimming threads: $trim_threads"
echo "SPAdes memory limit: ${spades_mem}G"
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

# Check that the group contains the expected samples
actual_samples=$(sed -n "${start_line},${end_line}p" \
    "$manifest" | wc -l)

if (( actual_samples != n_samples || n_samples < 1 )); then
    echo "ERROR: Invalid sample group."
    exit 1
fi
# ========================================
# 3. Define output directories
# ========================================

# Read QC
preQC="$result_dir/QC/preQC_result"
trimQC="$result_dir/QC/TrimQC_result"

# Trimmed sequences
paired="$result_dir/Trim/trimmed_paired_sequence"
unpaired="$result_dir/Trim/both_sequence"

# Assembly
assembly_dir="$result_dir/SPAdes/result"
contigs_dir="$result_dir/SPAdes/contigs_combine"
filtered_dir="$result_dir/SPAdes/filtered_contigs"

# Assembly QC
warnings_dir="$result_dir/QC/SPAdes_warnings"
quast_dir="$result_dir/QC/QUAST"

# Status
trim_status_dir="$run_dir/status/trim"
assembly_status_dir="$run_dir/status/assembly"
quast_status_dir="$run_dir/status/quast"

# Performance records
timing_file="$run_dir/timing/assembly_group_${group_id}.tsv"

printf "Sample\tSoftware\tElapsed_seconds\tStatus\n" \
    > "$timing_file"

    # ========================================
# 4. Load software
# ========================================

module purge
module load StdEnv/2023
module load fastqc/0.12.1
module load trimmomatic/0.39
module load spades/4.2.0
module load bbmap/39.06

module list

    # Configure Trimmomatic parameters
trim_args=(
    "ILLUMINACLIP:${adapter}:2:30:10"
)

if (( crop > 0 )); then

    trim_args+=("CROP:${crop}")

fi

if (( headcrop > 0 )); then

    trim_args+=("HEADCROP:${headcrop}")

fi

trim_args+=(
    "SLIDINGWINDOW:${slidingwindow}"
    "MINLEN:${min_read_length}"
)


# ========================================
# 5. Read QC, Trimming and Assembly
# ========================================

while IFS=$'\t' read -r sampleName x1 x2 <&3; do

    echo "========================================"
    echo "Processing sample: $sampleName"
    echo "Started: $(date)"
    echo "========================================"

    # Sample status files
    trim_status="$trim_status_dir/${sampleName}.status"
    assembly_status="$assembly_status_dir/${sampleName}.status"

    # Output files
    r1="$paired/${sampleName}_R1_001_paired.fastq.gz"
    r2="$paired/${sampleName}_R2_001_paired.fastq.gz"

    u1="$unpaired/${sampleName}_R1_001_unpaired.fastq.gz"
    u2="$unpaired/${sampleName}_R2_001_unpaired.fastq.gz"

    printf "RUNNING\n" > "$trim_status"

        # ----------------------------------------
    # Step 1: Raw FastQC
    # ----------------------------------------

    echo "Raw FastQC started: $(date)"

    start_time=$(date +%s)

    if fastqc \
        --threads "$trim_threads" \
        "$x1" "$x2" \
        -o "$preQC"; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tRaw_FastQC\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    if [[ "$step_status" == "FAILED" ]]; then
        printf "FAILED: Raw FastQC\n" > "$trim_status"
        printf "SKIPPED: Trim incomplete\n" > "$assembly_status"
        continue
    fi
        # ----------------------------------------
    # Step 2: Trimmomatic
    # ----------------------------------------

    echo "Trimmomatic started: $(date)"

    start_time=$(date +%s)

   
echo "Trimmomatic parameters: ${trim_args[*]}"

    if java -Xmx8g \
        -jar "$EBROOTTRIMMOMATIC/trimmomatic-0.39.jar" \
        PE \
        -threads "$trim_threads" \
        "$x1" "$x2" \
        "$r1" "$u1" \
        "$r2" "$u2" \
        "${trim_args[@]}"; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    # Check paired output files
    if [[ ! -s "$r1" || ! -s "$r2" ]]; then
        step_status="FAILED"
    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tTrimmomatic\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    if [[ "$step_status" == "FAILED" ]]; then
        printf "FAILED: Trimmomatic\n" > "$trim_status"
        printf "SKIPPED: Trim incomplete\n" > "$assembly_status"
        continue
    fi
        # ----------------------------------------
    # Step 3: Trimmed FastQC
    # ----------------------------------------

    echo "Trimmed FastQC started: $(date)"

    start_time=$(date +%s)

    if fastqc \
        --threads "$trim_threads" \
        "$r1" "$r2" \
        -o "$trimQC"; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    # Check FastQC output files
    if [[ ! -s "$trimQC/${sampleName}_R1_001_paired_fastqc.zip" ||
          ! -s "$trimQC/${sampleName}_R2_001_paired_fastqc.zip" ]]; then

        step_status="FAILED"

    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tTrimmed_FastQC\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    if [[ "$step_status" == "FAILED" ]]; then
        printf "FAILED: Trimmed FastQC\n" > "$trim_status"
        printf "SKIPPED: Trim incomplete\n" > "$assembly_status"
        continue
    fi

    printf "SUCCESS\n" > "$trim_status"

    echo "Trimming completed for $sampleName"
        # ----------------------------------------
    # Step 4: SPAdes assembly
    # ----------------------------------------

    printf "RUNNING\n" > "$assembly_status"

    echo "SPAdes started: $(date)"

    start_time=$(date +%s)

    if spades.py \
        --isolate \
        -1 "$r1" \
        -2 "$r2" \
        -t "$threads" \
        -m "$spades_mem" \
        -o "$assembly_dir/$sampleName"; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    # Collect SPAdes warnings if available
    if [[ -f "$assembly_dir/$sampleName/warnings.log" ]]; then

        cp "$assembly_dir/$sampleName/warnings.log" \
            "$warnings_dir/${sampleName}_warnings.log"

    fi

    # Check assembly output
    if [[ ! -s "$assembly_dir/$sampleName/contigs.fasta" ]]; then
        step_status="FAILED"
    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tSPAdes\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    if [[ "$step_status" == "FAILED" ]]; then
        printf "FAILED: SPAdes\n" > "$assembly_status"
        continue
    fi
        # ----------------------------------------
    # Step 5: Contig filtering
    # ----------------------------------------

    echo "Contig filtering started: $(date)"

    start_time=$(date +%s)

    original_contigs="$contigs_dir/${sampleName}_contigs.fasta"

    filtered_contigs="$filtered_dir/${sampleName}_filtered_contigs.fasta"

    cp "$assembly_dir/$sampleName/contigs.fasta" \
        "$original_contigs"

    if reformat.sh \
        in="$original_contigs" \
        out="$filtered_contigs" \
        minlength="$min_contig" \
        threads="$threads"; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    if [[ ! -s "$filtered_contigs" ]]; then
        step_status="FAILED"
    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tContig_filtering\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    if [[ "$step_status" == "FAILED" ]]; then
        printf "FAILED: Contig filtering\n" > "$assembly_status"
        continue
    fi

    printf "SUCCESS\n" > "$assembly_status"

    echo "Assembly completed for $sampleName"
    echo "Finished: $(date)"

done 3< <(sed -n "${start_line},${end_line}p" "$manifest")

# ========================================
# 6. QUAST
# ========================================

echo "========================================"
echo "QUAST started: $(date)"
echo "========================================"

module purge
module load StdEnv/2020
module load gcc/9.3.0
module load quast/5.2.0

module list

while IFS=$'\t' read -r sampleName x1 x2 <&3; do

    assembly_status="$assembly_status_dir/${sampleName}.status"

    quast_status="$quast_status_dir/${sampleName}.status"

    filtered_contigs="$filtered_dir/${sampleName}_filtered_contigs.fasta"

    # Check assembly status
    if [[ ! -s "$assembly_status" ]] ||
        ! grep -qx "SUCCESS" "$assembly_status"; then

        printf "SKIPPED: Assembly incomplete\n" > "$quast_status"

        continue

    fi

    if [[ ! -s "$filtered_contigs" ]]; then

        printf "FAILED: Missing filtered contigs\n" > "$quast_status"

        continue

    fi

    printf "RUNNING\n" > "$quast_status"

    echo "Running QUAST for $sampleName"

    start_time=$(date +%s)

    if quast.py \
        "$filtered_contigs" \
        --threads "$threads" \
        --min-contig "$min_contig" \
        -o "$quast_dir/$sampleName"; then

        step_status="SUCCESS"

    else

        step_status="FAILED"

    fi

    # Check QUAST report
    if [[ ! -s "$quast_dir/$sampleName/report.tsv" ]]; then
        step_status="FAILED"
    fi

    elapsed=$(( $(date +%s) - start_time ))

    printf "%s\tQUAST\t%s\t%s\n" \
        "$sampleName" "$elapsed" "$step_status" \
        >> "$timing_file"

    printf "%s\n" "$step_status" > "$quast_status"

done 3< <(sed -n "${start_line},${end_line}p" "$manifest")
# ========================================
# 7. Group completion summary
# ========================================

trim_success=0
assembly_success=0
quast_success=0

while IFS=$'\t' read -r sampleName x1 x2 <&3; do

    if grep -qx "SUCCESS" \
        "$trim_status_dir/${sampleName}.status" 2>/dev/null; then

        trim_success=$((trim_success + 1))

    fi

    if grep -qx "SUCCESS" \
        "$assembly_status_dir/${sampleName}.status" 2>/dev/null; then

        assembly_success=$((assembly_success + 1))

    fi

    if grep -qx "SUCCESS" \
        "$quast_status_dir/${sampleName}.status" 2>/dev/null; then

        quast_success=$((quast_success + 1))

    fi

done 3< <(sed -n "${start_line},${end_line}p" "$manifest")

echo "========================================"
echo "Group $group_id analysis summary"
echo "========================================"

echo "Total samples: $n_samples"
echo "Trim success: $trim_success / $n_samples"
echo "Assembly success: $assembly_success / $n_samples"
echo "QUAST success: $quast_success / $n_samples"

echo "Timing file: $timing_file"
echo "Finished: $(date)"
echo "========================================"

# Prevent downstream analysis if every assembly failed
if (( assembly_success == 0 )); then

    echo "ERROR: No successful assemblies in group $group_id."

    exit 1

fi
