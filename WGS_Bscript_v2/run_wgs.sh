#!/bin/bash

set -euo pipefail

# ========================================
# 1. User configuration
# ========================================

# Slurm account and email
account=account_name
email=email

# Project information
project_name=your_project_name

# Project directory
path=your_project_directory

# Raw sequencing data directory
raw_data_path=your_raw_data_directory

# Adapter file
adapter=your_adapter_file
# ========================================
# Sample naming configuration
# ========================================

# Naming mode: original or auto
naming_mode="auto"

# Example of original R1 filename
example_R1="sample_name_S37_R1_001.fastq.gz"

# Desired sample name from the example
example_sample="sample_name"

# Filename delimiter
delimiter="_"

# Paired-end read suffixes
r1_suffix="_R1_001.fastq.gz"
r2_suffix="_R2_001.fastq.gz"

# Minimum contig length (bp)
min_contig=1000

# Target number of samples per array task
group_size=8

# Maximum concurrent tasks per array
max_parallel=4

# Array 1: Read QC + Trim + Assembly + QUAST
trim_threads=8
assembly_threads=16
assembly_mem=32G
assembly_time="04:00:00"

# Read trimming parameters
headcrop=0              # Remove bases from the beginning of reads
crop=0                  # Maximum read length before HEADCROP; 0 disables CROP
slidingwindow="5:20"    # Window size and minimum average Phred score
min_read_length=50      # Minimum read length after trimming

# Array 2: Mapping + Qualimap + Annotation
mapping_threads=8
mapping_mem=24G
mapping_time="04:00:00"

# Quality threshold for summary
quality_threshold=20
# ========================================
# 2. Input validation
# ========================================

# Locate the pipeline scripts
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Check project directory
if [[ ! -d "$path" ]]; then
    echo "ERROR: Project directory does not exist."
    exit 1
fi

# Check raw data directory
if [[ ! -d "$raw_data_path" ]]; then
    echo "ERROR: Raw data directory does not exist."
    exit 1
fi

# Check adapter file
if [[ ! -s "$adapter" ]]; then
    echo "ERROR: Adapter file is missing or empty."
    exit 1
fi

# Check analysis scripts
for script in 01_assembly.sh 02_characterization.sh 03_summary.sh; do
    if [[ ! -s "$script_dir/scripts/$script" ]]; then
        echo "ERROR: Missing script: $script"
        exit 1
    fi

    bash -n "$script_dir/scripts/$script"
done

# Check numerical parameters
if (( group_size < 1 || max_parallel < 1 )); then
    echo "ERROR: Invalid group configuration."
    exit 1
fi

if (( trim_threads < 1 || trim_threads > assembly_threads )); then
    echo "ERROR: Invalid trimming CPU allocation."
    exit 1
fi

# Validate read trimming parameters
if [[ ! "$headcrop" =~ ^[0-9]+$ ||
      ! "$crop" =~ ^[0-9]+$ ||
      ! "$min_read_length" =~ ^[1-9][0-9]*$ ]]; then

    echo "ERROR: Invalid read trimming parameters."
    exit 1

fi

if [[ ! "$slidingwindow" =~ ^[1-9][0-9]*:[0-9]+$ ]]; then

    echo "ERROR: SLIDINGWINDOW must use the format size:quality."
    exit 1

fi

if (( crop > 0 && crop - headcrop < min_read_length )); then

    echo "ERROR: The remaining read length is shorter than MINLEN."
    exit 1

fi

# Convert paths to absolute paths
path="$(realpath "$path")"
raw_data_path="$(realpath "$raw_data_path")"
adapter="$(realpath "$adapter")"

# ========================================
# 3. Create directories
# ========================================

run_date=$(date +%Y%m%d_%H%M%S)

run_dir="$(mktemp -d "$path/${project_name}_${run_date}_XXXX")"

result_dir="$run_dir/result"
manifest="$run_dir/samples.tsv"
group_manifest="$run_dir/groups.tsv"

# Read QC
mkdir -p "$result_dir/QC/preQC_result"
mkdir -p "$result_dir/QC/TrimQC_result"

# Trimmed sequences
mkdir -p "$result_dir/Trim/trimmed_paired_sequence"
mkdir -p "$result_dir/Trim/both_sequence"

# Genome assembly
mkdir -p "$result_dir/SPAdes/result"
mkdir -p "$result_dir/SPAdes/contigs_combine"
mkdir -p "$result_dir/SPAdes/filtered_contigs"

# Genome QC
mkdir -p "$result_dir/QC/SPAdes_warnings"
mkdir -p "$result_dir/QC/QUAST"
mkdir -p "$result_dir/QC/Qualimap"

# Mapping and annotation
mkdir -p "$result_dir/bbmap"
mkdir -p "$result_dir/Annotation"

# Summary
mkdir -p "$result_dir/Summary"

# Slurm logs
mkdir -p "$run_dir/logs/01_assembly"
mkdir -p "$run_dir/logs/02_characterization"

# Sample-level status
mkdir -p "$run_dir/status/trim"
mkdir -p "$run_dir/status/assembly"
mkdir -p "$run_dir/status/quast"
mkdir -p "$run_dir/status/mapping"
mkdir -p "$run_dir/status/qualimap"
mkdir -p "$run_dir/status/annotation"

# Performance records
mkdir -p "$run_dir/timing"

# ========================================
# 4. Generate sample manifest
# ========================================

# ========================================
# 4. Generate sample manifest
# ========================================

# ----------------------------------------
# 4.1 Infer sample naming rule
# ----------------------------------------

if [[ -z "$r1_suffix" || -z "$r2_suffix" ||
      "$r1_suffix" == "$r2_suffix" ]]; then

    echo "ERROR: Invalid R1/R2 suffixes."
    exit 1

fi

if [[ "$naming_mode" == "auto" ]]; then

    if (( ${#delimiter} != 1 )); then

        echo "ERROR: Delimiter must be one character."
        exit 1

    fi

    if [[ "$example_R1" != *"$r1_suffix" ]]; then

        echo "ERROR: Example R1 suffix does not match."
        exit 1

    fi

    example_stem="${example_R1%"$r1_suffix"}"

    IFS="$delimiter" read -r -a fields \
        <<< "$example_stem"

    match_count=0
    field_range=""

    for (( i=0; i<${#fields[@]}; i++ )); do

        for (( j=i; j<${#fields[@]}; j++ )); do

            range="$((i+1))-$((j+1))"

            candidate=$(printf "%s\n" "$example_stem" |
                cut -d "$delimiter" -f "$range")

            if [[ "$candidate" == "$example_sample" ]]; then

                field_range="$range"
                match_count=$((match_count+1))

            fi

        done

    done

    if (( match_count != 1 )); then

        echo "ERROR: Cannot identify a unique naming rule."
        exit 1

    fi

    echo "Example: $example_R1"
    echo "Desired name: $example_sample"
    echo "Detected fields: $field_range"

elif [[ "$naming_mode" == "original" ]]; then

    echo "Naming mode: original"

else

    echo "ERROR: Invalid naming mode."
    exit 1

fi
# ----------------------------------------
# 4.2 Identify R1 and R2 files
# ----------------------------------------

mapfile -d '' -t files < <(
    find "$raw_data_path" -type f \
        -name "*${r1_suffix}" -print0 | sort -z
)

mapfile -d '' -t r2_files < <(
    find "$raw_data_path" -type f \
        -name "*${r2_suffix}" -print0 | sort -z
)

n=${#files[@]}

if (( n == 0 )); then

    echo "ERROR: No R1 FASTQ files found."
    exit 1

fi

echo "R1 files: $n"
echo "R2 files: ${#r2_files[@]}"

if (( n != ${#r2_files[@]} )); then

    echo "ERROR: R1 and R2 file counts differ."
    exit 1

fi
# ----------------------------------------
# 4.3 Generate sample manifest
# ----------------------------------------

printf "Sample\tR1\tR2\n" > "$manifest"

declare -A seen_samples

for x1 in "${files[@]}"; do

    # Identify corresponding R2
    x2="${x1%"$r1_suffix"}${r2_suffix}"

    # Check paired-end files
    if [[ ! -f "$x1" || ! -f "$x2" ||
          ! -s "$x1" || ! -s "$x2" ]]; then

        echo "ERROR: Missing or empty FASTQ:"
        echo "$x1"
        echo "$x2"
        exit 1

    fi

    # Extract original sample identifier
    original_name="$(basename "$x1" "$r1_suffix")"

    # Apply naming rule
    if [[ "$naming_mode" == "auto" ]]; then

        IFS="$delimiter" read -r -a current_fields \
            <<< "$original_name"

        if (( ${#current_fields[@]} != ${#fields[@]} )); then

            echo "ERROR: Inconsistent filename:"
            echo "$original_name"
            exit 1

        fi

        sampleName=$(printf "%s\n" "$original_name" |
            cut -d "$delimiter" -f "$field_range")

    else

        sampleName="$original_name"

    fi

    # Validate sample name
    if [[ ! "$sampleName" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]]; then

        echo "ERROR: Invalid sample name: $sampleName"
        exit 1

    fi

    # Prevent invalid TSV paths
    if [[ "$x1" == *$'\t'* || "$x1" == *$'\n'* ||
          "$x2" == *$'\t'* || "$x2" == *$'\n'* ]]; then

        echo "ERROR: FASTQ path contains a tab or newline."
        exit 1

    fi

    # Check duplicate sample names
    if [[ -n "${seen_samples[$sampleName]:-}" ]]; then

        echo "ERROR: Duplicate sample name: $sampleName"
        exit 1

    fi

    seen_samples["$sampleName"]=1

    # Write sample information
    printf "%s\t%s\t%s\n" \
        "$sampleName" "$x1" "$x2" >> "$manifest"

done

echo "Total samples: $n"
# ----------------------------------------
# 4.4 Preview sample identification
# ----------------------------------------

echo "============================================================"

printf "%-35s %-25s %-15s\n" \
    "Original_name" "Sample_name" "Pair_status"

while IFS=$'\t' read -r sampleName x1 x2 <&3; do

    original_name="$(basename "$x1" "$r1_suffix")"

    printf "%-35s %-25s %-15s\n" \
        "$original_name" "$sampleName" "SUCCESS"

done 3< <(tail -n +2 "$manifest")

echo "============================================================"

echo "Total identified samples: $n"
echo "Sample manifest: $manifest"
# ----------------------------------------
# 4.5 Confirm sample identification
# ----------------------------------------

read -r -p "Confirm sample identification? [y/n]: " confirm

if [[ "$confirm" != "y" && "$confirm" != "Y" ]]; then

    echo "Submission cancelled."
    echo "Manifest saved at: $manifest"

    exit 0

fi

echo "Sample identification confirmed."

# ========================================
# 5. Balanced grouping
# ========================================

# Calculate number of groups
n_groups=$(( (n + group_size - 1) / group_size ))

# Calculate balanced group sizes
base_size=$(( n / n_groups ))
remainder=$(( n % n_groups ))

# Create group manifest
printf "Group_ID\tStart_line\tEnd_line\tN_samples\n" \
    > "$group_manifest"

# Start from line 2 of sample manifest
start_line=2

for (( group_id=0; group_id<n_groups; group_id++ )); do

    # Assign group size
    current_size="$base_size"

    if (( group_id < remainder )); then
        current_size=$((base_size + 1))
    fi

    # Calculate end line
    end_line=$((start_line + current_size - 1))

    # Write group information
    printf "%s\t%s\t%s\t%s\n" \
        "$group_id" \
        "$start_line" \
        "$end_line" \
        "$current_size" >> "$group_manifest"

    # Starting line for the next group
    start_line=$((end_line + 1))

done

# Define Slurm array range
array_range="0-$((n_groups - 1))%${max_parallel}"

# ========================================
# 6. Submit Slurm jobs
# ========================================

# Save run configuration
printf "Parameter\tValue\n" > "$run_dir/config.tsv"

printf "%s\t%s\n" \
    project_name "$project_name" \
    raw_data_path "$raw_data_path" \
    adapter "$adapter" \
    min_contig "$min_contig" \
    quality_threshold "$quality_threshold" \
    group_size "$group_size" \
    max_parallel "$max_parallel" \
    trim_threads "$trim_threads" \
    assembly_threads "$assembly_threads" \
    assembly_mem "$assembly_mem" \
    assembly_time "$assembly_time" \
    mapping_threads "$mapping_threads" \
    mapping_mem "$mapping_mem" \
    mapping_time "$mapping_time" \
    naming_mode "$naming_mode" \
    example_R1 "$example_R1" \
    example_sample "$example_sample" \
    delimiter "$delimiter" \
    r1_suffix "$r1_suffix" \
    r2_suffix "$r2_suffix" \
    field_range "${field_range:-NA}" \
    headcrop "$headcrop" \
    crop "$crop" \
    slidingwindow "$slidingwindow" \
    min_read_length "$min_read_length" \
    >> "$run_dir/config.tsv"

# Common Slurm parameters
common_slurm=(
    --parsable
    --account="$account"
    --ntasks=1
    --kill-on-invalid-dep=yes
    --mail-user="$email"
    --mail-type=ALL
)

# Common script arguments
common_args=(
    "$manifest"
    "$result_dir"
    "$adapter"
    "$min_contig"
    "$group_manifest"
    "$raw_data_path"
    "$run_dir"
    "$trim_threads"
)
assembly_args=(
    "$headcrop"
    "$crop"
    "$slidingwindow"
    "$min_read_length"
)
# Record submitted job IDs
job_file="$run_dir/job_ids.tsv"

printf "Stage\tJobID\n" > "$job_file"
# Submit assembly job array
assembly_job=$(sbatch "${common_slurm[@]}" \
    --job-name="${project_name}_Assembly" \
    --array="$array_range" \
    --cpus-per-task="$assembly_threads" \
    --mem="$assembly_mem" \
    --time="$assembly_time" \
    --output="$run_dir/logs/01_assembly/%x-%A_%a.out" \
    "$script_dir/scripts/01_assembly.sh" \
    "${common_args[@]}" \
    "${assembly_args[@]}")

assembly_job="${assembly_job%%;*}"

printf "Assembly\t%s\n" "$assembly_job" >> "$job_file"

echo "Assembly array submitted: $assembly_job"
# Submit mapping and characterization job array
mapping_job=$(sbatch "${common_slurm[@]}" \
    --job-name="${project_name}_Characterization" \
    --array="$array_range" \
    --cpus-per-task="$mapping_threads" \
    --mem="$mapping_mem" \
    --time="$mapping_time" \
    --dependency=aftercorr:"$assembly_job" \
    --output="$run_dir/logs/02_characterization/%x-%A_%a.out" \
    "$script_dir/scripts/02_characterization.sh" \
    "${common_args[@]}")

mapping_job="${mapping_job%%;*}"

printf "Characterization\t%s\n" "$mapping_job" >> "$job_file"

echo "Characterization array submitted: $mapping_job"

# ========================================
# 7. Submission summary
# ========================================

echo "========================================"
echo "WGS pipeline submitted successfully"
echo "========================================"

echo "Project: $project_name"
echo "Total samples: $n"
echo "Total groups: $n_groups"
echo "Samples per group: see groups.tsv"
echo "Maximum concurrent tasks per array: $max_parallel"
echo "Array range: $array_range"

echo ""
echo "Assembly Job ID: $assembly_job"
echo "Characterization Job ID: $mapping_job"

echo ""
echo "Run directory: $run_dir"
echo "Result directory: $result_dir"
echo "Sample manifest: $manifest"
echo "Group manifest: $group_manifest"

echo ""
echo "After all jobs have finished, run:"
printf 'bash %q %q\n' \
    "$script_dir/scripts/03_summary.sh" "$run_dir"

echo "========================================"
