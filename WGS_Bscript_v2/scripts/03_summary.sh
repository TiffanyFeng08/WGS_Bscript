#!/bin/bash

set -euo pipefail

# ========================================
# 1. Input parameters
# ========================================

if [[ $# -ne 1 ]]; then

    echo "Usage: bash 03_summary.sh RUN_DIRECTORY"

    exit 1

fi

run_dir="$(realpath "$1")"

result_dir="$run_dir/result"
manifest="$run_dir/samples.tsv"
config_file="$run_dir/config.tsv"

if [[ ! -s "$manifest" || ! -s "$config_file" ]]; then

    echo "ERROR: Missing manifest or configuration file."

    exit 1

fi

# Read quality threshold from configuration
quality_threshold=$(awk -F '\t' \
    '$1 == "quality_threshold" {print $2; exit}' \
    "$config_file")

echo "Run directory: $run_dir"
echo "Quality threshold: Q$quality_threshold"
echo "Started: $(date)"
# ========================================
# 2. Define directories
# ========================================

trimQC="$result_dir/QC/TrimQC_result"
quast_dir="$result_dir/QC/QUAST"
qualimap_dir="$result_dir/QC/Qualimap"
mapping_dir="$result_dir/bbmap"
annotation_dir="$result_dir/Annotation"
warnings_dir="$result_dir/QC/SPAdes_warnings"

status_dir="$run_dir/status"
timing_dir="$run_dir/timing"

summary_dir="$result_dir/Summary"

mkdir -p "$summary_dir"

summary_file="$summary_dir/WGS_summary.tsv"
performance_file="$summary_dir/performance_summary.tsv"
warnings_file="$summary_dir/SPAdes_combined_warnings.txt"

# Check required commands
for cmd in awk unzip; do

    if ! command -v "$cmd" >/dev/null 2>&1; then

        echo "ERROR: Command unavailable: $cmd"

        exit 1

    fi

done
# ========================================
# 3. Summary functions
# ========================================

# Extract analysis status
get_status() {

    local file="$1"

    if [[ -s "$file" ]]; then

        head -n 1 "$file"

    else

        printf "NOT_RUN\n"

    fi

}
# Extract statistics from FastQC
get_fastqc_stats() {

    local zip_file="$1"

    if [[ ! -s "$zip_file" ]]; then

        printf 'NA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n'

        return

    fi

    if ! unzip -p "$zip_file" '*/fastqc_data.txt' |
        awk -F '\t' -v q="$quality_threshold" '

        BEGIN {

            reads = "NA"
            gc_mean = "NA"
            gc_peak = "NA"
            gc_status = "NA"
            base_status = "NA"
            min_median = "NA"
            low_positions = "NA"
            seq_status = "NA"
            adapter_status = "NA"
            max_adapter = "NA"

            max_count = -1

            quality_seen = 0
            adapter_seen = 0

        }

        /^>>END_MODULE/ {

            section = ""

            next

        }

        /^>>/ {

            section = substr($1, 3)

            if (section == "Per sequence GC content")
                gc_status = $2

            if (section == "Per base sequence quality")
                base_status = $2

            if (section == "Per sequence quality scores")
                seq_status = $2

            if (section == "Adapter Content")
                adapter_status = $2

            next

        }

        /^#/ {next}

        section == "Basic Statistics" {

            if ($1 == "Total Sequences")
                reads = $2

            if ($1 == "%GC")
                gc_mean = $2

        }

        section == "Per sequence GC content" &&
        NF >= 2 && $1 ~ /^[0-9]+$/ {

            if ($2 > max_count) {

                max_count = $2
                gc_peak = $1

            }

        }

        section == "Per base sequence quality" &&
        NF >= 3 && $1 ~ /^[0-9]/ {

            if (quality_seen == 0 || $3 < min_median)
                min_median = $3

            quality_seen = 1

            if ($3 < q) {

                if (low_positions == "NA")
                    low_positions = $1

                else
                    low_positions = low_positions "," $1

            }

        }

        section == "Adapter Content" &&
        NF >= 2 && $1 ~ /^[0-9]/ {

            for (i = 2; i <= NF; i++) {

                if (adapter_seen == 0 || $i > max_adapter)
                    max_adapter = $i

                adapter_seen = 1

            }

        }

        END {

            if (quality_seen == 1 && low_positions == "NA")
                low_positions = "NONE"

            printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
                reads,
                gc_mean,
                gc_peak,
                gc_status,
                base_status,
                min_median,
                low_positions,
                seq_status,
                adapter_status,
                max_adapter

        }

    '; then

        return 1

    fi

}
# Extract a metric from a TSV report
get_tsv_metric() {

    local file="$1"
    local key="$2"

    if [[ ! -s "$file" ]]; then

        printf "NA\n"

        return

    fi

    awk -F '\t' -v key="$key" '

        $1 == key && NF >= 2 {

            if ($2 == "")
                print "NA"

            else
                print $2

            found = 1

            exit

        }

        END {

            if (!found)
                print "NA"

        }

    ' "$file"

}
# Extract primary mapping percentage
get_mapping_rate() {

    local file="$1"

    if [[ ! -s "$file" ]]; then

        printf "NA\n"

        return

    fi

    awk '

        $4 == "primary" && $5 == "mapped" {

            mapped = $1 + $3

            mapped_found = 1

        }

        $4 == "primary" && NF == 4 {

            total = $1 + $3

            total_found = 1

        }

        END {

            if (mapped_found && total_found && total > 0)
                printf "%.4f\n", mapped / total * 100

            else
                print "NA"

        }

    ' "$file"

}
# Extract annotation statistics
get_prokka_metric() {

    local file="$1"
    local key="$2"

    if [[ ! -s "$file" ]]; then

        printf "NA\n"

        return

    fi

    awk -F ': *' -v key="$key" '

        $1 == key {

            print $2

            found = 1

            exit

        }

        END {

            if (!found)
                print "NA"

        }

    ' "$file"

}
# ========================================
# 4. Create summary table header
# ========================================

columns=(

    Sample_ID

    R1_Total_reads
    R1_Read_GC_pct
    R1_GC_peak
    R1_GC_status
    R1_Base_quality_status
    R1_Min_median_Q
    R1_Low_quality_positions
    R1_Sequence_quality_status
    R1_Adapter_status
    R1_Max_adapter_pct

    R2_Total_reads
    R2_Read_GC_pct
    R2_GC_peak
    R2_GC_status
    R2_Base_quality_status
    R2_Min_median_Q
    R2_Low_quality_positions
    R2_Sequence_quality_status
    R2_Adapter_status
    R2_Max_adapter_pct

    N50_bp
    Contigs
    Genome_size_bp
    Genome_GC_pct
    Largest_contig_bp
    L50

    Mean_depth
    Genome_covered_pct
    Primary_mapping_pct

    CDS
    rRNA
    tRNA
    tmRNA
    ncRNA
    Total_annotated_gene_features

    Trim_status
    Assembly_status
    QUAST_status
    Mapping_status
    Qualimap_status
    Annotation_status

)

(
    IFS=$'\t'

    printf "%s\n" "${columns[*]}"

) > "$summary_file"
# ========================================
# 5. Generate sample summary
# ========================================

while IFS=$'\t' read -r sampleName x1 x2 <&3; do

    echo "Summarizing: $sampleName"

    # Pipeline status
    trim_status=$(get_status \
        "$status_dir/trim/${sampleName}.status")

    assembly_status=$(get_status \
        "$status_dir/assembly/${sampleName}.status")

    quast_status=$(get_status \
        "$status_dir/quast/${sampleName}.status")

    mapping_status=$(get_status \
        "$status_dir/mapping/${sampleName}.status")

    qualimap_status=$(get_status \
        "$status_dir/qualimap/${sampleName}.status")

    annotation_status=$(get_status \
        "$status_dir/annotation/${sampleName}.status")

    # FastQC reports
    r1_zip="$trimQC/${sampleName}_R1_001_paired_fastqc.zip"

    r2_zip="$trimQC/${sampleName}_R2_001_paired_fastqc.zip"

    # QUAST report
    quast_report="$quast_dir/$sampleName/report.tsv"

    # Mapping reports
    coverage_report="$mapping_dir/$sampleName/${sampleName}_coverage_summary.tsv"

    flagstat_report="$mapping_dir/$sampleName/${sampleName}_flagstat.txt"

    # Prokka report
    prokka_report="$annotation_dir/$sampleName/${sampleName}.txt"

        # ----------------------------------------
    # Read QC statistics
    # ----------------------------------------

    na_fastqc=$'NA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA'

    r1_stats="$na_fastqc"
    r2_stats="$na_fastqc"

    if [[ "$trim_status" == "SUCCESS" ]]; then

        if ! r1_stats=$(get_fastqc_stats "$r1_zip"); then

            r1_stats="$na_fastqc"

        fi

        if ! r2_stats=$(get_fastqc_stats "$r2_zip"); then

            r2_stats="$na_fastqc"

        fi

    fi
        # ----------------------------------------
    # Assembly statistics
    # ----------------------------------------

    n50="NA"
    contigs="NA"
    genome_size="NA"
    genome_gc="NA"
    largest_contig="NA"
    l50="NA"

    if [[ "$quast_status" == "SUCCESS" ]]; then

        n50=$(get_tsv_metric "$quast_report" "N50")

        contigs=$(get_tsv_metric "$quast_report" "# contigs")

        genome_size=$(get_tsv_metric "$quast_report" "Total length")

        genome_gc=$(get_tsv_metric "$quast_report" "GC (%)")

        largest_contig=$(get_tsv_metric "$quast_report" "Largest contig")

        l50=$(get_tsv_metric "$quast_report" "L50")

    fi
        # ----------------------------------------
    # Mapping statistics
    # ----------------------------------------

    mean_depth="NA"
    covered_pct="NA"
    mapping_rate="NA"

    if [[ "$mapping_status" == "SUCCESS" ]]; then

        mean_depth=$(get_tsv_metric \
            "$coverage_report" "Mean_depth")

        covered_pct=$(get_tsv_metric \
            "$coverage_report" "Genome_covered_pct")

        mapping_rate=$(get_mapping_rate "$flagstat_report")

    fi
        # ----------------------------------------
    # Annotation statistics
    # ----------------------------------------

    cds="NA"
    rrna="NA"
    trna="NA"
    tmrna="NA"
    ncrna="NA"
    total_features="NA"

    if [[ "$annotation_status" == "SUCCESS" ]]; then

        cds=$(get_prokka_metric "$prokka_report" "CDS")

        rrna=$(get_prokka_metric "$prokka_report" "rRNA")

        trna=$(get_prokka_metric "$prokka_report" "tRNA")

        tmrna=$(get_prokka_metric "$prokka_report" "tmRNA")

        ncrna=$(get_prokka_metric "$prokka_report" "ncRNA")

        # Count selected gene-related features from GFF
        gff_file="$annotation_dir/$sampleName/${sampleName}.gff"

        if [[ -s "$gff_file" ]]; then

            total_features=$(awk -F '\t' '

                /^##FASTA/ {exit}

                /^#/ {next}

                $3 == "CDS" ||
                $3 == "rRNA" ||
                $3 == "tRNA" ||
                $3 == "tmRNA" ||
                $3 == "ncRNA" {

                    count++

                }

                END {

                    print count + 0

                }

            ' "$gff_file")

        fi

    fi
        # ----------------------------------------
    # Write summary row
    # ----------------------------------------

    row=(

        "$sampleName"

        "$r1_stats"
        "$r2_stats"

        "$n50"
        "$contigs"
        "$genome_size"
        "$genome_gc"
        "$largest_contig"
        "$l50"

        "$mean_depth"
        "$covered_pct"
        "$mapping_rate"

        "$cds"
        "$rrna"
        "$trna"
        "$tmrna"
        "$ncrna"
        "$total_features"

        "$trim_status"
        "$assembly_status"
        "$quast_status"
        "$mapping_status"
        "$qualimap_status"
        "$annotation_status"

    )

    (
        IFS=$'\t'

        printf "%s\n" "${row[*]}"

    ) >> "$summary_file"

done 3< <(tail -n +2 "$manifest")
# ========================================
# 6. Combine performance records
# ========================================

printf "Sample\tSoftware\tElapsed_seconds\tStatus\n" \
    > "$performance_file"

shopt -s nullglob

for file in "$timing_dir"/*.tsv; do

    if [[ -s "$file" ]]; then

        tail -n +2 "$file" >> "$performance_file"

    fi

done
# ========================================
# 7. Combine SPAdes warnings
# ========================================

: > "$warnings_file"

while IFS=$'\t' read -r sampleName x1 x2 <&3; do

    warning="$warnings_dir/${sampleName}_warnings.log"

    if [[ -s "$warning" ]]; then

        {

            echo "========================================"

            echo "Sample: $sampleName"

            echo "========================================"

            cat "$warning"

            echo ""

        } >> "$warnings_file"

    fi

done 3< <(tail -n +2 "$manifest")
# ========================================
# 8. Validate summary
# ========================================

expected_samples=$(awk 'END {print NR-1}' "$manifest")

reported_samples=$(awk 'END {print NR-1}' "$summary_file")

expected_columns=${#columns[@]}

if (( expected_samples != reported_samples )); then

    echo "ERROR: Sample number mismatch."

    exit 1

fi

if ! awk -F '\t' -v n="$expected_columns" '

    NF != n {

        printf "ERROR: Line %d has %d columns; expected %d\n",
            NR, NF, n

        failed = 1

    }

    END {

        exit failed + 0

    }

' "$summary_file"; then

    exit 1

fi

echo "========================================"
echo "WGS summary completed"
echo "========================================"

echo "Total samples: $reported_samples"
echo "Total columns: $expected_columns"

echo ""
echo "Genome summary:"
echo "$summary_file"

echo ""
echo "Performance summary:"
echo "$performance_file"

echo ""
echo "SPAdes warnings:"
echo "$warnings_file"

echo ""
echo "Finished: $(date)"
echo "========================================"