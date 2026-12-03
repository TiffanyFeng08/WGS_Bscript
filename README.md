# WGS_Bscript_v2

## 1. Purpose

This Bash-based pipeline automates paired-end bacterial isolate illumina short read whole-genome sequencing (WGS) analysis on a Slurm-managed HPC cluster. It is designed to process multiple isolates efficiently, minimize repeated manual work, and produce traceable results suitable for downstream comparative genomics.

The main objectives are to:

- Automatically discover paired-end FASTQ files and identify sample names.
- Perform read quality control, adapter trimming, de novo assembly, mapping, assembly QC and genome annotation.
- Balance sample groups and parallelize computation using Slurm job arrays.
- Record sample-level analysis status and software-level elapsed times.
- Produce a single tab-separated genome quality and characterization table without requiring MultiQC.

This pipeline is intended for bacterial isolate short-read WGS, not metagenomic assembly or long-read sequencing.

## 2. Workflow and script structure

```text
repository/
├── README.md
├── LICENSE
└── WGS_Bscript_v2/
    ├── run_wgs.sh
    └── scripts/
        ├── 01_assembly.sh
        ├── 02_characterization.sh
        └── 03_summary.sh
```

| Script | Function | Execution |
|---|---|---|
| `run_wgs.sh` | User configuration, sample discovery, manifest generation, balanced grouping and job submission | Bash on login node |
| `01_assembly.sh` | Raw FastQC → Trimmomatic → trimmed FastQC → SPAdes → contig filtering → QUAST | Slurm array 1 |
| `02_characterization.sh` | BBMap → SAMtools statistics → Qualimap → Prokka | Slurm array 2 |
| `03_summary.sh` | Collect existing reports, timing records and SPAdes warnings | Manual lightweight Bash command |

The folder name shown above is illustrative; use the actual code directory in your repository.

The second array uses `aftercorr` to start a group after the corresponding assembly task exits successfully. Groups are independent; samples within a group are processed sequentially. Prokka requires successful assembly, not successful mapping or Qualimap. MultiQC is not currently required or integrated.

## 3. Quick start

### Requirements

- A Linux HPC system with Bash, Slurm and the required software modules (Lmod on Narval).
- Standard command-line tools, including GNU `find`, `sort`, `cut`, `awk`, `sed`, `realpath`, `mktemp` and `unzip`.
- Paired-end FASTQ files, an appropriate adapter FASTA file and a valid Slurm account.
- Sufficient project or scratch storage for intermediate FASTQ, assembly and BAM files.

### Step 1 — Configure the main script

Edit the **User configuration** section of `run_wgs.sh`. At minimum, provide your Slurm account, email, project name, project directory, raw-data directory, adapter file and sample naming settings.

```bash
account="YOUR_ACCOUNT"
email="YOUR_EMAIL"
project_name="Project_name"
path="/YOUR/PROJECT/PATH"
raw_data_path="/YOUR/RAW/DATA/PATH"
adapter="/YOUR/ADAPTER/PATH/Nextera.fa"
```

The project directory must already exist. Raw FASTQ files may be directly inside the raw-data directory or nested in subdirectories. Choose the adapter file according to the actual sequencing library preparation protocol.

### Step 2 — Configure sample naming

```bash
naming_mode="auto"
example_R1="Project01_Isolate01_S1_R1_001.fastq.gz"
example_sample="Project01_Isolate01"
delimiter="_"
r1_suffix="_R1_001.fastq.gz"
r2_suffix="_R2_001.fastq.gz"
```

In this example, the pipeline infers that fields 1–2 should be retained:

| Original identifier | Output sample ID |
|---|---|
| `Project01_Isolate01_S1` | `Project01_Isolate01` |
| `Project01_Isolate02_S2` | `Project01_Isolate02` |
| `Project01_Isolate03_S3` | `Project01_Isolate03` |

Use `naming_mode="original"` to retain the complete identifier after removing the read suffix. In auto mode, the desired name must correspond to a unique consecutive set of delimiter-separated fields. The read suffixes are configured explicitly; they are not inferred automatically.

R1 and R2 are paired before sample names are shortened. The pipeline checks file counts, expected mate paths, nonempty files, consistent naming structure and duplicate output identifiers. Original FASTQ files are not renamed or modified.

### Step 3 — Check and submit

From the directory containing `run_wgs.sh`:

```bash
for script in run_wgs.sh scripts/*.sh; do
    bash -n "$script" || exit 1
done
bash run_wgs.sh
```

Review the sample identification preview and enter `y` to submit the jobs. Enter `n` to test naming without submitting any computation. A run directory and manifest may still be created; `config.tsv` is saved only after confirmation in the current implementation.

### Step 4 — Monitor progress

```bash
squeue -u "$USER" -r
```

Inside the run directory, inspect `job_ids.tsv`, `logs/`, `status/` and `timing/`. To see a group log, for example:

```bash
tail -n 50 logs/01_assembly/*_0.out
```

`SUCCESS` indicates a software stage passed the pipeline's execution/output checks; it does not mean the biological quality of the sample is acceptable. FastQC quality flags are separate from execution status. `RUNNING` can remain after an interrupted task. Slurm `COMPLETED` does not necessarily mean every sample succeeded.

### Step 5 — Generate the summary

After both arrays have reached terminal states, run the summary command printed by the main script:

```bash
bash scripts/03_summary.sh /YOUR/PROJECT/PATH/run_XXXXXXXX
```

The summary uses existing reports rather than reanalyzing sequence data. It is intended as lightweight text processing; follow local login-node policies, especially for large datasets.

## 4. Software and environment

| Tool | Purpose | Version / environment status |
|---|---|---|
| FastQC | Raw and trimmed read QC | 0.12.1; StdEnv/2023 |
| Trimmomatic | Paired-end read trimming | 0.39; StdEnv/2023 |
| SPAdes | Isolate genome assembly | 4.2.0; StdEnv/2023 |
| BBMap / reformat.sh | Contig filtering and read mapping | 39.06; StdEnv/2023 |
| SAMtools | BAM sorting, indexing, coverage and flagstat | 1.22.1; StdEnv/2023 |
| QUAST | Assembly statistics | 5.2.0; verify final StdEnv |
| Qualimap | BAM quality assessment | 2.3; verify final StdEnv |
| Prokka | Bacterial genome annotation | 1.14.5; StdEnv/2020 |

Versions are taken from the supplied README; confirm against the final scripts and successful logs before release. QUAST and Qualimap module environments were corrected during testing, so their earlier environment settings must not be assumed to be the final ones. Use `module list` and `module spider TOOL/VERSION` to check prerequisites.

Module names, executable paths and database locations are cluster-specific. Adjust the `module load` blocks as necessary when moving to a different HPC system. The current Trimmomatic JAR path and Prokka executable/database paths depend on the installed modules (`EBROOTTRIMMOMATIC`, `EBROOTPROKKA`).

## 5. Parameters users can adjust

The following resource configuration was successfully used for the 92-isolate production batch. The trimming defaults below are intended for general use; adjust them based on read QC and library preparation.

```bash
group_size=8
max_parallel=4

trim_threads=8
assembly_threads=16
assembly_mem="32G"
assembly_time="04:00:00"

mapping_threads=8
mapping_mem="24G"
mapping_time="04:00:00"

headcrop=0
crop=0
slidingwindow="5:20"
min_read_length=50

min_contig=1000
quality_threshold=20
```

| Parameter | Meaning / guidance |
|---|---|
| `group_size` | Target maximum samples per task. Groups are balanced automatically. |
| `max_parallel` | Maximum simultaneous tasks per array, not a guarantee of immediate scheduling or separate nodes. |
| `trim_threads` | Threads supplied to FastQC and Trimmomatic; must not exceed `assembly_threads`. |
| `assembly_threads` | CPUs allocated to array 1 and SPAdes. 8 and 16 threads have been tested under different configurations. |
| `assembly_mem`, `assembly_time` | Memory and wall-time allocation for the whole first task, including QUAST. |
| `mapping_threads`, `mapping_mem`, `mapping_time` | Resource allocation for the whole second task, including Qualimap and Prokka. |
| `headcrop` | Number of leading bases to remove; 0 disables this step. |
| `crop` | Maximum read length before head cropping; 0 disables this step. |
| `slidingwindow` | Window length and mean Phred threshold, in `size:quality` format. |
| `min_read_length` | Minimum read length retained after trimming. |
| `min_contig` | Minimum retained contig length in bp. Changes affect downstream assembly statistics, mapping and annotation. |
| `quality_threshold` | Median Phred quality threshold used to flag read-position bins in the summary; does not change trimming. |
| `naming_mode`, example, delimiter and suffixes | Customize sample IDs and input-file recognition. |

Trimmomatic uses `-Xmx8g` and applies adapter clipping (`ILLUMINACLIP:adapter:2:30:10`), optional `CROP`, optional `HEADCROP`, `SLIDINGWINDOW`, then `MINLEN`, in that order. Both mates receive the same trimming settings. For example, `crop=290` and `headcrop=20` retain at most original positions 21–290 (270 bp); adapter and quality trimming can shorten reads further. Fixed cropping is disabled by default in the recommended public configuration. `MINLEN:50` is an explicit filtering choice, not a requirement for every dataset. Review raw and trimmed FastQC reports before choosing settings. SPAdes runs in `--isolate` mode, with an internal memory limit calculated from the task allocation (approximately 90%). BBMap and Qualimap Java heaps are currently calculated at approximately 75% of the mapping allocation. These settings can be tuned in the relevant analysis script if needed; do not change them casually when comparing experiments. Java heap limits are not total process memory limits.

The current email setting is `--mail-type=END,FAIL`. Add `BEGIN` if start notifications are desired. Avoid unnecessary per-task notifications for large arrays.

### Production benchmark

Three batches were submitted concurrently on Narval on December 1–2, 2026, before the final trimming-parameter refactor.

| Batch | Isolates | Assembly span | Characterization span | Overall elapsed span |
|---|---:|---:|---:|---:|
| 1 | 92 | 3h 49m | 3h 24m | 4h 29m |
| 2 | 90 | 3h 41m | 3h 19m | 4h 16m |
| 3 | 62 | 2h 31m | 2h 13m | 3h 10m |
| Combined | 244 | — | — | 4h 29m |

Elapsed spans are based on reported first-start and last-finish times, not summed CPU time, and exclude the manual summary step. The combined throughput was approximately 54.4 isolates/hour; this is a parallel throughput measure, not single-isolate latency. All 24 array tasks in the 92-isolate batch completed, with 92 successful timing records for each of 13 software steps (1,196 records). The other two batches reached completion; equivalent per-sample validation is not documented here.

| Software | Mean elapsed time per isolate (92-isolate batch, seconds) |
|---|---:|
| Raw FastQC | 18.65 |
| Trimmomatic | 66.14 |
| Trimmed FastQC | 14.03 |
| SPAdes | 451.34 |
| Contig filtering | 0.26 |
| QUAST | 3.97 |
| BBMap | 230.80 |
| SAMtools sort | 54.00 |
| SAMtools index | 2.11 |
| SAMtools coverage | 7.66 |
| SAMtools flagstat | 0.32 |
| Qualimap | 14.57 |
| Prokka | 82.28 |
| **Total recorded software time** | **946.13 (15.77 min)** |

| Resource metric (92 isolates) | Assembly | Characterization |
|---|---:|---:|
| Allocated CPUs per task | 16 | 8 |
| Requested memory | 32 GiB | 24 GiB |
| Longest task | 1h 26m 35s | 1h 17m 57s |
| Highest reported MaxRSS | 16.04 GiB | 13.60 GiB |
| Requested walltime | 4h | 4h |

For 92 isolates, the pipeline creates eight groups of 8 and four groups of 7. The 4-hour walltime applies to each task, not the entire batch. `aftercorr` allows stages to overlap across groups. These resource settings prioritize practical turnaround and safety margins rather than maximum CPU utilization. Runtimes vary with genome complexity, read count, trimming, filesystem conditions and scheduling; they are not guaranteed. The final configurable-trimming regression run took 2h 41m, with no issues reported during the user's checks; sample count was not recorded here.

## 6. What normally should not be changed

The user should not need to edit the following internal implementation details during routine use:

- The eight common positional arguments and four additional trimming arguments passed only to array 1, or the three-column `samples.tsv` format (`Sample`, `R1`, `R2`).
- The balanced `groups.tsv` calculation, group IDs, `aftercorr` dependency and sample-level status checks.
- File descriptor 3 (`read ... <&3` and `done 3< <(...)`), which keeps manifest input separate from the standard input used by external software.
- Run-specific output paths, per-group timing files and per-sample status files, which prevent output collisions.
- The use of filtered contigs for QUAST, mapping and annotation, so reported metrics refer to the same assembly.
- The summary column order and missing-value handling, unless the corresponding output/parser changes are intentional and tested.
- The independent software environment of each Slurm task. Switching modules inside one task does not change other tasks' shell environments.

Keep `set -euo pipefail` and the explicit software-error handling. An unhandled module-loading or system error can still terminate a task and block its dependent group. Optional QC failures should be isolated where possible, rather than preventing successful assemblies from being characterized.

## 7. Output files

Every submission creates a unique run directory using `mktemp`. A date/project-name prefix may optionally be added for readability, while retaining the random suffix to prevent collisions.

```text
run_XXXXXXXX/
├── samples.tsv
├── groups.tsv
├── config.tsv
├── job_ids.tsv
├── logs/
├── status/
├── timing/
└── result/
    ├── QC/
    ├── Trim/
    ├── SPAdes/
    ├── bbmap/
    ├── Annotation/
    └── Summary/
        ├── WGS_summary.tsv
        ├── performance_summary.tsv
        └── SPAdes_combined_warnings.txt
```

The 42-column `WGS_summary.tsv` contains one row per sample, including unsuccessful samples. It includes:

- R1/R2 read counts, overall read GC%, dominant GC peak, FastQC status, minimum median quality, low-quality position bins and maximum reported adapter percentage.
- Assembly N50, L50, contig count, largest contig, genome size and GC%.
- Length-weighted mean depth, percentage of assembly bases covered and primary mapping percentage.
- CDS, rRNA, tRNA, tmRNA, ncRNA and the total count of selected annotated gene-related features.
- Status of trimming, assembly, QUAST, mapping, Qualimap and annotation.

Missing or unavailable metrics are represented by `NA`. The GC peak is not a contamination diagnosis; FastQC adapter and quality flags are screening indicators. The selected gene-feature count is not necessarily the number of distinct biological gene loci. Coverage is measured against the retained assembly, not an independent reference genome.

Both `result/SPAdes/contigs_combine/` (before additional length filtering) and `result/SPAdes/filtered_contigs/` are retained. Use filtered contigs for routine genome comparisons and QC; use unfiltered contigs for dedicated plasmid, AMR or mobile-element screening when appropriate. Neither output guarantees complete plasmid reconstruction. Raw reads and assembly graphs may be needed for specialized analyses.

`performance_summary.tsv` combines software-level elapsed times for benchmarking. `SPAdes_combined_warnings.txt` collects available assembly warnings.

## 8. Known limitations and validation status

- Initial eight-isolate testing, production-scale runs totaling 244 isolates, and a subsequent configurable-trimming regression run have been performed.
- Qualimap compatibility was resolved and successful timing records were obtained for all 92 isolates in the documented batch.
- The summary was generated and selected metrics were checked against source reports; not every metric has been independently validated. In particular, partial rRNA annotations may be omitted from the rRNA and total selected feature counts, and rRNA/ncRNA fields can be `NA`. Consult original Prokka GFF/FFN/TXT files for these metrics. Do not interpret `NA` as biological absence.
- Taxonomic identification, MLST, plasmid reconstruction, completeness and contamination assessment are outside the scope of this pipeline.
- Automatic restart/resume and automatic intermediate-file cleanup are not implemented.

Current file discovery supports nested directories, but paired reads must be in the same directory. Multiple sequencing lanes for one sample are not automatically merged. Naming rules assume consistent delimiter-separated fields; duplicate IDs trigger an error. Filename/size checks do not establish FASTQ integrity or biological sample identity. Keep raw files and previous runs separate from recursive input searches, and review the full manifest before submitting. Symlinked files are not followed by the current `find -type f` search by default.

The pipeline does not automatically exclude poor-quality assemblies or establish isolate purity/completeness. Qualimap contributes an execution status to the current summary; its detailed metrics and MultiQC integration are future improvements. Both unsorted and sorted BAMs are currently retained, increasing storage use. A failed task may leave partial outputs; do not assume that rerunning the main script resumes an existing run.

## 9. Development and AI assistance

**Researcher / developer:** The researcher initiated this pipeline project based on their own bacterial isolate WGS workflow and previously developed Bash analysis scripts. They defined the scientific objectives, selected tools and analysis requirements, supplied real dataset structures and cluster constraints, directed decisions about grouping, QC, resource allocation and usability, configured the software modules, executed tests on Narval, inspected errors and supplied empirical benchmark data. They are responsible for scientific interpretation, validation, maintenance and release of the pipeline.

**AI-assisted development (ChatGPT, OpenAI):** ChatGPT assisted in restructuring Bash and Slurm scripts, proposing and explaining job dependencies, balanced grouping, sample naming, status tracking, timing and report-parsing logic. It helped interpret logs and benchmark data, suggest debugging and resource-tuning strategies, and draft documentation. The researcher and ChatGPT iteratively revised the design based on actual test results. ChatGPT did not independently run the pipeline on Narval or validate its scientific outputs. AI-generated code and suggestions require researcher review and testing.

This acknowledgement describes the respective contributions; it is not a claim of independent AI authorship or validation. Final author attribution, licensing and release decisions remain with the researcher (and any other contributors, as applicable). See the repository LICENSE for terms of use.
