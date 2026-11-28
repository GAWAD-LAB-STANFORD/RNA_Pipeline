# Guide to RNA_Pipeline

- [Purpose](#purpose)
- [Requirements](#requirements)
- [How To Run](#how-to-run)
- [What It Does Exactly](#what-it-does-exactly)

## Purpose
- This pipeline analyzes paired-end RNA-seq fastq.gz files

## Requirements
- Each sbatch script requests the lab's SLURM partition, `cgawad`
- The scripts load these modules with `ml`:
    - `R/4.2.0`, `python/3.6.1`, `java/11.0.11` and `gsl`
    - `biology`, followed by `bcl2fastq`, `bwa`, `samtools`, `gatk`, `star/2.5.4b`, `bedtools` and `bcftools`
- The scripts read tools, reference files and R libraries from fixed lab paths:
    - QualiMap (`qualimap_v2.2.1`) and PreSeq: `/oak/stanford/groups/cgawad/Sequencing_Analysis_Tools`
    - hg38 FASTA, bedtools genome file, BED, interval list, known-sites VCFs and STAR index: `/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38`
    - R libraries: `/home/groups/cgawad/R_LIBS`
        - `correct_library_concentrations.R` loads tidyverse, reshape2, gridExtra and xml2
        - summarize_metrics.sh also calls `graph_coverage.R`, `graph_preseq.R` and `variant_class_analysis.R`, which are not in this repo
    - Default scratch folder: `/scratch/groups/cgawad/<YYYY-MM-DD>_<project>_Scratch`. The folder `/scratch/groups/cgawad` must already exist

## How To Run
- submit_all.sh is the master script. It submits 0_demultiplexer.sh, 1_split_fastqs.sh, 2_align_reads.sh and 3_process_sample.sh as SLURM jobs, then submits itself again with a SLURM dependency on those jobs to run the next batch or the next step. It submits at most 1000 array tasks per batch
    - For help, use the *-h* or *--help* option like:

    ```bash
    sh submit_all.sh --help
    ```

- Use absolute paths for files and folders, or start a path with ~ for your home directory
- You can have '/' or nothing at the end of a directory path, either is fine:
    - -r /home/groups/cgawad/results/
    - -r /home/groups/cgawad/results

### submit_all.sh
- **Run this script in order to run the entire pipeline**
- Required arguments: -p/--project >arg< and either -f/--fastq_dir >arg< or -r/--results_dir >arg<
    - Specify where your fastq.gz files are located (or will be put after you opt for the auto-demultiplexing) using *-f* or *--fastq_dir* and/or specify where to output the results using *-r* or *--results_dir*
        - If you do not specify a fastq directory, the program will assume the fastq.gz files are in the results directory you specified, and will end the program if no fastq.gz files are found
        - If you do not specify a results directory, the program will make a new folder with the current date in the name within the fastq directory 
    - Specify the project name using *-p* or *--project*. The pipeline uses it to name the merged metric tables, the pipeline status file, and the default results and scratch folders
- Optional arguments: -s/--scratch_dir >arg<, --err_out_dir >arg<, --skip_scratch, -b/--run_dir >arg<, --sample_sheet >arg<, --R1_suffix >arg<, --R2_suffix >arg<, --no_variant_class, --bam_suffix >arg<, --exome, --panel_bed >arg<, --panel_interval_list >arg<, --slurm >arg<
    - If you want to specify a directory to perform all intermediate steps in, specify with *-s* or *--scratch_dir*
    - If you want to specify a directory to output the standard error and out print statements of all jobs to, specify with *--err_out_dir*
    - If you want to skip having the pipeline run intermediate steps in scratch, use *--skip_scratch*
    - If you want the script to demultiplex your BCL files into fastq.gz files, specify the run folder with *-b* or *--run_dir*. The program will look for a sample sheet called SampleSheet.csv in the first level within the run_dir or you can specify a different sample sheet with *--sample_sheet*. The program will make the fastq directory if it does not exist and tell you the sizes of undeteremined vs fully demultiplexed reads
    - If you want to skip the slow summing of variant classes that gets performed by default using samtools pileup and bcftools then add the option *--no_variant_class*
    - The pipeline names each final BAM `<sample>.rna.bam`. Use the option *--bam_suffix* followed by a suffix to choose a different one
    - The parser accepts *--exome*, but no script in the repo defines the exome BED or interval list that the option selects
    - Provide a BED file with *--panel_bed* and an interval list with *--panel_interval_list* to restrict the GATK metrics to a panel. The pipeline exits if only one of the two is given. Coverage and PreSeq still use `Homo_sapiens_assembly38_n25chr.bed`
    - Besides the already implemented job name and standard error and output print statements, you can specify additional slurm commands for the pipeline job following the use of the option *--slurm*. If you use this option, **make sure it is the last one you use**
        - A useful example would be setting a future time to run the job and asking for email notifications like so:

        ```
        ... --slurm --begin=now+12hours --mail-type=ALL 
        ```

- Get some example submissions by using *-h* or *--help* options like:

    ```bash
    sh submit_all.sh --help
    ```

## What It Does Exactly

### submit_all.sh
- **0_demultiplexer.sh** - Demultiplexing will be done if specified
- **1_split_fastqs.sh** - For each sample, a job will be run to do the following:
    - Split the fastqs into smaller fastqs of 5 million reads per fastq
    - Count the R1 reads plus the R2 reads of the sample and write the total to `<sample>.read_counts.tsv`. The final step merges these files into `<project>.sample_read_counts.tsv` and deletes them
- **2_align_reads.sh** - For each split fastq, a job will be run to align the reads of these split fastqs to the human genome
- **3_process_sample.sh** - For each sample, a job will be run to do the following
    - Combine the aligned BAMs
    - Read group replacement of the combined BAM. The script also runs GATK BaseRecalibrator and ApplyBQSR, but it renames the read-group BAM to the final BAM name and deletes the recalibrated BAM
    - Compute QC metrics
        - WGS, alignment, insert size, base distribution, quality, GC bias, oxidation by GATK
        - WGS and 5 million read downsampled coverage by Bedtools
        - Alignment metrics by QualiMap
        - Estimated future coverage by PreSeq
- QC metrics will be summarized
    - Read counts, alignment metrics, oxidative artifacts, coverages, preseq
    - Initial library concentration correction calculated and plotted when *--run_dir* is given and the sample sheet has `Initial_Concentration` and `Desired_Cluster_Density` columns
- **summarize_metrics.sh** - The final submit_all.sh job will run this script to summarize sample metrics