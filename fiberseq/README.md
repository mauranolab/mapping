# Maurano Lab single-molecule Fiber-seq and DAF-seq processing pipeline
Performs mapping and basic analysis for Fiber-seq and DAF-seq data. DAF-seq pipeline includes duplicate calling and genotyping pipeline for readout of multiplexed Big-IN deliveries.

## Usage
submit.sh genomesToMap analysisType samplePrefix BS
1. analysisType - broken into two verbs, separated by a comma. Must be chosen from this list:
  * processingCommand: mapAndCallM6A (for PacBio Fiber-seq only), map, aggregate, none
  * sampleType: fiberseq, ont_fiberseq, dafseq
2. genomesToMap - comma-separated list of reference genomes
3. samplePrefix - prefix to be appended to output, possible including directory tree and filename prefix
4. BS - sample identifier used to identify fastq files and name output

## Dependencies:
1. Major module dependencies listed in submit.sh
2. SGE-based grid submission system (we use with SLURM using [sge2slurm](https://github.com/mauranolab/sge2slurm))
3. Some dependencies from the dnase and flowcells directories in this repository
