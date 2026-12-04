#!/bin/bash
set -eu -o pipefail

#TODO merge into map.sh?

module load minimap2/2.28
module load modkit/0.5.0


## SETUP
mappedgenome=${1}
sampleOutdir=${2}
BS=${3}
src=${4}
SampleReads=${5}

name=$(basename $sampleOutdir)


echo "Output directory: ${sampleOutdir}, BS: ${BS}, Genomes: ${mappedgenome}"
date


mkdir -p ${sampleOutdir}


#TMPDIR=tmp/${sampleOutdir}
#mkdir -p ${TMPDIR}
echo "Running on $HOSTNAME. Using ${TMPDIR} as tmp"


echo "FiberSeq Analysis - ${name}}"
#No tolerance for alternate directories as in dnase pipeline
#NB SampleReads can have multiple files so just use first
fc=`find ${SampleReads}/${BS}_*.bam | head -1 | xargs readlink -f | xargs dirname | xargs dirname | xargs dirname | xargs basename`
echo "Flowcell ${fc}"

#Sets ${readgroup}
#lims.py must be present in src, which submit.sh normally does (but note lims.py is in flowcells not dnase)
source ${src}/getReadgroup.sh "${BS}" "${fc}" "${src}"

echo
echo "Merging bams"
samtools merge -c -@ $NSLOTS -l 1 ${TMPDIR}/${name}.${mappedgenome}.unmapped.bam ${SampleReads}/${BS}_*.bam

echo -e -n "Number of reads\t${name}\t"
samtools view -c ${TMPDIR}/${name}.${mappedgenome}.unmapped.bam


echo
echo "6ma calling statistics"
modkit summary ${TMPDIR}/${name}.${mappedgenome}.unmapped.bam

#identify specific thresholds (0.1 is default)
#modkit sample-probs -p 0.1 ${TMPDIR}/${name}.${mappedgenome}.unmapped.bam


echo
echo "Mapping to reference ${mappedgenome} with minimap2"
date

#Sets ${referencefasta}
source ${src}/genomeinfo.sh ${mappedgenome}

#Copy over SAM tags from process_DddA_bam.py using FASTQ header
samtools fastq -T "*" ${TMPDIR}/${name}.${mappedgenome}.unmapped.bam |
#NB -Y uses soft clipping for supplementary alignments
#TODO try increasing bandwith to suppress gaps as supplementary alignments?
#-r 1000,100000 didn't change anything
minimap2 --MD -Y -y -t $NSLOTS -a -x map-ont -R "${readgroup}" ${referencefasta} - > ${TMPDIR}/${name}.${mappedgenome}.bam


echo
echo "sorting"
samtools sort -@ $NSLOTS -O bam -m 10000M -l 9 ${TMPDIR}/${name}.${mappedgenome}.bam > ${TMPDIR}/${name}.${mappedgenome}.sorted.bam


echo
echo "Threshold M6A calls"
#from https://fiberseq.github.io/quick-start.html
#filters the ONT data for the best 6mA calls and write to stdout
#see also:
#https://github.com/nanoporetech/modkit/issues/492
#https://github.com/nanoporetech/modkit/issues/503
#-p 0.1 must be thresholding to cut off bottom decile of calls but it's not in documentation for call-mods
modkit call-mods -t $NSLOTS -p 0.1 ${TMPDIR}/${name}.${mappedgenome}.sorted.bam ${TMPDIR}/${name}.${mappedgenome}.thresholded.bam


echo
echo "fiber-tools add nucleosomes"
#TODO why not in analysis.sh instead for Fiber-seq data?
ft add-nucleosomes -v ${TMPDIR}/${name}.${mappedgenome}.thresholded.bam ${sampleOutdir}/${name}.${mappedgenome}.bam
samtools index ${sampleOutdir}/${name}.${mappedgenome}.bam


#BUGBUG why here and not in analysis.sh? Only downside would be retaining another bam file and potential confusion from having analysis.sh generating new bam files.
###Prep for UCSC track links
if [[ "${mappedgenome}" =~ ^cegsvectors ]]; then
    #Need to append cegsvectors genome to keep track names for multiple genome unique
    ucscName="${name}-${mappedgenome//cegsvectors_}"
else
    ucscName="${name}"
fi


echo "track name='${ucscName}' visibility=pack pairSearchRange=10000 maxItems=10000 type=bam minAliQual=0 bigDataUrl=https://mauranolab:chromatin@cascade.isg.med.nyu.edu/~mauram01/analysis/scratch/fiberseq/${sampleOutdir}/${name}.${mappedgenome}.bam"


echo
echo


#echo
#echo "Statistics"
#echo -e "sample\treadlength" > /tmp/read.lengths.txt
#excl 2ndary
#    samtools view -F 256 $bam | awk -v base=${name} -F "\t" 'BEGIN {OFS="\t"} {print base, length($10)}' >> /tmp/read.lengths.txt


echo
echo "Done!"
date
