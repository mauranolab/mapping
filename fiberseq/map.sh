#!/bin/bash
set -eu -o pipefail


## SETUP
mappedgenome=${1}
analysisType=${2}
sampleOutdir=${3}
#Not presently used
BS=${4}
src=${5}
SampleReads=${6}

name=$(basename $sampleOutdir)


echo "Output directory: ${sampleOutdir}, BS: ${BS}, Genomes: ${mappedgenome}, analysisType:${analysisType}"
date


processingCommand=`echo "${analysisType}" | awk -F "," '{print $1}'`
sampleType=`echo "${analysisType}" | awk -F "," '{print $2}'`


mkdir -p ${sampleOutdir}


#TMPDIR=tmp/${sampleOutdir}
#mkdir -p ${TMPDIR}
echo "Running on $HOSTNAME. Using ${TMPDIR} as tmp"


echo "FiberSeq Analysis - ${name}}"
#No tolerance for alternate directories as in dnase pipeline
#NB SampleReads can have multiple files so just use first
fc=`find ${SampleReads} | head -1 | xargs readlink -f | xargs dirname | xargs dirname | xargs dirname | xargs basename`
echo "Flowcell ${fc}"

echo "Set readgroup"
date
echo
#Sets ${readgroup}
#lims.py must be present in src, which submit.sh normally does (but note lims.py is in flowcells not dnase)
source ${src}/getReadgroup.sh "${BS}" "${fc}" "${src}"

#Update @RG in PacBio bam files
${src}/updateSAMHeaderRG.py --readgroup `echo -e ${readgroup} | perl -pe 's/\t/:/g;'` ${SampleReads} ${TMPDIR}/${name}.unmapped.bam

#TODO Alternative approach:
#| awk -F "\t" 'BEGIN {OFS="\t"; ORS="\t"} {print $1; for(i=2; i<=NF; i++) {if($i!~/^ID:/) { print $i;}}}' 
#echo -e "${readgroup}" > ${TMPDIR}/readgroup.dict
#explicitly won't combine @RG entries with different ID, uses pysam to parse header file so requires an ID
#${src}/filter_reads.py --reheader ${TMPDIR}/readgroup.dict - -


if [[ "${processingCommand}" == "mapAndCallM6A" ]]; then
    echo "m6a Analysis"
    date
    echo
    
    
    ## Annotate m6A
    #NB not needed for PacBio SPQR chemistry when running onboard jasmine caller
    #https://github.com/fiberseq/fibertools-rs/issues/71
    
    #doesn't seem to use much memory
    #BUGBUG spamming stdout with "WARN  fibertools_rs::subcommands::fire] FIRE: no msp annotations on record; skipping"
    ft predict-m6a --keep --threads ${NSLOTS} ${TMPDIR}/${name}.unmapped.bam ${TMPDIR}/${name}.m6a.bam
    mv ${TMPDIR}/${name}.m6a.bam ${TMPDIR}/${name}.unmapped.bam
fi


echo
echo "Mapping to ${mappedgenome} with pbmm2..."
date
#can be created in your home as follows:
#conda install pbmm2=1.13.0
#conda create -n pacbio_pbmm2 pbmm2
module unload python
module add anaconda3
conda activate pacbio_pbmm2


#pbmm2
GENOMEMMI="/gpfs/data/isg/annotation/pbmm2Index/${mappedgenome}/${mappedgenome}.mmi"

pbmm2 align --preset HiFi --num-threads ${NSLOTS} --sort --sort-memory 1G --unmapped --log-level INFO ${GENOMEMMI} ${TMPDIR}/${name}.unmapped.bam ${TMPDIR}/${name}.${mappedgenome}.bam

#Does not populate PP in pbmm2 @PG entry


echo
echo "fiber-tools add nucleosomes"
date
#Why here and not in analysis.sh? I guess because m6a-predict should be doing this already? Another downside would be retaining another bam file and potential confusion from having analysis.sh generating new bam files. Finally we use custom parameters for DAF-seq vs. Fiber-seq
ft add-nucleosomes -v ${TMPDIR}/${name}.${mappedgenome}.bam ${sampleOutdir}/${name}.${mappedgenome}.bam



echo
echo "Done!"
date
