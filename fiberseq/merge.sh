#!/bin/bash
set -eu -o pipefail


## SETUP
mappedgenome=${1}
sampleOutdir=${2}
#Not presently used
BS=${3}
shift 3
SampleReads=$@

name=$(basename $sampleOutdir)


mkdir -p ${sampleOutdir}


#TMPDIR=tmp/${sampleOutdir}
#mkdir -p ${TMPDIR}
echo "Running on $HOSTNAME. Using ${TMPDIR} as tmp"
echo "Merging bams; output name ${name} (${SampleReads}) against genome ${mappedgenome}"
date


echo
echo "Merging"
date
samtools merge -c -@ $NSLOTS -l 9 ${sampleOutdir}/${name}.${mappedgenome}.bam ${SampleReads}


echo
echo "Indexing"
date
samtools index ${sampleOutdir}/${name}.${mappedgenome}.bam


echo
echo "Done!"
date
