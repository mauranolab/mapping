#!/bin/bash
#2026nov27 trying to reenable this again, see problem below
set -eu -o pipefail

module load minimap2/2.28
module load dorado/1.2.0


## SETUP
genomesToMap=${1}
analysisType=${2}
sampleOutdir=${3}
BS=${4}
src=${5}
SampleReads=${6}

name=$(basename $sampleOutdir)


echo "Output directory: ${sampleOutdir}, BS: ${BS}, Genomes: ${genomesToMap}, analysisType:${analysisType}"
date


mkdir -p ${sampleOutdir}


#TMPDIR=tmp/${sampleOutdir}
#mkdir -p ${TMPDIR}
echo "Running on $HOSTNAME. Using ${TMPDIR} as tmp"


echo
echo "Will process reads file in ${SampleReads}"
echo -n -e "Number of reads in starting fastq files\t${name}\t"
zcat ${SampleReads}/*${BS}*.fastq.gz | grep "^@" | wc -l

echo
echo "combining and trimming fastqs"
zcat ${SampleReads}/*${BS}*.fastq.gz | dorado trim --emit-fastq  --sequencing-kit SQK-NBD114-24 --no-trim-primers | gzip -c -1 > ${TMPDIR}/${name}.fastq.gz
#Need to ensure kit is correct, I looked in final_summary_ file under protocol=. Is the same for all our ISG runs thru 2026-Mar-04
#Dorado doesn't seem to trim BCs, only native adapter even if you omit --no-trim-primers
#doesn't give useful stats on out
#some say porechop works better but is abandonware


echo
echo -e -n "Number of reads after trimming\t${name}\t"
zcat ${TMPDIR}/${name}.fastq.gz | grep "^@" | wc -l


echo "Storing read lengths"
#Not sorted
zcat ${TMPDIR}/${name}.fastq.gz | awk 'BEGIN {OFS="\t"; print "readname", "length"} NR%4==1 {name=$1} NR%4==2 {print substr(name, 2), length($0)}'  | gzip -c > ${sampleOutdir}/${name}.readlengths.txt.gz


#No tolerance for alternate directories as in dnase pipeline
#NB SampleReads can have multiple files so just use first
fc=`find ${SampleReads}/*${BS}*.fastq.gz | head -1 | xargs readlink -f | xargs dirname | xargs dirname | xargs dirname | xargs basename`
#BUGBUG randomly causing failure with set -eu -o pipefail
echo "Flowcell ${fc}"

echo
echo "Getting info for RG tag from LIMS"
#Sets ${readgroup}
#lims.py must also be present in src, which submit.sh normally does (but note lims.py is in flowcells not dnase)
source ${src}/getReadgroup.sh "${BS}" "${fc}" "${src}"

#mappedgenome=mm10
for mappedgenome in `echo ${genomesToMap} | perl -pe 's/,/ /g;'`; do
    echo
    echo "Mapping to reference ${mappedgenome}"
    
    #referencefasta=/gpfs/data/isg/annotation/fasta/mm10_no_alt_analysis_set/mm10_no_alt_analysis_set.fa.gz
    #Sets ${referencefasta}
    source ${src}/genomeinfo.sh ${mappedgenome}
    
    
    ###Prep for UCSC track links
    if [[ "${mappedgenome}" =~ ^cegsvectors ]]; then
        #Need to append cegsvectors genome to keep track names for multiple genome unique
        ucscName="${name}-${mappedgenome//cegsvectors_}"
    else
        ucscName="${name}"
    fi
    
    #Remove "new" from the end of path so that we can reprocess data without affecting live data
    projectdir=`pwd | perl -pe 's/^\/gpfs\/data\/mauranolab\/mauram01\///g;' | perl -pe 's/\/new$//g;'`
    UCSCbase="bigDataUrl=https://cascade.isg.med.nyu.edu/~mauram01/analysis/scratch/${projectdir}/${sampleOutdir}"
    if [[ "${annotationgenome}" != "cegsvectors" ]] && [[ "${annotationgenome}" != "enhancercluster" ]]; then
        #db parameter does not work for track hub assemblies
        UCSCbase="db=${annotationgenome} ${UCSCbase}"
    fi
    
    
    echo
    echo "mapping"
    date
    #NB -Y uses soft clipping for supplementary alignments
    #TODO try increasing bandwith to suppress gaps as supplementary alignments?
    #-r 1000,100000 didn't change anything
    minimap2 --MD -Y -t $NSLOTS -a -x map-ont --eqx -R "${readgroup}" ${referencefasta} ${TMPDIR}/${name}.fastq.gz |
    samtools sort -@ $NSLOTS -O bam -m 10000M -l 1 - > ${TMPDIR}/${name}.${mappedgenome}.bam
    samtools index ${TMPDIR}/${name}.${mappedgenome}.bam
    
    
    #echo
    #echo -n -e "Number of reads with ITR(L)-loxP-ITR(R)\t${name}\t"
    #don't count supplementary/secondary alignments
    #samtools view -F 2304 ${TMPDIR}/${name}.${mappedgenome}.bam | awk -F "\t" 'BEGIN {OFS="\t"} toupper($10)~/TTTACATACACTAAGTAACGATAACTTCGTATAGCATACATTATACGAAGTTATTATGATTGAGTGTATGTAAA/' | wc -l
    
    
    #Based on zenodo code for Swanson 2024 preprint
    echo
    echo "replace Da with IUPAC codes"
    date
    #BUGBUG does this actually write any IUPAC codes?
    #Seems to require a sorted and indexed bam file, not sure why. If unsorted, get error about finding MD tags.
    #Drops secondary/supplementary alignments, only outputs reads whose strand can be determined
    python ${src}/stergachislab/process_DddA_bam.py -b ${TMPDIR}/${name}.${mappedgenome}.bam
    #process_DddA_bam.py gives no control over output location
    
    echo
    echo "re-mapping"
    date
    #Copy over SAM tags from process_DddA_bam.py using FASTQ header
    samtools fastq -T "*" ${TMPDIR}/${name}.${mappedgenome}_corrected.bam  |
    minimap2 --MD -Y -y -t $NSLOTS -a -x map-ont --eqx -R "${readgroup}" ${referencefasta} - |
    samtools sort -@ $NSLOTS -O bam -m 10000M -l 9 - > ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.bam
    #index needed for 01_duplicate_ID.py and fuzzy_duplicate_ID.py
    samtools index ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.bam
    
    
    #TODO mostly redundant with logic in submit.sh
    if [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP305_Sox2_6g_PCR19" ]] || [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP305_Sox2_7g_PCR19" ]] || [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP305_Sox2_6g" ]] || [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP305_Sox2_7g" ]] || [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP300_Hprt_3g" ]] ||  [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP300_Hprt_4g" ]] ||  [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP300_Igf2_1g" ]] ||  [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP300_Igf2_4g" ]] ||  [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP400_SLC4A1_1g" ]] ||  [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP400_SLC4A1_2g" ]] ||  [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP400_HBB_1g" ]] ||  [[ "${mappedgenome}" == "enhancercluster_EnhancerCluster_LP400_HBB_2g" ]]; then
        echo
        echo "skipping marking and removing duplicates"
        
        cp -p ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.bam  ${TMPDIR}/${name}.${mappedgenome}.corrected_realigned.dedup.bam
    else
        echo
        echo "marking and removing duplicates"
        date
        
        python ${src}/fuzzy_duplicate_ID.py --bam ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.bam --name ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned #--verbose
        #Output:
        #${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.DAF_duplicate_reads.tsv
        #${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.DAF_DeDuplicated_zmws.txt -- Output list of deduped ZMWs to subset BAM (one ZMW per duplicate group).
        #${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.DAF_DeDuplicated_stats.tsv -- Output duplication stats.
        
        echo
        echo "Duplication Stats"
        date
        cat ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.DAF_DeDuplicated_stats.tsv
        
        echo
        ${src}/subsetBAM.py --include_readnames ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.DAF_DeDuplicated_zmws.txt ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.bam ${TMPDIR}/${name}.${mappedgenome}.corrected_realigned.dedup.bam
        
        gzip ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.DAF_duplicate_reads.tsv
        gzip ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.DAF_DeDuplicated_zmws.txt
        #TODO temporarily retain
        #rm -f ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.DAF_DeDuplicated_stats.tsv
        
        echo
        echo "track name='${ucscName}-realigned-dedup' description='${name} realigned using process_DddA_bam.py' visibility=squish pairSearchRange=10000 maxItems=10000 type=bam minAliQual=0 ${UCSCbase}/${name}.${mappedgenome}.corrected_realigned.dedup.bam"
    fi
    
    #NAPA/footprinting/01_ft_footprint.sh
    echo
    echo "fiber-tools converting ddda-to-m6a"
    date
    ft ddda-to-m6a ${TMPDIR}/${name}.${mappedgenome}.corrected_realigned.dedup.bam ${TMPDIR}/${name}.${mappedgenome}.corrected_realigned.dedup.m6a.bam
    
    
    echo
    echo "fiber-tools add nucleosomes"
    #Why here and not in analysis.sh? I guess because m6a-predict should be doing this already? Another downside would be retaining another bam file and potential confusion from having analysis.sh generating new bam files. Finally we use custom parameters for DAF-seq vs. Fiber-seq
    #more sensitive parameters from Swanson NBT 2025 paper
    ft add-nucleosomes -v -n 60 -c 70 --min-distance-added 15 -d 10 ${TMPDIR}/${name}.${mappedgenome}.corrected_realigned.dedup.m6a.bam ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup.bam
    samtools index ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup.bam
    
    
    #echo
    #echo "subsampling corrected_realigned.dedup track"
    ##NB does not include supplementary alignments(?)
    #fraction=$(samtools idxstats ${TMPDIR}/${name}.${mappedgenome}.corrected_realigned.dedup.bam | awk -v target=1000 'BEGIN {total=0} {total+=$3} END {if(target>total) {print 1} else {print target/total}}')
    #samtools view -b -F 2820 --subsample ${fraction} ${TMPDIR}/${name}.${mappedgenome}.corrected_realigned.dedup.bam > ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup.subsampled.bam
    #samtools view -c ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup.subsampled.bam
    #samtools index ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup.subsampled.bam
    
    #echo "track name='${ucscName}-realigned-dedup-subsampled' description='${name} realigned using process_DddA_bam.py and subsampled to ${fraction}' visibility=squish pairSearchRange=10000 maxItems=10000 type=bam minAliQual=0 ${UCSCbase}/${name}.${mappedgenome}.corrected_realigned.dedup.subsampled.bam"
    
    
    #TODO unused as of now
    #samtools view -b -d ST:CT ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup.bam > ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup_CT.bam
    #samtools view -b -d ST:GA ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup.bam > ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup_GA.bam
    #samtools index ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup_CT.bam
    #samtools index ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup_GA.bam
    
    
    echo
    echo "Calling Fiber-seq analysis.sh"
    #BUGBUG hacked suffix into mappedgenome
    #BUGBUG this is pretty fast for the custom references but can take 10-20" for mm10 etc. Submit separate jobs? Or maybe it's just better to separate mapping back out per genome
    ${src}/analysis.sh ${mappedgenome}.corrected_realigned.dedup ${analysisType} ${sampleOutdir} ${src}
    
    echo
    echo
    
    
    #echo
    #echo "Statistics"
    #echo -e "sample\treadlength" > /tmp/read.lengths.txt
    #excl 2ndary
    #    samtools view -F 256 $bam | awk -v base=${name} -F "\t" 'BEGIN {OFS="\t"} {print base, length($10)}' >> /tmp/read.lengths.txt
done


echo
echo "Finished mapping loop"
date


echo
echo "Done!"
date
