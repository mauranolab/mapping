#!/bin/bash
set -eu -o pipefail

genomesToAnalyze=${1}
sampleOutdir=${2}
#Either a custom reference, or "none"
flankmapping=${3}
src=${4}
#src="/gpfs/data/mauranolab/mauram01/fiberseq/src"

name=$(basename $sampleOutdir)

#TMPDIR=tmp/${sampleOutdir}
#mkdir -p ${TMPDIR}
echo
echo
echo "Running on $HOSTNAME. Using ${TMPDIR} as tmp"
echo "genomesToAnalyze: ${genomesToAnalyze}"
echo "Assigning payloads for ${name}"
echo "flankmapping: ${flankmapping}"
date

#Genotype payloads against custom references


echo
rm -f ${TMPDIR}/allreadnames.txt; touch ${TMPDIR}/allreadnames.txt
rm -f ${TMPDIR}/reads.payloads.assignments.raw.txt; touch ${TMPDIR}/reads.payloads.assignments.raw.txt
for mappedgenome in `echo ${genomesToAnalyze} | perl -pe 's/,/ /g;'`; do
    echo "genotyping against ${mappedgenome}"
    #-F 2820 -q 1 must match parameters used in summarizeAlignments.py
    samtools view -F 2820 -q 1 ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.bam | cut -f1 | sort >> ${TMPDIR}/allreadnames.txt
    
    ${src}/summarizeAlignments.py ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.bam > ${TMPDIR}/reads.${mappedgenome}.txt
    
    #Identify spacer and TF deletion locations to require better match over these regions
    source ${src}/genomeinfo.sh ${mappedgenome} > /dev/null
    bedfile=${referencefasta/.fa.gz/.bed}
    if [ -s "${bedfile}" ]; then
        awk -F "\t" 'BEGIN {OFS="\t"} $4~/^(BsiWI|AvrII|PCR)_/ || $4~/DHS23\./ || $4~/DHS24\.[1-5]\-/' ${bedfile} > ${TMPDIR}/mask.${mappedgenome}.bed
        if [ -s "${TMPDIR}/mask.${mappedgenome}.bed" ]; then
            #BUGBUG match by payload bedfile means this gets unintentionally run on DHS pools without any TF deletions
            echo -n "Additionally requiring alignment pass QC against elements: "
            cut -f4 ${TMPDIR}/mask.${mappedgenome}.bed | perl -pe 's/\n/, /g;' | perl -pe 's/, $/\n/g;'
            bedops -m ${TMPDIR}/mask.${mappedgenome}.bed > ${TMPDIR}/mask.${mappedgenome}.merged.bed
            
            ${src}/summarizeAlignments.py --bed ${TMPDIR}/mask.${mappedgenome}.merged.bed ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.bam | cut -f1 > ${TMPDIR}/readnames.passingmask.${mappedgenome}.txt
            
            echo -n -e "Reducing from "
            cat ${TMPDIR}/reads.${mappedgenome}.txt | wc -l | perl -pe 's/\n/ to /g;'
            
            #TODO match only on column 1 of ${TMPDIR}/reads.${mappedgenome}.txt
            set +e
            #In case of zero matches
            cat ${TMPDIR}/reads.${mappedgenome}.txt | fgrep -f ${TMPDIR}/readnames.passingmask.${mappedgenome}.txt > ${TMPDIR}/reads.${mappedgenome}.masked.txt
            set -e
            cat ${TMPDIR}/reads.${mappedgenome}.masked.txt >> ${TMPDIR}/reads.payloads.assignments.raw.txt
            
            cat ${TMPDIR}/reads.${mappedgenome}.masked.txt | wc -l | perl -pe 's/\n/ /g;'
            echo "payload assignments."
            
            continue
        fi
    fi
    
    #No additional regions were identified for filtering, so print the primary assignments
    cat ${TMPDIR}/reads.${mappedgenome}.txt >> ${TMPDIR}/reads.payloads.assignments.raw.txt
done

cat ${TMPDIR}/reads.payloads.assignments.raw.txt | sort -k1,1 -k8,8nr | awk 'BEGIN {OFS="\t"; print "alignment_name", "reference", "aligned_length", "query_length", "fraction_ref", "indel_proportion", "mismatch_proportion", "overall_score"} {print}' | gzip -c > ${sampleOutdir}/${name}.reads.payloads.assignments.raw.txt.gz


echo
echo -n -e "Number of unique alignments mapped\t${name}\t"
sort ${TMPDIR}/allreadnames.txt | uniq | wc -l

echo -n -e "Number of alignments with raw PL assignment\t${name}\t"
zcat ${sampleOutdir}/${name}.reads.payloads.assignments.raw.txt.gz | tail +2 | wc -l

echo -n -e "Number of unique alignments with raw PL assignment\t${name}\t"
#No need to sort since reads.payloads.assignments.raw.txt.gz is sorted by read name
zcat ${sampleOutdir}/${name}.reads.payloads.assignments.raw.txt.gz | tail +2 | cut -f1 | uniq | wc -l

echo
echo "Raw Payload assignments"
zcat ${sampleOutdir}/${name}.reads.payloads.assignments.raw.txt.gz | tail +2 | cut -f2 | sort -g | uniq -c | sort -k1,1g


if [[ "${flankmapping}" == "none" ]]; then
    #Strip header
    zcat ${sampleOutdir}/${name}.reads.payloads.assignments.raw.txt.gz | tail +2 | gzip -c > ${TMPDIR}/${name}.reads.payloads.assignments.filtered.txt.gz
    #We don't enforce prop_query_aligned cutoff here since we didn't add in the flank lengths and so can't know the full read length
    tiebreakercolumn="aligned_length"
else
    echo
    echo "Will analyze alignments to flanking regions"
    rm -f ${TMPDIR}/reads.flanks.assignments.raw.txt; touch ${TMPDIR}/reads.flanks.assignments.raw.txt
    rm -f ${sampleOutdir}/${name}.m6a.flanks.bed; touch ${sampleOutdir}/${name}.m6a.flanks.bed
    numFlankRefs=0
    for curFlankCustomReference in `echo ${flankmapping} | perl -pe 's/,/ /g;'`; do
        numFlankRefs=$((numFlankRefs + 1))
        echo "Computing alignment statistics for flanking sequence ${numFlankRefs} in ${curFlankCustomReference}"
        ${src}/summarizeAlignments.py --min_fraction_ref 0.7 ${sampleOutdir}/${name}.${curFlankCustomReference}.corrected_realigned.bam >> ${TMPDIR}/reads.flanks.assignments.raw.txt
        
        #TODO
        #We only make M6A bed for dedup file, so some flanking reads will be missing
        #There are also examples of reads present 1, 3, and 4 times for some reason
        #Should also restrict to reads passing rest of PL QC
        zcat ${sampleOutdir}/${name}.${curFlankCustomReference}.corrected_realigned.dedup.m6a.bed.gz >> ${sampleOutdir}/${name}.m6a.flanks.bed
    done
    
    cat ${TMPDIR}/reads.flanks.assignments.raw.txt | sort -k1,1 -k8,8nr | awk 'BEGIN {OFS="\t"; print "alignment_name", "reference", "aligned_length", "query_length", "fraction_ref", "indel_proportion", "mismatch_proportion", "overall_score"} {print}' | gzip -c > ${sampleOutdir}/${name}.reads.flanks.assignments.raw.txt.gz
    
    #Retain a list of reads that has 2 valid flank mappings, and calculate the total aligned length
    zcat ${sampleOutdir}/${name}.reads.flanks.assignments.raw.txt.gz | tail +2 | awk -F "\t" 'BEGIN {OFS = "\t"} {
        if ($1 != prev_read && NR > 1) {
            print current_read, sum, n
            sum = 0
            n = 0
        }
        current_read = $1
        prev_read = $1
        sum += $3
        n += 1
    }
    END {
        if (NR >= 1) {
            print current_read, sum, n
        }
    }' |
    #Are there any primer pairs with only one flank?
    awk -v numFlankRefs="${numFlankRefs}" -F "\t" 'BEGIN {OFS="\t"} $3==numFlankRefs' | cut -f1-2 > ${sampleOutdir}/${name}.reads.flanks.assignments.txt
    
    
    #Keep reads that overlap with both flanks, and add on prop_query_aligned column
    #compute prop_query_aligned as (aligned_length+aligned_length_flanks-68)/query_length
    #68 represents the sum of the lengths of the Big-IN loxP/loxM sites, which are present in both the flank and payload custom references.
    #LP305 mappings are further corrected for the 470 bp of scar and ITR that appear in both the LP and flank mappings at EnhancerCluster_LP305_Sox2_6g and EnhancerCluster_LP305_Sox2_7g.
    #BUGBUG note if LP305 or ITRs were used elsewhere this would have to be updated
    #awk will interpret NA from aligned_length_flanks as 0
    #Note we only populate aligned_length_flanks for reads with alignments to both flanks
    zcat ${sampleOutdir}/${name}.reads.payloads.assignments.raw.txt.gz | ${src}/lookup.pl -d ${sampleOutdir}/${name}.reads.flanks.assignments.txt -k 1 -v 2 -l 1 -m -n aligned_length_flanks |
    awk -F "\t" 'BEGIN {OFS="\t"} \
    NR==1 {$(NF+1)="prop_query_aligned";print} NR>1 { \
        total_aligned_length = $3+$9-68; \
        if ($2=="LP305") { total_aligned_length -= 470 } \
        if(total_aligned_length<0) { total_aligned_length=0; } \
        $(NF+1) = total_aligned_length/$4; \
        print; }' > ${TMPDIR}/${name}.reads.payloads.assignments.raw.txt
    cat ${TMPDIR}/${name}.reads.payloads.assignments.raw.txt | gzip -c > ${sampleOutdir}/${name}.reads.payloads.assignments.raw.txt.gz
    
    #Enforce mapping to both flanks and require >90% of the read sequence be aligned
    zcat ${sampleOutdir}/${name}.reads.payloads.assignments.raw.txt.gz |
    awk -F "\t" 'BEGIN {OFS="\t"} $NF!="NA" && $NF>0.90' | gzip -c > ${TMPDIR}/${name}.reads.payloads.assignments.filtered.txt.gz
    
    echo
    echo -n -e "Number of unique alignments with valid flanks and 90% of query aligned to reference\t${name}\t"
    #${TMPDIR}/${name}.reads.payloads.assignments.filtered.txt.gz has no header
    #No need to sort since reads.payloads.assignments.raw.txt.gz is sorted by read name
    zcat ${TMPDIR}/${name}.reads.payloads.assignments.filtered.txt.gz | cut -f1 | uniq | wc -l
    
    tiebreakercolumn="prop_query_aligned"
fi


#Consolidate multiple mappings by failing those with <90% of the max score
#Input file must be sorted on alignment name. Awk uses array so file doesn't need to be sorted on tiebreaker column
zcat ${TMPDIR}/${name}.reads.payloads.assignments.filtered.txt.gz |
awk -v tiebreakercolumn="${tiebreakercolumn}" -F "\t" 'BEGIN {OFS="\t"}
function process_read() {
    for(i=1; i <= numrows; i++) {
        if(scores[i] >= 0.90 * max_score) {
            print lines[i]
        }
    }
}
{
    read_name = $1
    if(tiebreakercolumn=="aligned_length") {
        score = $3 #aligned_length;
    } else if(tiebreakercolumn=="query_length") {
        score = $4 #query_length;
    } else if(tiebreakercolumn=="overall_score") {
        score = $8
    } else if(tiebreakercolumn=="prop_query_aligned") {
        score = $10
    } else {
        print "ERROR"
    }
    
    if(NR == 1) { current_read = read_name }
    
    if(read_name != current_read) { 
        process_read()
        
        numrows = 0
        max_score = 0
        current_read = read_name
    }
    
    numrows++
    lines[numrows] = $0
    scores[numrows] = score
    if (score > max_score) {max_score = score }
}
END { if (numrows > 0) process_read() }' |
cut -f1-2 > ${TMPDIR}/${name}.reads.payloads.assignments.txt

echo -n -e "Number of unique alignments after consolidating multiple alignments\t${name}\t"
#${TMPDIR}/${name}.reads.payloads.assignments.txt has no header
#No need to sort since reads.payloads.assignments.raw.txt.gz is sorted by read name
cat ${TMPDIR}/${name}.reads.payloads.assignments.txt | cut -f1 | uniq | wc -l


echo
echo "Generating M6A track"
#Adapted from makeCustomReference.sh cleanChromName(). Does not limit to 3 MenDel fields like that version.
cleanAndStripChromName () {
    echo $1 | perl -pe 's/^(cegsvectors|enhancercluster)_//g;' | perl -pe 's/[ \n]+//g;' | perl -pe 's/[^[:alnum:]\-\<\>]/_/g;';
}

for mappedgenome in `echo ${genomesToAnalyze} | perl -pe 's/,/ /g;'`; do
#    echo "${mappedgenome}" > /dev/stderr
    
    zcat ${sampleOutdir}/${name}.${mappedgenome}.corrected_realigned.dedup.m6a.bed.gz | 
    ${src}/lookup.pl -d ${TMPDIR}/${name}.reads.payloads.assignments.txt -k 1 -v 2 -l 4 -m |
    
    #Limit assignments to those relevant for current custom reference
    #BUGBUG sets ID to be chromosome name instead of read name for downstream spacer analysis
    awk -v payloadname=`cleanAndStripChromName ${mappedgenome}` -F "\t" 'BEGIN {OFS="\t"} $13!="NA" && ($13==payloadname) {print}' | cut -f1-12
done > ${TMPDIR}/${name}.m6a.payloads.bed
LC_COLLATE=C sort -k1,1 -k2,2n -k3,3 ${TMPDIR}/${name}.m6a.payloads.bed > ${sampleOutdir}/${name}.m6a.payloads.bed

#NB .bb file contains chromosomes from enhancercluster_* which can not be viewed in genome browser via CEGS trackhub
sort -k1,1 /gpfs/data/mauranolab/mauram01/DAFseq/sequences/enhancercluster/enhancercluster.chrom.sizes /gpfs/data/cegs/sequences/cegsvectors/cegsvectors.chrom.sizes > $TMPDIR/merged.chrom.sizes
bedToBigBed -tab -type=bed12 -allow1bpOverlap ${sampleOutdir}/${name}.m6a.payloads.bed $TMPDIR/merged.chrom.sizes ${sampleOutdir}/${name}.m6a.payloads.bb

ucscName="${name}"
#Remove "new" from the end of path so that we can reprocess data without affecting live data
projectdir=`pwd | perl -pe 's/^\/gpfs\/data\/mauranolab\/mauram01\///g;' | perl -pe 's/\/new$//g;'`
UCSCbase="bigDataUrl=https://cascade.isg.med.nyu.edu/~mauram01/analysis/scratch/${projectdir}/${sampleOutdir}"

echo
echo "track name=${ucscName}-M6A-PL description=\"${name} M6A\" visibility=squish itemRgb=On type=bigBed ${UCSCbase}/${name}.m6a.payloads.bb"


echo
echo "Restricting to PL assignments from matching custom reference only"
#Now create final ${sampleOutdir}/${name}.reads.payloads.assignments.txt after matching PL assignment to correct mapping above and any filters relating to secondary alignments etc.
cut -f1,4 ${sampleOutdir}/${name}.m6a.payloads.bed | sort -k2,2 |
awk -F "\t" 'BEGIN {OFS="\t"; print "alignment_name", "reference"} {print $2, $1}' > ${sampleOutdir}/${name}.reads.payloads.assignments.txt


echo -n -e "Number of alignments with pass-QC PL assignment\t${name}\t"
cat ${sampleOutdir}/${name}.reads.payloads.assignments.txt | tail +2 | wc -l

echo -n -e "Number of unique alignments still with multiple PL assignments\t${name}\t"
#No need to sort since reads.payloads.assignments.raw.txt.gz is sorted by read name
tail +2 ${sampleOutdir}/${name}.reads.payloads.assignments.txt | cut -f1 | uniq -c | awk '$1>1' | wc -l


echo
echo "Pass-QC payload assignments"
cat ${sampleOutdir}/${name}.reads.payloads.assignments.txt | tail +2 | cut -f2 | sort -g | uniq -c | sort -k1,1g


echo
echo "Read lengths per payload"
zcat ${sampleOutdir}/${name}.readlengths.txt.gz |
${src}/lookup.pl -d ${sampleOutdir}/${name}.reads.payloads.assignments.txt -k 1 -v 2 -l 1 -m -n payload |
awk -F "\t" 'BEGIN {OFS="\t"} $NF!="NA"' > ${TMPDIR}/readlengths.txt

    Rscript --quiet --no-save - "${sampleOutdir}/${name}.readlengths" << EOF
#TODO requires read() from analyzeInserts.R

args = commandArgs(trailingOnly=TRUE)
base <- args[1]

suppressPackageStartupMessages(library(ggplot2))

old <- theme_set(theme_classic(base_size=8)) #pdf
old <- theme_update(panel.border = element_blank(), strip.background = element_blank()) #remove facet panel border
old <- theme_update(axis.text.x=element_text(size=8), axis.text.y=element_text(size=8), legend.text=element_text(size=8))
old <- theme_update(plot.title=element_text(size=8))


data <- read("${TMPDIR}/readlengths.txt", header=T)

if(nrow(data)>0) {
    pdf(paste0(base, ".pdf"), width=10.5, height=7, useDingbats=FALSE)
    print(ggplot(data, aes(x=length/1000)) +
    #ggtitle(base) +
    geom_histogram(fill="#3480c3", col="black", ) +
    facet_wrap(~payload, scales="free_y", axes="all") + #, nrow=3
    xlim(0, 10) +
    ylab("Count") +
    xlab("Read length (kb)"))
    dev.off()
}
EOF


echo
echo "Done!"
date
