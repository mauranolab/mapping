#!/bin/bash
set -eu -o pipefail


## SETUP
mappedgenome=${1}
analysisType=${2}
sampleOutdir=${3}
src=${4}

#processingCommand=`echo "${analysisType}" | awk -F "," '{print $1}'`
sampleType=`echo "${analysisType}" | awk -F "," '{print $2}'`


###For bedToBigBed
#Sets ${chromsizes}, ${annotationgenome}
#BUGBUG ugly hack for DAF-seq naming, need to back up mappedgenome since genomeinfo will set
mappedgenomebak="${mappedgenome}"
source ${src}/genomeinfo.sh `basename ${mappedgenome} .nuc | xargs -I {} basename {} .dedup | xargs -I {} basename {} .corrected_realigned`
mappedgenome="${mappedgenomebak}"


#TMPDIR=tmp/${sampleOutdir}
#mkdir -p ${TMPDIR}
echo "Running on $HOSTNAME. Using ${TMPDIR} as tmp"

name=`basename $sampleOutdir`
echo "Running ${analysisType} analysis for sample ${name} against genome ${mappedgenome} (aka ${annotationgenome})"


## START-UP
echo "Fiber-seq QC Analysis - ${name}"
echo "Starting file: ${sampleOutdir}/${name}.${mappedgenome}.bam"
date
echo

echo "SAMtools statistics"
samtools flagstat ${sampleOutdir}/${name}.${mappedgenome}.bam


echo
echo "Fiber-tools validation"
#BUGBUG ft validate fails on some files, looks like enhancercluster_EnhancerCluster_LP305_loxlox with few reads
#Fiber-seq BAM file is invalid
#        - No nucleosome calls found, please check the nucleosome calling was performed correctly. Nucleosome calls can be added with `ft add-nucleosomes`
#
#Error: Fiber-seq BAM file is invalid

set +e
ft validate ${sampleOutdir}/${name}.${mappedgenome}.bam
set -e


echo
echo "Generate annotation table"
date

#not heavily multithreaded -- bottleneck is bgzip at 2-3x cpu
#unclear if separate samtools saves anything
samtools view -@ ${NSLOTS} -u ${sampleOutdir}/${name}.${mappedgenome}.bam |
ft extract -v --threads ${NSLOTS} --all - |
bgzip -@ ${NSLOTS} -l 9 > ${sampleOutdir}/${name}.${mappedgenome}.tsv.gz


echo
echo "extract annotations"
date

#Exclude unmapped, secondary, fail QC alignments
samtools view -@ ${NSLOTS} -u ${sampleOutdir}/${name}.${mappedgenome}.bam |
ft extract -F 772  --threads ${NSLOTS} \
    --cpg ${TMPDIR}/${name}.${mappedgenome}.cpg.bed \
    --msp ${TMPDIR}/${name}.${mappedgenome}.msp.bed \
    --m6a ${TMPDIR}/${name}.${mappedgenome}.m6a.bed \
    --nuc ${TMPDIR}/${name}.${mappedgenome}.nuc.bed


echo
for mod in cpg msp m6a nuc; do
    echo "make bb file for ${mod}"
    date
    
    if [[ "${sampleType}" == "dafseq" ]] && [[ "${mod}" == "m6a" ]]; then
        echo "Coloring DAF-seq M6A calls by strand"
        #Extract strand info from BAM file
        samtools view -F 2820 ${sampleOutdir}/${name}.${mappedgenome}.bam |
        awk -F "\t" 'BEGIN {OFS="\t"} { \
            for (i=12; i<=NF; i++) { \
                if ($i ~ /^ST:Z:/) { \
                    split($i, tag, ":"); \
                    print $1, tag[3]; \
                    next; \
                } \
            } \
        }' > ${TMPDIR}/${name}.${mappedgenome}.strand.txt
        
        cat ${TMPDIR}/${name}.${mappedgenome}.${mod}.bed |
        /gpfs/home/mauram01/bin/lookup.pl -d ${TMPDIR}/${name}.${mappedgenome}.strand.txt -k 1 -v 2 -l 4 -m |
        awk -F "\t" 'BEGIN {OFS="\t"} { \
            #blue / top \
            if($13=="CT") {$9="0,0,255"} \
            #red / bottom \
            else if($13=="GA") {$9="255,0,0"} \
            print}' |
        cut -f1-12 > ${TMPDIR}/${name}.${mappedgenome}.${mod}.bed.new
            
        mv ${TMPDIR}/${name}.${mappedgenome}.${mod}.bed.new ${TMPDIR}/${name}.${mappedgenome}.${mod}.bed
        
        #BUGBUG track lines printed below don't set itemRgb
    fi
    
    
    #I think sort-bed might have additional limits
    #BED row length exceeds capacity at line 99522 in tmp/mESC_Parental_EcoGII~30U_37C_10min-BS27714A/mESC_Parental_EcoGII~30U_37C_10min-BS27714A.mm10.m6a.bed.
    #Check that you have unix newlines (cat -A) or increase TOKENS_MAX_LENGTH in BEDOPS.Constants.hpp and recompile BEDOPS.
    #starch gives error on some samples
    #ERROR: Remainder of BED input after id field is too long (must be less than 32767 characters long)
    #So just use unix sort, -k3,3 is attempt to make more compatible with bedops order (but ignores successive columns in case of tie)
    LC_COLLATE=C sort -k1,1 -k2,2n -k3,3 ${TMPDIR}/${name}.${mappedgenome}.${mod}.bed | tee ${TMPDIR}/${name}.${mappedgenome}.${mod}.sorted.bed | bgzip -@ ${NSLOTS} -l 9  - > ${sampleOutdir}/${name}.${mappedgenome}.${mod}.bed.gz
    
    bedToBigBed -tab -type=bed12 -allow1bpOverlap ${TMPDIR}/${name}.${mappedgenome}.${mod}.sorted.bed ${chromsizes} ${sampleOutdir}/${name}.${mappedgenome}.${mod}.bb
done


echo
echo "extract fire"
date
##Needs a bit >6G memory, which was limit for Fiber-seq
samtools view -@ ${NSLOTS} -u ${sampleOutdir}/${name}.${mappedgenome}.bam |
ft fire -v --threads ${NSLOTS} --extract - ${TMPDIR}/${name}.${mappedgenome}.fire.bed

echo "extract fire"
date
mod="fire"

sort-bed ${TMPDIR}/${name}.${mappedgenome}.fire.bed | tee ${TMPDIR}/${name}.${mappedgenome}.${mod}.sorted.bed | bgzip -@ ${NSLOTS} -l 9  - > ${sampleOutdir}/${name}.${mappedgenome}.${mod}.bed.gz

#Ignore last two fields
bedToBigBed \
    -type=bed9+2 \
    ${TMPDIR}/${name}.${mappedgenome}.${mod}.sorted.bed \
    ${chromsizes} \
    ${sampleOutdir}/${name}.${mappedgenome}.${mod}.bb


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
if [[ "${sampleType}" == "dafseq" ]]; then
    UCSCbase="itemRgb=On ${UCSCbase}"
fi


echo
echo "track name=${ucscName}-M6A description=\"${name} M6A\" visibility=pack type=bigBed ${UCSCbase}/${name}.${mappedgenome}.m6a.bb"


if [[ "${sampleType}" == "dafseq" ]]; then
    echo
    maxrows=1000
    echo "Subsampling M6A to <= ${maxrows} rows"
    shuf -n ${maxrows} ${TMPDIR}/${name}.${mappedgenome}.m6a.bed | LC_COLLATE=C sort -k1,1 -k2,2n -k3,3 > ${TMPDIR}/${name}.${mappedgenome}.m6a.sorted.subsampled.bed
    bedToBigBed -tab -type=bed12 -allow1bpOverlap ${TMPDIR}/${name}.${mappedgenome}.m6a.sorted.subsampled.bed ${chromsizes} ${sampleOutdir}/${name}.${mappedgenome}.m6a.subsampled.bb
    numM6A=`cat ${TMPDIR}/${name}.${mappedgenome}.m6a.bed | wc -l`
    echo "track name=${ucscName}-M6A-subsampled description=\"${name} M6A subsampled from ${numM6A} to <=${maxrows} reads\" visibility=pack type=bigBed ${UCSCbase}/${name}.${mappedgenome}.m6a.subsampled.bb"
fi


echo
echo "Methylation Summary"
date
zcat ${sampleOutdir}/${name}.${mappedgenome}.tsv.gz |
awk -F "\t" -v OFS="\t" \
    -v name="$name" \
    -v lenHistoFile="${TMPDIR}/${name}.${mappedgenome}.hist.length.txt" \
    -v propHistoFile="${TMPDIR}/${name}.${mappedgenome}.hist.propM6a.txt" \
    -v propHisto2File="${TMPDIR}/${name}.${mappedgenome}.hist.propM6aLength.txt" \
    'BEGIN { n=0; unmapped=0; lengthcc=0; propm6a=0; }
    NR > 1 {
        n += 1;
        if ($1 == ".") {
            unmapped += 1
        } else {
            lengthcc = lengthcc + $10;          ## Sum fiber_length
            propm6a = propm6a + ($15 / $14);    ## Sum (total_m6a_bp / total_AT_bp)
            
            #Bin lengths by rounding to nearest 100 bp
            lenHisto[int($10/100)]++;
            propHisto[sprintf("%.3f", ($15 / $14))]++;
            propHisto2[sprintf("%.3f", ($15 / $10))]++;
        }
    } END {
        mapped = n - unmapped;
        #TODO last two labels are AvgMappedLength and AvgMappedPropM6A?
        print "Sample", "n", "mapped", "unmapped", "lengthcc / mapped", "propm6a / mapped";
        if(mapped==0) {
            print name, n, mapped, unmapped, "NA"", "NA"";
        } else {
            print name, n, mapped, unmapped, lengthcc / mapped, propm6a / mapped;
            
            for (len in lenHisto) { print len*100, lenHisto[len] > lenHistoFile }
            for (prop in propHisto) { print prop, propHisto[prop] > propHistoFile }
            for (prop in propHisto2) { print prop, propHisto2[prop] > propHisto2File }
        }
    }' > ${sampleOutdir}/${name}.${mappedgenome}.summary.txt


for base in ${name}.${mappedgenome}.hist.length.txt ${name}.${mappedgenome}.hist.propM6a.txt ${name}.${mappedgenome}.hist.propM6aLength.txt; do
    #Perhaps we should make the file anyway so it always exists even if empty?
    if [ -s "${TMPDIR}/${base}" ]; then
        sort -k1,1n ${TMPDIR}/${base} | awk -F "\t" -v sum=`cat ${TMPDIR}/${base} | awk -F "\t" 'BEGIN {OFS="\t"; sum=0} {sum+=$2} END {print sum}'` 'BEGIN {OFS="\t"} {$3=$2/sum; print}' > ${sampleOutdir}/${base}
    fi
done


echo
echo "Plots"
date

#TODO CpG

for base in ${sampleOutdir}/${name}.${mappedgenome}.hist.length ${sampleOutdir}/${name}.${mappedgenome}.hist.propM6a ${sampleOutdir}/${name}.${mappedgenome}.hist.propM6aLength; do
    if [ -s "${base}" ]; then
        echo "Plotting ${base}..."
        Rscript --quiet --no-save - "${base}" << EOF
    #Requires read() from analyzeInserts.R
    
    args = commandArgs(trailingOnly=TRUE)
    base <- args[1]
    
    suppressPackageStartupMessages(library(ggplot2))
    
    #old <- theme_set(theme_classic(base_size=8)) #pdf
    old <- theme_set(theme_classic(base_size=10)) #png
    old <- theme_update(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) 
    old <- theme_update(panel.border = element_blank(), strip.background = element_blank()) #remove facet panel border
    
    #Try to work around "unable to start device PNG" on cluster
    options(bitmapType="cairo") 
    
    data <- read(paste0(base, ".txt"))
    colnames(data) <- c("prop", "n")
    
    png(file=paste0(base, ".png"), width=700, height=700)
    ggplot(data, aes(x=prop, y=n)) +
    geom_line() +
    #BUGBUG .hist.length.png broken since it is on scale of len*100
    scale_x_continuous(breaks=c(seq.int(0,1,0.05)), limits=c(0, 1)) +
    xlab("m6a") +
    ylab("n")
    dev.off()
EOF
    fi
done


echo
echo "Done!"
date
