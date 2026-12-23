#!/bin/bash
set -eu -o pipefail

#Limit thread usage by python processes using OPENBLAS (esp. scipy). Set here and will be inherited by spawned jobs
#https://stackoverflow.com/questions/51256738/multiple-instances-of-python-running-simultaneously-limited-to-35
export OPENBLAS_NUM_THREADS=1


#Load modules
module add fibertools/0.13.1
module load python/cpu/3.14.10
module load r/4.4.1
module load samtools/1.20
module load bedtools/2.30.0
module load ucscutils/398


###Hardcoded configuration options
#Common
qsubargs=""


analysisType=${1}
genomesToMap=${2}
samplePrefix=${3}
BS=${4}

shift 4
SampleReads=$@

mappingsrc="/gpfs/data/mauranolab/mapped/src"

processingCommand=`echo "${analysisType}" | awk -F "," '{print $1}'`
sampleType=`echo "${analysisType}" | awk -F "," '{print $2}'`

if [[ "${processingCommand}" != "mapAndCallM6A" ]] && [[ "${processingCommand}" != "map" ]] && [[ "${processingCommand}" != "aggregate" ]] && [[ "${processingCommand}" != "none" ]]; then
    echo "ERROR submit: unknown processing command ${processingCommand} in analysisType ${analysisType}"
    exit 1
fi

if [[ "${sampleType}" != "fiberseq" ]] && [[ "${sampleType}" != "ont_fiberseq" ]] && [[ "${sampleType}" != "dafseq" ]]; then
    echo "ERROR submit: unknown sample type ${sampleType} in analysisType ${analysisType}"
    exit 2
fi

if [[ "${processingCommand}" == "mapAndCallM6A" ]] && [[ "${sampleType}" != "fiberseq" ]]; then
    echo "ERROR: mapAndCallM6A handled only for fiberseq"
    exit 3
fi

if [[ "${processingCommand}" == "aggregate" ]] && ( [[ "${sampleType}" != "fiberseq" ]] && [[ "${sampleType}" != "ont_fiberseq" ]]  ); then
    echo "ERROR: aggregate handled only for fiberseq or ont_fiberseq"
    exit 4
fi


## TODO USE java -jar $PICARD_DIR/libs/picard.jar SplitSamByNumberOfReads to batch mapping

echo "Submitting jobs for ${samplePrefix} (${BS})"
echo "Pipeline: ${analysisType}"
echo "Genomes ${genomesToMap}"

sampleOutdir="${samplePrefix}-${BS}"
name=`basename ${sampleOutdir}`
mkdir -p "${sampleOutdir}"


#src="/gpfs/data/mauranolab/mauram01/fiberseq/src"
#Run the job from a local copy of the pipeline for archival and to prevent contention issues if the main tree is modified mid-job
srcbase=$( dirname "${BASH_SOURCE[0]}" )
src=`pwd`/${sampleOutdir}/.src
mkdir -p ${src}
#Avoid slowing things down by copying just the files in the base directory (i.e. not the trackhub directory)
#use cp -p to preserve timestamps
find ${srcbase} -maxdepth 1 -type f | xargs -I {} cp -p {} ${src}
#Gather components from other modules
#Only subdir we need is stergachislab
cp -rp ${srcbase}/stergachislab ${src}
cp -p ${mappingsrc}/flowcells/lims.py ${mappingsrc}/dnase/genomeinfo.sh ${mappingsrc}/dnase/getReadgroup.sh ${mappingsrc}/dnase/bamintersect/subsetBAM.py ${src}
cp -p /gpfs/home/mauram01/bin/lookup.pl ${src} #BUGBUG external dependency



if [[ "${sampleType}" == "dafseq" ]]; then
    #mapname="${name}."`echo ${genomesToMap} | perl -pe 's/(cegsvectors|enhancercluster)_//g;'`
    #Truncate the name to fit in the 255-char limit for the SLURM output log file
    #mapname=${mapname:0:200}
    #file names getting too long, we don't do multiple mapping runs usually anyway
    mapname="multi"
    
    analysisHold=""
    if [[ "${processingCommand}" == "map" ]]; then
        rm -f ${sampleOutdir}/sgeid.mapdafseq.${mapname}
        #Parallelize large mapping jobs
        maxGenomesPerJob=25
        IFS=',' read -r -a genomesToMapArray <<< "${genomesToMap}"
        for (( i=0; i<${#genomesToMapArray[@]}; i+=${maxGenomesPerJob} )); do
            genomebatch=( "${genomesToMapArray[@]:i:${maxGenomesPerJob}}" )
            curGenomesToMap=$(IFS=','; printf '%s' "${genomebatch[*]}")
            #Needed to be longer than 4h for some of the bigger runs
            qsub -S /bin/bash -cwd -V ${qsubargs} -terse -j y -pe threads 3 --time 5-0:00:00 --mem=36G -o "${sampleOutdir}" -N "mapdafseq.${name}.${mapname}" "${src}/map_dafseq.sh ${curGenomesToMap} ${analysisType} ${sampleOutdir} ${BS} ${src} ${SampleReads}" | perl -pe 's/[^\d].+$//g;' >> ${sampleOutdir}/sgeid.mapdafseq.${mapname}
        done
        analysisHold="-hold_jid `cat ${sampleOutdir}/sgeid.mapdafseq.${mapname} | perl -pe 's/\n/,/g;' | perl -pe 's/,+$//g;'`"
        #TODO pull analysis out of map_dafseq to run later? Hard given map iterates over many genomes.
    fi
    #Only other alternative is processingCommand=none
    
    #TODO hardcoded list of potential flank custom references, exactly zero or two must be present
    #comma-separated list of two flank custom references
    flankCustomReference=`echo "${genomesToMap}" | perl -pe 's/,/\n/g;' | awk '$0~/^(enhancercluster_EnhancerCluster_LP305_Sox2_6g_PCR19|enhancercluster_EnhancerCluster_LP305_Sox2_7g_PCR19|enhancercluster_EnhancerCluster_LP305_Sox2_6g|enhancercluster_EnhancerCluster_LP305_Sox2_7g|enhancercluster_EnhancerCluster_LP300_Igf2_1g|enhancercluster_EnhancerCluster_LP300_Igf2_4g|enhancercluster_EnhancerCluster_LP300_Hprt_3g|enhancercluster_EnhancerCluster_LP300_Hprt_4g|enhancercluster_EnhancerCluster_LP400_SLC4A1_1g|enhancercluster_EnhancerCluster_LP400_SLC4A1_2g|enhancercluster_EnhancerCluster_LP400_HBB_1g|enhancercluster_EnhancerCluster_LP400_HBB_2g)$/' | perl -pe 's/\n/,/g;' | perl -pe's/,$//g;'`
    if [ -z "${flankCustomReference}" ]; then
        #Explicitly populate this to avoid confusion with positional arguments
        flankCustomReference="none"
    fi
    #I had stopped including this, but seems not to cause harm:  | grep -v cegsvectors_LP305
    payloadGenomes=`echo "${genomesToMap}" | perl -pe 's/,/\n/g;' | awk '$0~/^(cegsvectors|enhancercluster)_/' | perl -pe 's/\n/,/g;' | perl -pe 's/,+$//g;'`
    if [[ "${flankCustomReference}" != "none" ]]; then
        for curFlankCustomReference in `echo ${flankCustomReference} | perl -pe 's/,/ /g;'`; do
            payloadGenomes=`echo ${payloadGenomes} | perl -pe 's/,/\n/g;' | grep -v "${curFlankCustomReference}" | perl -pe 's/\n/,/g;' | perl -pe 's/,+$//g;'`
        done
    fi
    if [ -n "${payloadGenomes}" ]; then
        qsub -S /bin/bash -cwd -V ${qsubargs} -terse -j y --time 4:00:00 --mem=10G -o "${sampleOutdir}" -N "assign_payloads.${name}.${mapname}" ${analysisHold} "${src}/assign_payloads.sh ${payloadGenomes} ${sampleOutdir} ${flankCustomReference} ${src}" | perl -pe 's/[^\d].+$//g;' > ${sampleOutdir}/sgeid.assign_payloads.${mapname}
    fi
elif [[ "${sampleType}" == "fiberseq" ]] || [[ "${sampleType}" == "ont_fiberseq" ]]; then
    for curGenome in `echo ${genomesToMap} | perl -pe 's/,/ /g;'`; do
        echo
        echo "Submitting jobs for ${curGenome}"
        
        analysisHold=""
        if [[ "${processingCommand}" =~ ^map ]] && [[ "${sampleType}" == "fiberseq" ]]; then
            #TODO what are the a100 vs gpu4/gpu8 queues? The latter have short queues limited to 12h
            #--gres=gpu:a100:1 --time 12:00:00
            #- a100 (up to 4 per node) (80Gb VRAM)
            #- v100 (up to 8 per node) (16Gb VRAM)
            
            #TODO time limit too short for mESC_Parental_EcoGII~ProNex-BS27274A (set to 3-0:00:00 days for GPU version)
            #gaves about 4x speedup in one case
            qsub -S /bin/bash -cwd -V ${qsubargs} -terse -j y -pe threads 6 --gres=gpu:a100:1 --time 3-0:00:00 --mem=20G -o "${sampleOutdir}" -N "map.${name}.${curGenome}" "${src}/map.sh ${curGenome} ${analysisType} ${sampleOutdir} ${BS} ${src} ${SampleReads}" | perl -pe 's/[^\d].+$//g;' > ${sampleOutdir}/sgeid.map.${curGenome}
            analysisHold="-hold_jid `cat ${sampleOutdir}/sgeid.map.${curGenome}`"
            #Since GPU use is enabled, put pbmm2 into separate job to reduce runtime and permit non-gpu nodes? Also would simplify integration with ont_fiberseq
            
        elif [[ "${processingCommand}" == "map" ]] && [[ "${sampleType}" == "ont_fiberseq" ]]; then
            qsub -S /bin/bash -cwd -V ${qsubargs} -terse -j y -pe threads 3 --time 4:00:00 --mem=24G -o "${sampleOutdir}" -N "map_ont.${name}.${curGenome}" "${src}/map_ont.sh ${curGenome} ${sampleOutdir} ${BS} ${src} ${SampleReads}" | perl -pe 's/[^\d].+$//g;' > ${sampleOutdir}/sgeid.map.${curGenome}
            analysisHold="-hold_jid `cat ${sampleOutdir}/sgeid.map.${curGenome}`"
            
        elif [[ "${processingCommand}" == "aggregate" ]]; then
            qsub -S /bin/bash -cwd -V ${qsubargs} -terse -j y -pe threads 6 --time 3-0:00:00 --mem-per-cpu 8G -o "${sampleOutdir}" -N "merge.${name}.${curGenome}" "${src}/merge.sh ${curGenome} ${sampleOutdir} ${BS} ${SampleReads}" | perl -pe 's/[^\d].+$//g;' > ${sampleOutdir}/sgeid.merge.${curGenome}
            analysisHold="-hold_jid `cat ${sampleOutdir}/sgeid.merge.${curGenome}`"
        fi
        #Only other alternative is processingCommand=none
        
        #TODO time limit too short for mESC_Parental_EcoGII~ProNex-BS27274A (set to 3-0:00:00 days)
        #tried 4G->6G for K562_Fiberseq_EpiCypher-SRR33658083
        #tried 6G->8G when enabling FIRE calls
        #ram851 reports this needs to be 96G for human 30x data
        qsub -S /bin/bash -cwd -V ${qsubargs} -terse -j y --time 3-0:00:00 --mem-per-cpu 8G -o ${sampleOutdir} -N "analysis.${name}.${curGenome}" ${analysisHold} "${src}/analysis.sh ${curGenome} ${analysisType} ${sampleOutdir} ${src}" | perl -pe 's/[^\d].+$//g;' > ${sampleOutdir}/sgeid.analysis.${curGenome}
        enrichmentHold="-hold_jid `cat ${sampleOutdir}/sgeid.analysis.${curGenome}`"
        
        #This has to be 20G for K562_Fiberseq_EpiCypher-SRR33658083
        qsub -S /bin/bash -cwd -V ${qsubargs} -terse -j y --time 12:00:00 --mem 10G -o ${sampleOutdir} -N "dhs-enrichment.${name}.${curGenome}" ${enrichmentHold} "${src}/dhs-enrichment.sh ${sampleOutdir} ${curGenome} ${src}"
    done
else
    echo "ERROR impossible!"
fi


echo
echo
