#!/bin/bash
set -eu -o pipefail

module load bedops

sample=${1}
mappedgenome=${2}
src=${3}



case "${mappedgenome}" in
"hg38"|"hg38_noalt")
    mappable="/gpfs/data/isg/annotation/bed/hg38/mappability/hg38.K36.mappable_only.starch"
    hotspot="/gpfs/data/isg/encode/dnase/mapped/K562-DS52908/hotspots/K562-DS52908.hg38_noalt-final/K562-DS52908.hg38_noalt.fdr0.01.pks.starch"
    ;;
"mm10")
    mappable="/gpfs/data/isg/annotation/bed/mm10/mappability/mm10.K36.mappable_only.starch"
    #hotspot="/gpfs/data/isg/encode/mouseencode/mapped/ES_CJ7-DS13320/hotspots/ES_CJ7-DS13320.mm10-final/ES_CJ7-DS13320.mm10.fdr0.01.hot.starch"
    hotspot="/gpfs/data/isg/encode/mouseencode/mapped/ES_CJ7-DS13320/hotspots/ES_CJ7-DS13320.mm10-final/ES_CJ7-DS13320.mm10.fdr0.01.pks.starch"
    ;;
*)
    echo "Unrecognized mappedgenome ${mappedgenome}"
    exit 1
    ;;
esac

m6ABed="${sample}/${sample}.${mappedgenome}.m6a.bed.gz"


echo
echo "Annotating hotspots [${hotspot}]"
unstarch ${hotspot} | cut -f1-3 | python3 ${src}/mod-proportion.py - ${m6ABed} --outfile ${sample}/${sample}.${mappedgenome}.hotspot.m6a.bed.gz


echo
echo "Annotating random sites [${mappable}]"
bedops -d ${mappable} ${hotspot} | bedops -w 150 - | awk '$3-$2 >= 150' | shuf -n 20000 | bedops -n -1 - ${hotspot} | python3 ${src}/mod-proportion.py - ${m6ABed} --outfile ${sample}/${sample}.${mappedgenome}.random.m6a.bed.gz


echo
echo "Done!"
date
