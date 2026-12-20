#!/usr/bin/env python3

#Originally written by Andre Mauricio Ribeiro Dos Santos

import os
import sys
import argparse
import gzip

import numpy as np
import intervaltree as it
from collections import defaultdict


def main(targetfile:str, modfile:str, outfile:str) -> int:
    targetfile = sys.stdin if targetfile == "-" else open(targetfile, "r")
    targets = [ targetline.rstrip().split("\t")[:3] for targetline in targetfile ]
    
    outfile = sys.stdout if outfile == "-" else gzip.open(outfile, "wt")
    
    ## Header
    print("#chrom", "start", "end", "coverage", "m6aCount", "m6aProportion", sep="\t", file=outfile)
    
    #Read in M6A file
    modindex = defaultdict(it.IntervalTree)
    modvalue = []
    ci = 0 #corresponding index value for modvalue array  Not sure why he didn't just put the m6a values directly in intervaltree.
    
    bedfile = gzip.open(modfile, "rt")
    lastChrom = None
    while(1):
        line = next(bedfile, None)
        if line is None:
            break
        
        line = line.rstrip().split("\t")
        chrom = line[0]
        
        if lastChrom is not None and lastChrom!=chrom:
            print(chrom, file=sys.stderr)
            #Try to iterate over target file for this chromosome
            for target_chrom, target_start, target_end in targets:
                target_start = int(target_start)
                target_end = int(target_end)
                
                overlaps = modindex[target_chrom].overlap(target_start, target_end)
                ## Select only fully contained
                overlaps = [x for x in overlaps if x.begin <= target_start and x.end > target_end]
                
                if (len(overlaps) == 0):
                    continue
                
                m6a = 0
                for overlap in overlaps:
                    off_start = target_start - overlap.begin
                    off_end = target_end - overlap.begin
                    m6a += len([x for x in modvalue[overlap.data] if x >= off_start and x < off_end])
                    # m6a += np.sum(modvalue[overlap.data][off_start:off_end])
                
                print(target_chrom, target_start, target_end, len(overlaps), m6a, m6a/(target_end-target_start)/len(overlaps), sep="\t", file=outfile)
            #Reset data file before continuing
            modindex = defaultdict(it.IntervalTree)
            modvalue = []
            ci = 0
        
        #Continue reading M6A file line
        lastChrom = chrom
        start = int(line[1])
        end = int(line[2])
        
        ## Setup data
        data = line[11].split(",")
        data = [int(x) for x in data]
        # data = np.zeros((end-start,))
        # bsize = line[10].split(",")
        # bstart = line[11].split(",")
        # for i in range(len(bsize)):
        #     csize = int(bsize[i])
        #     cstart = int(bstart[i])
        #     data[cstart:cstart+csize] = 1
        modvalue.append(data)
        modindex[chrom].addi(start, end, ci)
        ci += 1
    
    bedfile.close()
    outfile.close()
    return(0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("targetfile", type=str, help="Restrict analysis to bed3 coordinates from this file")
    parser.add_argument("modfile", type=str, help="m6a.bed or m6a.bed.gz file from fibertools")
    parser.add_argument("--outfile", type=str, default="-", help="Output file in gz format")
    
    args = parser.parse_args()
    print(args, file=sys.stderr)
    ## Check files
    for file in [args.modfile]:
        if not os.path.exists(file):
            print(f"Unable to find file at: {file}", file=sys.stderr)
            exit(1)
            
    exit(main(args.targetfile, args.modfile, args.outfile))
