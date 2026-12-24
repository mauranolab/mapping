#!/bin/env python3

#Based on https://github.com/StergachisLab/DAF-seq-Manuscript/blob/main/Targeted/Duplicate_reads_ExtendedData_Fig5/Exact/01_duplicate_ID.py, initial adaption to fuzzy duplicate calling by Skylar Li

import pysam
import argparse
import sys
import os
import csv
import time

version="1.0"

"""
Identify PCR duplicates in DAF-seq alignments. Requires ST tag (CT or GA strand) and MD tags to be set. Alignments must contain ambiguous R/Y bases in their sequence.

Uses reference coordinates to compare, and skips supplementary/secondary/unmapped alignments so assumes alignments area good match to reference

1) Identify PCR duplicates based on the deamination status at each position (C|T: Y, G|A: R).
2) Group duplicate alignments by chromosome and position, then by deamination pattern similarity.
3) Output list of deduped ZMWs to subset BAM (one ZMW per duplicate group).
4) Output duplication stats by payload.
"""

# parse command line arguments
parser = argparse.ArgumentParser(prog="fuzzy_duplicate_ID", description = "DddA BAM preprocessing", epilog = "", allow_abbrev=False)
parser.add_argument("--name", required = False, default= '', help = "Prefix to output files")
parser.add_argument("--bam", required = True, help = "BAM file path relative to input directory. Must be coordinate-sorted and indexed. (default: merged BAM in input dir)")
parser.add_argument("--threshold", required = False, default=0.98, type=float, help = "Minimum similarity threshold for grouping deamination patterns [%(default)s]")
parser.add_argument("--max_comparisons", required = False, default=2000, type=int, help = "Max comparisons per read for large groups [%(default)s]")

parser.add_argument("--verbose", action='store_true', default=False, help = "Verbose mode")
parser.add_argument('--version', action='version', version='%(prog)s ' + version)

try:
    args = parser.parse_args()
except argparse.ArgumentError as exc:
    print(exc.message, '\n', exc.argument, file=sys.stderr)
    sys.exit(1)


verbose = args.verbose


print("[fuzzy_duplicate_ID.py] Parameters:", args, file=sys.stderr)

threshold = args.threshold 
max_comparisons = args.max_comparisons
bam_path = args.bam
name = args.name 


bam = pysam.AlignmentFile(bam_path, "rb")


def calculate_deamination_similarity(set1, set2, set1_len, set2_len, union_len):
    if set1_len == 0 or set2_len == 0:
        if set1_len == 0 and set2_len == 0:
            return 1.0
        else:
            return 0.0
    
    # Based on Jaccard similarity: intersection / union
    intersection_len = len(set1 & set2)
    return intersection_len / union_len


def find_similar_pattern(da_positions, eligible_positions, hash_dict_curstrand, threshold, max_comparisons, numDeaminatedBases, numRefBases):
    ''' Compare deamination pattern to existing patterns and return the key of the most similar pattern above the threshold, or None'''
    
    hash_dict_keys = hash_dict_curstrand.keys()
    
    # If there is an exact match, return it immediately
    if da_positions in hash_dict_keys:
        return da_positions
    
    da_positions_len = len(da_positions)
    best_similarity = threshold #Floor minimum similarity at threshold
    best_key = None
    numComparisonsMade = 0
    #TODO better names for key_da_positions and value
    for key_da_positions in hash_dict_keys:
        #TODO tried switching to iterating over hash_dict again to save this, but seemed to slow things down unexpectedly
        key_da_positions_len = len(key_da_positions)
        value = hash_dict_curstrand[key_da_positions]
        key_eligible_positions = value['eligible_positions']
        #Only compute similarity for keys whose lengths permit exceeding the current winner
        if min(da_positions_len, key_da_positions_len) / max(da_positions_len, key_da_positions_len) >= best_similarity:
            #Compute minimum number of mismatches based on counting deaminated/ref bases
            if 1-(abs(numDeaminatedBases - value['numDeaminatedBases']) + abs(numRefBases - value['numRefBases'])) / max(da_positions_len, key_da_positions_len) >= best_similarity:
                if numComparisonsMade >= max_comparisons:
                    break
                
                numComparisonsMade += 1
                #TODO passing union_length like this is a bit confusing
                similarity = calculate_deamination_similarity(da_positions, key_da_positions, da_positions_len, key_da_positions_len, len(eligible_positions | key_eligible_positions))
                
                if similarity >= best_similarity:
                    best_similarity = similarity
                    best_key = key_da_positions
    #    if verbose and len(hash_dict_keys) > 0:
    #        print("Proportion of comparisons made:", numComparisonsMade/len(hash_dict_keys))
    return best_key


def write_zmws(curChrom, curChromStart, strand, hash_dict_curstrand):
   for da_positions, value in hash_dict_curstrand.items():
        # write DeDuped ZMWs
        # the first ZMW in the group will be retained
        fw_zmws.write(f"{value['zmws'][0]}\n")
        
        # write groups of duplicates
        dups_writer.writerow([curChrom, curChromStart, value['count']-1, ';'.join(value['zmws']), ','.join(map(str, sorted(da_positions, key=abs))), ','.join(map(str, sorted(value['eligible_positions']))), strand, value['numRefBases'], value['numDeaminatedBases']])


# Record as we go to avoid storing all patterns into memory 
with open(f'{name}.DAF_DeDuplicated_zmws.txt','w') as fw_zmws, \
     open(f'{name}.DAF_DeDuplicated_stats.tsv','w') as fw_stats, \
     open(f'{name}.DAF_duplicate_reads.tsv','w') as fw_dups:
    
    stats_writer = csv.writer(fw_stats, delimiter="\t", lineterminator=os.linesep)
    stats_header = ['chrom', 'starts', 'alignments', 'processed_alignments', 'duplicate_alignments', 'percent_dup']
    stats_writer.writerow(stats_header)
    
    dups_writer = csv.writer(fw_dups, delimiter="\t", lineterminator=os.linesep)
    header = ['chrom', 'chromStart', 'duplicate_count', 'zmws', "da_positions", "eligible_positions", "strand", "numRefBases", "numDeaminatedBases"]
    dups_writer.writerow(header)
    
    processed_alignments_total = 0
    duplicate_alignments_total = 0
    start_time = time.time()
    
    # use order of ambiguous bases (Y/R), loop over each unique group
    # negative value for reference base, positive value for deamination
    for curChrom in bam.references:
        patterns_written_curChrom = 0
        processed_alignments_curChrom = 0
        duplicate_alignments_curChrom = 0
        alignments_curChrom = 0
        total_starts_curChrom = 0
        chrom_start_time = time.time()
        
        #hash_dict contains a dictionary keyed by strand; each entry points to another hash keyed by the da_positions of each read, and containing both count and a representative read name ('zmws')
        hash_dict = { 'CT':{}, 'GA':{} }
        curChromStart = None
        for read in bam.fetch(curChrom):
            if read.reference_start != curChromStart:
                #Flush reads from last group
                for strand in hash_dict:
                    write_zmws(curChrom, curChromStart, strand, hash_dict[strand])
                    patterns_written_curChrom += len(hash_dict[strand])
                    processed_alignments_curChrom += sum(v['count'] for v in hash_dict[strand].values())
                    duplicate_alignments_curChrom += sum(v['count'] - 1 for v in hash_dict[strand].values() if v['count'] > 1)
                
                hash_dict = { 'CT':{}, 'GA':{} }
                curChromStart = read.reference_start
                total_starts_curChrom += 1
            
            alignments_curChrom += 1
            if verbose and alignments_curChrom % 5000 == 0:
                elapsed = time.time() - chrom_start_time
                print(f"[fuzzy_duplicate_ID.py] {curChrom}:{curChromStart}: Processed {alignments_curChrom} alignments in {elapsed:.1f}s ({alignments_curChrom/elapsed:.0f} alignments/s), {len(hash_dict['CT']) + len(hash_dict['GA'])} unique")
            
            #Our bam files don't have any unmapped reads with RNAME/POS populated but check for unmapped just in case
            if not read.is_secondary and not read.is_supplementary and not read.is_unmapped:
                strand = read.get_tag('ST')
                if strand in ['CT', 'GA']:
                    processed_alignments_total += 1
                    
                    # (C --> T) or (G --> A)
                    if strand == 'CT':
                        eligible_ref = 'C'
                        deam_base = 'Y'
                    elif strand == 'GA':
                        eligible_ref = 'G'
                        deam_base = 'R'
                    
                    #For each read, will contain a list of all reference coordinate positions which are eligible for deamination, with a positive sign where a deamination event was observed, and a negative sign where the reference base was observed. eligible_positions will contain all those eligible for deamination
                    da_positions = set()
                    eligible_positions = set()
                    
                    numRefBases = 0
                    numDeaminatedBases = 0
                    for mcoord, refcoord, refbase in read.get_aligned_pairs(matches_only=False, with_seq=True):
                        #For inserts, deletions, either query or reference position may be None.
                        if mcoord != None and refcoord != None:
                            refbase = refbase.upper()
                            if refbase == eligible_ref:
                                eligible_positions.add(refcoord)
                                if read.seq[mcoord] == deam_base:
                                    da_positions.add(refcoord)
                                    numDeaminatedBases += 1
                                else:
                                    numRefBases += 1
                                    da_positions.add(-refcoord)
                    da_positions = frozenset(da_positions) #Now that we are done, switch to frozenset so it can be used as dict key
                    
                    similar_key = find_similar_pattern(da_positions, eligible_positions, hash_dict[strand], threshold, max_comparisons, numDeaminatedBases, numRefBases)
                    if similar_key is None:
                        #Make a new entry with da_positions as key
                        hash_dict[strand][da_positions] = {'count':1, 'zmws':[read.qname], 'eligible_positions':eligible_positions, 'numRefBases':numRefBases, 'numDeaminatedBases':numDeaminatedBases}
                    else:
                        hash_dict[strand][similar_key]['count'] += 1
                        hash_dict[strand][similar_key]['zmws'].append(read.qname)
                        #TODO could prioritize by read counts, mismatch, or indel count
                        #TODO refine consensus da_positions/eligible_positions
        
        #Should be safe to do without checking, if it has been recently flushed nothing will be written
        for strand in hash_dict:
            write_zmws(curChrom, curChromStart, strand, hash_dict[strand])
            patterns_written_curChrom += len(hash_dict[strand])
            processed_alignments_curChrom += sum(v['count'] for v in hash_dict[strand].values())
            duplicate_alignments_curChrom += sum(v['count'] - 1 for v in hash_dict[strand].values() if v['count'] > 1)
        
        # calculate stats
        duplicate_alignments_total += duplicate_alignments_curChrom
        percent_dup = (duplicate_alignments_curChrom/processed_alignments_curChrom)*100 if processed_alignments_curChrom > 0 else 0
        stats_writer.writerow([curChrom, total_starts_curChrom, alignments_curChrom, processed_alignments_curChrom, duplicate_alignments_curChrom, round(percent_dup, 2)])
        if verbose:
            print(f"[fuzzy_duplicate_ID.py] Finished {curChrom} ({total_starts_curChrom} chrom starts): {alignments_curChrom} alignments, {patterns_written_curChrom} ZMWs written, {percent_dup:.1f}% duplicates")


bam.close()

total_time = time.time() - start_time
if processed_alignments_total>0:
    print(f"[fuzzy_duplicate_ID.py] Total {duplicate_alignments_total} duplicates out of {processed_alignments_total} alignments, ({100*duplicate_alignments_total/processed_alignments_total:.1f}%)")
print(f"[fuzzy_duplicate_ID.py] Completed in {total_time:.1f}s ({processed_alignments_total/total_time:.0f} alignments/s)")
