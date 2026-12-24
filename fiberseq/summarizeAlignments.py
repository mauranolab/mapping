#!/usr/bin/env python3


#chatgpt prompt
#Write a python script using pysam that summarizes all alignments in a BAM file in a table. Table columns should include the following and a shortened name present in the header line:
#1) alignment/read name
#2) reference sequence of alignment
#3) MAPQ
#4) the total aligned length
#5) the total length of soft clipping included in the CIGAR string. 
#6) the proportion of the alignment comprised of insertions or deletions.
#7) the proportion of aligned read length comprised of mismatches from the CIGAR string. Tthe mapper has been configured to emit = and X operations to distinguish mismatches from matches.
#Provide an example invocation of the script.

#second to add --bed
#I have a script to produce alignment statistics from a BAM file. Making as few changes as possible, permit loading a .bed file to restrict the computation of these statistics only to regions overlapping regions in that bed file. Note that the regions in the bed file may cover only a portion of a read, and only that portion should be considered. You can assume each region in the bed file does not overlap another.


import sys
import argparse
import pysam

version="1.0"


def main():
    parser = argparse.ArgumentParser(prog = "summarizeAlignments.py", description="Outputs a summary table of alignments including aligned_length, fraction_query, fraction_ref, indel_proportion, mismatch_proportion. It also outputs a composite score reflecting fraction_ref (proportion of reference covered), indel_proportion (proportion of aligned sequence that is indels), mismatch_proportion (proportion of aligned sequence that is mismatches).", allow_abbrev=False)
    parser.add_argument("bam", help="Input BAM file. CIGAR string must include =/X operations, not M")
    parser.add_argument("--bed", help=" to restrict computation of statistics to regions in BED file. Must not contain any regions that overlap another.")
    parser.add_argument("--flag", action = "store", type = int, default = 2820, help = "Exclude alignments with these flags [%(default)s]")
    parser.add_argument("--max_indel_proportion", action = "store", type = float, default = 0.05, help = "Exclude alignments where indels comprise more than this fraction [%(default)s]")
    parser.add_argument("--max_mismatch_proportion", action = "store", type = float, default = 0.02, help = "Exclude alignments where mismatches comprise more than this fraction [%(default)s]")
    parser.add_argument("--min_MAPQ", action = "store", type = int, default = 1, help = "Exclude alignments where whose MAPQ is below this [%(default)s]") #could raise to -q 60 without losing much but I think it would cost the loxlox mappings since they are too short to score high
    parser.add_argument("--min_fraction_ref", action = "store", type = float, default = 0.9, help = "Reads must have at least this many reference bp in their alignment [%(default)s]")
    parser.add_argument("--min_overall_score", action = "store", type = float, default = 0.95, help = "Reads must have at least this composite score [%(default)s]")
    parser.add_argument('--version', action='version', version='%(prog)s ' + version)
    
    #argparse does not set an exit code upon this error
    #https://stackoverflow.com/questions/5943249/python-argparse-and-controlling-overriding-the-exit-status-code
    try:
        args = parser.parse_args()
    except argparse.ArgumentError as exc:
        print(exc.message, '\n', exc.argument, file=sys.stderr)
        sys.exit(2)
    
    print("[summarizeAlignments.py] Parameters:", args, file=sys.stderr)
    
    # BED uses 0-based, half-open intervals.
    bed_regions = {} #Dictionary mapping chrom to array of chromStart, chromEnd
    if args.bed:
        with open(args.bed) as bed:
            for line in bed:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                chrom, chromStart, chromEnd = fields[:3]
                bed_regions.setdefault(chrom, []).append((int(chromStart), int(chromEnd)))
    
    with pysam.AlignmentFile(args.bam, "rb") as bam:
        # Map each reference name to its LN value from the BAM @SQ header.
        reference_lengths = dict(zip(bam.references, bam.lengths))
        
        #BUGBUG suppressed so output can be easily sorted and combined
        #print("alignment_name", "reference", "aligned_length", "query_length", "fraction_ref", "indel_proportion", "mismatch_proportion", "overall_score", sep="\t")
        
        for read in bam.fetch(until_eof=True):
            if read.flag & args.flag or read.is_unmapped or read.mapping_quality < args.min_MAPQ:
                continue
            
            aligned_length = 0
            soft_clip_length = 0
            indel_length = 0
            mismatch_length = 0
            
            #Tracks reference and query positions as we parse the CIGAR string
            ref_pos = read.reference_start
            query_pos = 0
            query_seq = read.query_sequence
            
            for cigar_op, cigar_length in read.cigartuples or []:
                if cigar_op == 0:
                    raise Exception("ERROR: Impossible")
                
                # Operations that consume reference sequence.
                consumes_ref = cigar_op in (0, 2, 3, 7, 8)  # M, D, N, =, X
                
                # Operations that consume query sequence.
                consumes_query = cigar_op in (0, 1, 4, 7, 8)  # M, I, S, =, X
                
                #TODO obscure logic in if
                if not args.bed:
                    overlap = cigar_length
                elif consumes_ref:
                    # CIGAR reference span is [ref_pos, ref_pos + cigar_length).
                    overlap = 0
                    for bed_start, bed_end in bed_regions.get(read.reference_name, []):
                        overlap += max(0, min(ref_pos + cigar_length, bed_end) - max(ref_pos, bed_start))
                else:
                    # Insertions/soft clips have no reference span.
                    # An insertion belongs to the reference position at which it occurs
                    # soft clips are not part of the alignment statistics.
                    overlap = cigar_length if any(
                        bed_start <= ref_pos < bed_end
                        for bed_start, bed_end in bed_regions.get(read.reference_name, [])
                    ) else 0
                
                if cigar_op == 1:       # I
                    indel_length += overlap
                elif cigar_op == 2:     # D
                    indel_length += overlap
                elif cigar_op == 4:     # S
                    soft_clip_length += cigar_length
                elif cigar_op == 7:     # =
                    aligned_length += overlap
                elif cigar_op == 8:     # X
                    aligned_length += overlap
                    if query_seq:
                        for i in range(cigar_length):
                            q_pos = query_pos + i
                            r_pos = ref_pos + i
                            #Avoid calling mismatches at potential deamination sites (which are denoted by ambiguity codes in the query sequence)
                            if query_seq[q_pos] in {"A", "C", "G", "T", "a", "c", "g", "t"} and (
                                not args.bed
                                or any(bed_start <= r_pos < bed_end for bed_start, bed_end in bed_regions.get(read.reference_name, []))
                            ):
                                mismatch_length += 1
                
                if consumes_ref:
                    ref_pos += cigar_length
                if consumes_query:
                    query_pos += cigar_length
            
            # "Proportion of the alignment comprised of insertions or deletions"
            # Here the denominator is aligned reference/query span:
            # matches + mismatches + indels.
            alignment_span = aligned_length + indel_length
            indel_proportion = (indel_length / alignment_span if alignment_span else 0.0)
            
            # Mismatches are relative to aligned read length, i.e. = + X + I.
            # Deletions consume reference bases but not read bases.
            aligned_read_length = aligned_length
            # Since aligned_length above includes only = and X, add insertions.
            aligned_read_length += sum(
                length for op, length in (read.cigartuples or [])
                if op == 1 and not args.bed
            )
            
            if args.bed:
                # For BED-restricted statistics, only insertions occurring at a BED-covered reference position contribute.
                ref_pos = read.reference_start
                for cigar_op, cigar_length in read.cigartuples or []:
                    if cigar_op == 1:
                        if any(
                            bed_start <= ref_pos < bed_end
                            for bed_start, bed_end in bed_regions.get(read.reference_name, [])
                        ):
                            aligned_read_length += cigar_length
                    elif cigar_op in (0, 2, 3, 7, 8):
                        ref_pos += cigar_length
            
            mismatch_proportion = mismatch_length / aligned_read_length if aligned_read_length else 0.0
            
            if args.bed:
                # Fraction of the selected reference regions covered by
                # aligned matching/mismatching bases.
                selected_reference_length = sum(
                    end - start
                    for start, end in bed_regions.get(read.reference_name, [])
                )
                fraction_ref = (
                    aligned_length / selected_reference_length
                    if selected_reference_length else 0.0
                )
            else:
                fraction_ref = aligned_length / reference_lengths[read.reference_name]
            
            #fraction_query = aligned_length/read.query_length
            
            overall_score = 0.4*fraction_ref + 0.3*(1-indel_proportion) + 0.3*(1-mismatch_proportion)
            
            if indel_proportion < args.max_indel_proportion and mismatch_proportion < args.max_mismatch_proportion and fraction_ref > args.min_fraction_ref and overall_score>args.min_overall_score:
                #Didn't include read.mapping_quality in score, as not informative
                #read.query_length seems to check out as the same as aligned_length+soft_clip_length
                print(read.query_name, read.reference_name, aligned_length, read.query_length, round(fraction_ref, 5), round(indel_proportion, 5), round(mismatch_proportion, 5), round(overall_score, 5), sep="\t")


if __name__ == "__main__":
    main()
