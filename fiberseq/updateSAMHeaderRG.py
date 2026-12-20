#!/bin/env python3
import pysam
import argparse
import sys
import re

version="1.0"


parser = argparse.ArgumentParser(prog = "updateSAMHeaderRG", description = "Updates RG entries in a SAM header", allow_abbrev=False)
parser.add_argument("raw_alignment", type = str, help = "Input raw alignment file (BAM)")
parser.add_argument("filtered_alignment", type = str, help = "Output filtered alignment file (uncompressed bam)")
parser.add_argument("--readgroup", type = str, help = "@RG string to update, keys and values separated by a single colon", required=True)
#parser.add_argument("--verbose", action='store_true', default=False, help = "Verbose mode")
parser.add_argument('--version', action='version', version='%(prog)s ' + version)

#argparse does not set an exit code upon this error
#https://stackoverflow.com/questions/5943249/python-argparse-and-controlling-overriding-the-exit-status-code
try:
    args = parser.parse_args()
except argparse.ArgumentError as exc:
    print(exc.message, '\n', exc.argument, file=sys.stderr)
    sys.exit(2)


print("[updateSAMHeaderRG.py] Parameters:", args, file=sys.stderr)


#Don't check for @SQ header in PacBio unmapped reads
unfiltered_reads = pysam.AlignmentFile(args.raw_alignment, "r", check_sq=False)
#unfiltered_reads = pysam.AlignmentFile("/gpfs/data/mauranolab/mauram01/fiberseq/r84190_20241108_181300/mESC_Parental_EcoGII~10U_37C_10min-BS27716A/mESC_Parental_EcoGII~10U_37C_10min-BS27716A.mm10.bam", "r")
newheader = unfiltered_reads.header.to_dict()


new_readgroup = re.sub("^@RG:", "", args.readgroup)
#new_readgroup = re.sub("^@RG:", "", "@RG:ID:r84190_20241108_181300BS27719A:LB:BS27719A:SM:BS27719:PL:PACBIO:CN:NYUMC_GTC:PM:Revio:DT:2024-11-08:BC:CGTACATGCTGAGTAT:PU:r84190_20241108_181300-CGTACATGCTGAGTAT")
new_readgroup = re.split(r'[:]', new_readgroup)
new_readgroup = dict(zip(new_readgroup[::2], new_readgroup[1::2]))
#We don't update the ID even if it was provided
if "ID" in new_readgroup:
    new_readgroup.pop("ID")
    
if 'RG' not in newheader:
    raise Exception("No @RG entries found in header")


#print("[updateSAMHeaderRG] starting: ", newheader, file=sys.stderr)

#Make the update
for key in new_readgroup:
    if key in newheader['RG'][0]:
        if newheader['RG'][0][key] == new_readgroup[key]:
            print("[updateSAMHeaderRG] Leaving", key, "as", newheader['RG'][0][key], sep=" ", file=sys.stderr)
        else:
            print("[updateSAMHeaderRG] Changing", key, "from", newheader['RG'][0][key], "to", new_readgroup[key], sep=" ", file=sys.stderr)
    else:
        print("[updateSAMHeaderRG] Adding", key, "=", new_readgroup[key], sep=" ", file=sys.stderr)
#    newheader['RG'][0][key] = new_readgroup[key]

for rg in newheader['RG']:
    rg.update(new_readgroup)


#Set PP tag to last @PG entry listed (should be bwa, but technically order is not specified), also makes no attempt to follow PG chain in case it is run on a merged bam file.
newheader['PG'].append({'ID':'updateSAMHeaderRG.py', 'PP':newheader['PG'][-1]['ID'], 'PN':'updateSAMHeaderRG.py', 'VN':version})
#CL is hard to pack in a valid line


#print("[updateSAMHeaderRG] final: ", newheader, file=sys.stderr)


try:
    filtered_reads = pysam.AlignmentFile(args.filtered_alignment, "wbu", header = newheader)
    
    allreads = unfiltered_reads.fetch(until_eof=True) #I believe .next would skip unmapped reads and isn't guaranteed to match file
    while(1):
        try:
            read = next(unfiltered_reads)
            ret = filtered_reads.write(read)
        except StopIteration:
            break
finally:
    unfiltered_reads.close()
    filtered_reads.close()

