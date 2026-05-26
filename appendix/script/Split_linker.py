# /research/groups/ma1grp/home/zyu/software/miniconda3/bin/python
#%%
from Bio import SeqIO
from Bio import Align
from Bio.Seq import Seq
import pandas as pd
import argparse

#%%
#=================================================================
#++++++++++++++++++++Step 0-1  parameter setting  ++++++++++++++++
#=================================================================
parser = argparse.ArgumentParser(description="Trim and process nanopore scRNA sequences.")
parser.add_argument("--linker_seq", type=str, default="ACTTGTAAGCTGTCTAT", help="Linker sequence")
parser.add_argument("--linker_cutoff", type=float, default=16, help="linker alignment score cutoff")
parser.add_argument("--input_fastq", type=str, default="/research/groups/ma1grp/home/zyu/work_2024/according_meeting/nanopore_scRNA_project_initial/1_pipline/1_TS/1_nanopore_data/PM241220/10X5TS_scRNAseq/no_sample_id/20241220_1533_MN47894_FBA86004_50c908a8/fastq_pass/FBA86004_pass_50c908a8_85f93bc0_0.fastq.gz", help="Input FASTQ file path")
parser.add_argument("--output_fastq", type=str, default="/research/groups/ma1grp/home/zyu/work_2024/according_meeting/nanopore_scRNA_project_initial/1_pipline/1_TS/2_trim_out_fastq/test.fastq", help="Output FASTQ file path")
args = parser.parse_args()


linker = args.linker_seq
linker_cutoff = args.linker_cutoff
input_fastq = args.input_fastq
output_fastq = args.output_fastq
rp_linker = Seq(linker).reverse_complement()
#%%
# import os
# os.chdir('/research/groups/ma1grp/home/zyu/work_2025/scRNA_7_scRNA/update_scRNA_nano_pipeline/develop_tools/split')
# input_fastq ="/research/groups/ma1grp/home/zyu/work_2025/scRNA_6_June/TS_pipeline/develop_python_script/split_script/linker_chunk_ar_head.fastq"
# # input_fastq="/research/groups/ma1grp/home/zyu/work_2025/scRNA_5_May/concatemer/develop_tool/fastq/chunk_aa_m1000.fastq"
# output_fastq="out.fastq"
# output_log="test.log"
# # linker ="GCAATATCAGCACCAACAGAAAACTTGCCTGTCGCTCTATCTTC"
# linker = "ACTTGTAAGCTGTCTAT"
# rp_linker = Seq(linker).reverse_complement()
# linker_cutoff = 12

print("=" * 20 + "Parameter setting" + "=" * 20)
print("The parameters are as follows:")
print("The input fastq file: " + input_fastq)
print("The output name: " + output_fastq)
print("linker_cutoff: " + str(linker_cutoff))
print("The linker Sequence: " + linker)
print("The reverse complement linker Sequence: " + str(rp_linker))
aligner = Align.PairwiseAligner()
aligner.mode = "local"
aligner.match_score = 1
aligner.mismatch_score = -1
aligner.open_gap_score = -0.8
aligner.extend_gap_score = -0.5
#%%
#=================================================================
#++++++++++++++++++++Step 1 Read the fastq file ++++++++++++++++++
#=================================================================
def open_file(fastq_path, mode):
    if fastq_path.endswith(('.fastq', '.fq')):
        reader = open(fastq_path, mode)
    elif fastq_path.endswith(('.fastq.gz', '.fq.gz')):
        import gzip
        reader = gzip.open(fastq_path, mode)
    return reader

def read_fastq(fastq_path,reads_data):
    rid=0
    with open_file(fastq_path,'rt') as f: 
        while True:
            id_seq = f.readline().rstrip()  # Read the header
            if not id_seq:  # If the header is empty, stop the loop (end of file)
                break               
            na_seq = f.readline().rstrip()  # Read the sequence
            f.readline().rstrip()  # Read the '+' separator
            qu_seq = f.readline().rstrip()  # Read the quality scores  
            # Append the record to the batch_data list
            rid += 1
            reads_data.append({'rid': rid,'id_seq': id_seq,'na_seq': na_seq,'qu_seq': qu_seq, 'org_seq': na_seq})  

reads_list=[]
read_fastq(input_fastq,reads_list) # all reads save reads_list
print("\nThe input fastq file: " + str(len(reads_list)) + " (num_reads)")
print("=" * 50)
#%%
#=================================================================
#++++++++++++++++++++Step 2 Split function +++++++++++++++++++++++
#=================================================================
#strand = "forward" or "reverse", short for "f" or "r"
def get_alignment_info(read_seq, adapter_seq, aligner):
    alignments = aligner.align(read_seq, adapter_seq)
    align_length = len(alignments)
    align_score = alignments[0].score if alignments else 0
    align_start = int(alignments[0].indices[0][0]) if alignments else 0
    align_end = int(alignments[0].indices[0][-1] + 1) if alignments else 0
    return alignments, align_length, align_score, align_start, align_end

def split_linker(reads_input, linker_seq, linker_cutoff,strand):
    split_list = []
    original_list = []
    split_read_num = 0
    for seq in reads_input:
        id_seq = seq['id_seq'].split('\t')[0]
        na_seq = seq['na_seq']
        qu_seq = seq['qu_seq']
        rid_num = seq['rid']
        org_seq = seq['org_seq']
        if len(na_seq) > 0:
            alignment_linker, align_length, score_alignment_linker, start_linker, end_linker = get_alignment_info(na_seq, linker_seq, aligner)
            if align_length > 0 and score_alignment_linker >= linker_cutoff:
                split_read_num += 1
                split1_na_seq = na_seq[0:start_linker]
                split1_qu_seq = qu_seq[0:start_linker]
                split2_na_seq = na_seq[end_linker:]
                split2_qu_seq = qu_seq[end_linker:]
                split_list.append({'rid': rid_num, 'id_seq': id_seq+"-"+strand+"1", 'na_seq': split1_na_seq, 'qu_seq': split1_qu_seq, 'org_seq': org_seq})
                split_list.append({'rid': rid_num, 'id_seq': id_seq+"-"+strand+"2", 'na_seq': split2_na_seq, 'qu_seq': split2_qu_seq, 'org_seq': org_seq})
            else:
                original_list.append({'rid': rid_num, 'id_seq': id_seq, 'na_seq': na_seq, 'qu_seq': qu_seq, 'org_seq': org_seq})
    return split_list, original_list, split_read_num

#%%
#=================================================================
#++++++++++++++++++++Step 3-1 Forward Split ++++++++++++++++++++++
#=================================================================
forward_reads_list = reads_list.copy()  # Create a copy of the original reads list for forward splitting
forward_split_round = 0
reads_after_Fsplit = []
print("\n" * 2)
print (">" * 5 + "Step 3-1 Split seq by Forward Linker" + "<" * 5)
print("The number of reads before forward split: " + str(len(forward_reads_list)))
while True:
    forward_split_round += 1
    split_list, original_list, split_read_num = split_linker(forward_reads_list, linker, linker_cutoff, "f")
    reads_after_Fsplit.extend(original_list)
    print("-" * 20)
    print("Forward split Round: " + str(forward_split_round)+ "...")
    print("Reads >= cut-off: " + str(split_read_num))
    print("The number of reads after forward split:"  + str(len(reads_after_Fsplit)))
    if split_read_num == 0:
        break
    forward_reads_list = split_list
#%%
#=================================================================
#++++++++++++++++++++Step 3-2 Reverse Split +++++++++++++++++++++
#=================================================================
reverse_reads_list = reads_after_Fsplit.copy()  # Create a copy of the forward split reads list for reverse splitting
reverse_split_round = 0
reads_after_Rsplit = []
print("\n" * 2)
print (">" * 5 + "Step 3-2 Split seq by Reverse Linker" + "<" * 5)
print("The number of reads before reverse split: " + str(len(reverse_reads_list)))
while True:
    reverse_split_round += 1
    split_list, original_list, split_read_num = split_linker(reverse_reads_list, rp_linker, linker_cutoff, "r")
    reads_after_Rsplit.extend(original_list)
    print("-" * 20)
    print("Reverse split Round: " + str(reverse_split_round)+ "...")
    print("Reads >= cut-off: " + str(split_read_num))
    print("The number of reads after reverse split:"  + str(len(reads_after_Rsplit)))
    if split_read_num == 0:
        break
    reverse_reads_list = split_list
#=================================================================
#++++++++++++++++++++Step 4 Save the filtered reads ++++++++++++++
#=================================================================
print("\n" * 2)
#Step 4 Save the fastq
print(">" * 20 + "Step 4 Save the filtered reads" + "<" * 20)
all_reads = len(reads_list)
filter_seq = reads_after_Rsplit
all_split_num =0
output_num = 0
with open_file(output_fastq, 'w') as f:
    for seq in filter_seq:
        all_split_num += 1
        id_seq = seq['id_seq']
        na_seq = seq['na_seq']
        qu_seq = seq['qu_seq']
        len_seq = len(na_seq)
        if len_seq >= 120:
            output_num += 1
            f.write(id_seq + '\n')
            f.write(na_seq + '\n')
            f.write('+\n')
            f.write(qu_seq + '\n')
print("The number of reads after splitting: " + str(all_split_num))
print("The number of reads after length-qc (cut-off = 120 bp): " + str(output_num))
print("The percentage of reads after length-qc: {:.2f}%".format(output_num/all_split_num*100))
print("--" * 20)
print('The percentage of input and output: {:.2f}%'.format((output_num)/all_reads*100))

# with open_file("check.fastq", 'w') as f:
#     for seq in filter_seq:
#         all_split_num += 1
#         id_seq = seq['id_seq']
#         na_seq = seq['na_seq']
#         qu_seq = seq['qu_seq']
#         len_seq = len(na_seq)
#         f.write(id_seq + '\n')
#         f.write(na_seq + '\n')
#         f.write('+\n')
#         f.write(qu_seq + '\n')

