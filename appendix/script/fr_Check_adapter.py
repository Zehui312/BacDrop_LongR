#%%
from Bio import Align
from Bio.Seq import Seq
import pandas as pd
import argparse
#%%
#=================================================================
#++++++++++++++++++++Step 0-1 Setting the parameters ++++++++++++
#=================================================================
parser = argparse.ArgumentParser(description="Check and mark adapters in FASTQ reads.")

parser.add_argument('--SMRT_seq', type=str, default="CTCTGCGTTGATACCACTGCTT", help='SMRT adapter sequence')
parser.add_argument('--PR2_seq', type=str, default="GCAATATCAGCACCAACAGAAA", help='PR2 adapter sequence')
parser.add_argument('--FWD_seq', type=str, default="ACTTGCCTGTCGCTCTATCTTC", help='FWD adapter sequence')
parser.add_argument('--Read1_seq', type=str, default="CTACACGACGCTCTTCCGATCT", help='Read1 adapter sequence')
parser.add_argument('--linker_seq', type=str, default="GCAATATCAGCACCAACAGAAAACTTGCCTGTCGCTCTATCTTC", help='Linker sequence')
parser.add_argument('--cb1_path', type=str, default="/research/groups/ma1grp/home/zyu/work_2024/according_meeting/my_ln/common_reference/samples.txt", help='Path to CB1 reference file')
parser.add_argument('--TS_seq', type=str, default="TTTCTTATATGGG", help='TS adapter sequence')
parser.add_argument('--FWD_cutoff', type=int, default=18, help='FWD adapter cutoff')
parser.add_argument('--Read1_cutoff', type=int, default=18, help='Read1 adapter cutoff')
parser.add_argument('--TS_cutoff', type=int, default=10, help='TS adapter cutoff')
parser.add_argument('--SMRT_cutoff', type=int, default=18, help='SMRT adapter cutoff')
parser.add_argument('--PR2_cutoff', type=int, default=18, help='PR2 adapter cutoff')
parser.add_argument('--cb1_cutoff', type=int, default=10, help='CB1 adapter cutoff')
parser.add_argument('--linker_cutoff', type=int, default=30, help='Linker cutoff')
parser.add_argument('--input_fastq', type=str, default="TS_1000.fastq", help='Input FASTQ file')

args = parser.parse_args()

SMRT_seq = args.SMRT_seq
PR2_seq = args.PR2_seq
FWD_seq = args.FWD_seq
Read1_seq = args.Read1_seq
cb1_path = args.cb1_path
TS_seq = args.TS_seq
linker_seq = args.linker_seq
linker_cutoff = args.linker_cutoff
FWD_cutoff = args.FWD_cutoff
Read1_cutoff = args.Read1_cutoff
TS_cutoff = args.TS_cutoff
SMRT_cutoff = args.SMRT_cutoff
PR2_cutoff = args.PR2_cutoff
cb1_cutoff = args.cb1_cutoff
input_fastq = args.input_fastq

#%%
# import os
# os.chdir('/research/groups/ma1grp/home/zyu/work_2025/scRNA_7_scRNA/update_scRNA_nano_pipeline/develop_tools/check_adapter')
# SMRT_seq = "CTCTGCGTTGATACCACTGCTT"
# PR2_seq = "GCAATATCAGCACCAACAGAAA"
# FWD_seq = "ACTTGCCTGTCGCTCTATCTTC"
# Read1_seq = "CTACACGACGCTCTTCCGATCT"
# linker_seq = "GCAATATCAGCACCAACAGAAAACTTGCCTGTCGCTCTATCTTC"
# cb1_path = "/research/groups/ma1grp/home/zyu/work_2024/according_meeting/my_ln/common_reference/samples.txt"
# TS_seq = "TTTCTTATATGGG"
# FWD_cutoff = 18
# Read1_cutoff = 18
# TS_cutoff = 10
# SMRT_cutoff = 18
# PR2_cutoff = 18
# linker_cutoff = 30
# cb1_cutoff = 10
# input_fastq = "/research/groups/ma1grp/home/zyu/work_2025/scRNA_7_scRNA/update_scRNA_nano_pipeline/develop_tools/check_adapter/test.fastq"

#%%
output_name = input_fastq.rsplit('.', 1)[0]
print("=" * 20 + "Step 0-1 Setting the parameters" + "=" * 20)
print("The SMRT adapter sequence: " + SMRT_seq)
print("The PR2 adapter sequence: " + PR2_seq)
print("The FWD adapter sequence: " + FWD_seq)
print("The Read1 adapter sequence: " + Read1_seq)
print("The TS adapter sequence: " + TS_seq)
print("The Linker sequence: " + linker_seq)
print("The FWD adapter cutoff: " + str(FWD_cutoff))
print("The Read1 adapter cutoff: " + str(Read1_cutoff))
print("The TS adapter cutoff: " + str(TS_cutoff))
print("The SMRT adapter cutoff: " + str(SMRT_cutoff))
print("The PR2 adapter cutoff: " + str(PR2_cutoff))
print("The CB1 adapter cutoff: " + str(cb1_cutoff))
print("The Linker cutoff: " + str(linker_cutoff))
print("The input FASTQ file: " + input_fastq)
print("The CB1 reference file: " + cb1_path)
print("The output file prefix: " + output_name)
aligner = Align.PairwiseAligner()
aligner.mode = "local"
aligner.match_score = 1
aligner.mismatch_score = -1
aligner.open_gap_score = -0.8
aligner.extend_gap_score = -0.5
#%%
#=================================================================
#++++++++++++++++++++Step 0-1 Setting Custom Function ++++++++++++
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
            reads_data.append({'rid': rid,'id_seq': id_seq,'na_seq': na_seq,'qu_seq': qu_seq})
def get_alignment_info(read_seq, adapter_seq, aligner):
    alignments = aligner.align(read_seq, adapter_seq)
    align_length = len(alignments)
    align_score = alignments[0].score if alignments else 0
    align_start = int(alignments[0].indices[0][0]) if alignments else 0
    align_end = int(alignments[0].indices[0][-1] + 1) if alignments else 0
    return alignments, align_length, align_score, align_start, align_end


def mark_adapter(input_seq, adapter_seq, adapter_cutoff, mark_sign, mark_adapter_name):
    mark_seq = input_seq
    seq_alignment_adapter, seq_length, seq_score, seq_start, seq_end = get_alignment_info(input_seq, adapter_seq, aligner)
    if seq_alignment_adapter:
        if seq_score >= adapter_cutoff:
            # Mark the matched region with the symbol
            mark_len = int((seq_end - seq_start)/2) - 2
            mark_seq = mark_seq[:seq_start] + mark_sign * mark_len + mark_adapter_name + "-" + str(seq_score) + mark_sign * mark_len + mark_seq[seq_end:]
            # Try matching again to see if another adapter region exists
            mark_alignment_adapter, mark_align_length, mark_seq_score, mark_seq_start, mark_seq_end = get_alignment_info(mark_seq, adapter_seq, aligner)

            if mark_alignment_adapter and mark_seq_score >= adapter_cutoff:
                return mark_adapter(mark_seq, adapter_seq, adapter_cutoff, mark_sign, mark_adapter_name)
            else:
                return mark_seq, seq_score, seq_start, seq_end
        else:
            return input_seq, seq_score, -1, -1
    else:
        return input_seq, 0, -1, -1

def mark_cb1_matches(input_seq, cb1_list, cb1_cutoff,mark_sign):
    cb1_alignment_all = pd.DataFrame()
    for cb1_list_seq in cb1_list:
        alignments, align_length, align_score, align_start, align_end = get_alignment_info(input_seq, cb1_list_seq, aligner)
        if align_length >= 1:

            if align_score >= cb1_cutoff:
                alignment_table = pd.DataFrame({
                    'seq': [cb1_list_seq],
                    'score': [align_score],
                    'star': [align_start],
                    'end': [align_end]
                })
                cb1_alignment_all = pd.concat([alignment_table, cb1_alignment_all], axis=0)
    mark_seq = input_seq
    if len(cb1_alignment_all) >= 1:
        for i in range(len(cb1_alignment_all)):
            star = int(cb1_alignment_all.iloc[i]['star'])
            end = int(cb1_alignment_all.iloc[i]['end'])
            mark_len = int((end - star)/2) - 1
            mark_seq = mark_seq[:star] + mark_len * "#" + mark_sign +mark_len * "#"+ mark_seq[end:]
    return mark_seq, cb1_alignment_all
reads_list=[]
read_fastq(input_fastq,reads_list) # all reads save reads_list
print("\nThe input fastq file: " + str(len(reads_list)) + " (num_reads)")
print("=" * 60)

#%%
#=================================================================
#++++++++++++++++++++Step 1 Mark adapter ++++++++++++++++++++++++   
#=================================================================
input_reads_list = reads_list
# input_reads_list = reads_list[:200]
check_sequences_pos = []
check_sequences_neg = []
check_sequences = []
pos_count = 0
neg_count = 0
cb1_df = pd.read_csv(cb1_path,sep="\t",header=None)
cb1_list = cb1_df[1].apply(lambda x: str(Seq(x).reverse_complement()))
rc_cb1_list = cb1_df[1]
rc_SMRT_seq = str(Seq(SMRT_seq).reverse_complement())
rc_PR2_seq = str(Seq(PR2_seq).reverse_complement())
rc_FWD_seq = str(Seq(FWD_seq).reverse_complement())
rc_Read1_seq = str(Seq(Read1_seq).reverse_complement())
rc_Ts_seq = str(Seq(TS_seq).reverse_complement())
rc_linker_seq = str(Seq(linker_seq).reverse_complement())



#+++++++++++++++++++++++Step 1-1 alignment the sequences +++++++++++++++++++++
for sequence in input_reads_list:
    rid = sequence['rid']
    # print("The rid: " + str(rid)) 
    id_seq = sequence['id_seq'].split()[0]
    na_seq = sequence['na_seq']
    org_na_seq = na_seq
    mark_seq = sequence['na_seq']
    
    mark_seq , pos_smrt_score, pos_smrt_start, pos_smrt_end = mark_adapter(na_seq, SMRT_seq, SMRT_cutoff, '%', "SMRT")
    mark_seq , neg_smrt_score, neg_smrt_start, neg_smrt_end = mark_adapter(mark_seq, rc_SMRT_seq, SMRT_cutoff, '%', "rcSMRT")
    mark_seq , pos_pr2_score, pos_pr2_start, pos_pr2_end = mark_adapter(mark_seq, PR2_seq, PR2_cutoff, '$', "PR2")
    mark_seq , neg_pr2_score, neg_pr2_start, neg_pr2_end = mark_adapter(mark_seq, rc_PR2_seq, PR2_cutoff, '$', "rcPR2")
    mark_seq , pos_fwd_score, pos_fwd_start, pos_fwd_end = mark_adapter(mark_seq, FWD_seq, FWD_cutoff, '&', "FWD")
    mark_seq , neg_fwd_score, neg_fwd_start, neg_fwd_end = mark_adapter(mark_seq, rc_FWD_seq, FWD_cutoff, '&', "rcFWD")
    mark_seq , pos_read1_score, pos_read1_start, pos_read1_end = mark_adapter(mark_seq, Read1_seq, Read1_cutoff, '*', "Read1")
    mark_seq , neg_read1_score, neg_read1_start, neg_read1_end = mark_adapter(mark_seq, rc_Read1_seq, Read1_cutoff, '*', "rcRead1")
    mark_seq , pos_linker_score, pos_linker_start, pos_linker_end = mark_adapter(mark_seq, linker_seq, linker_cutoff, '=', "Linker")
    mark_seq , neg_linker_score, neg_linker_start, neg_linker_end = mark_adapter(mark_seq, rc_linker_seq, linker_cutoff, '=', "rcLinker")
    mark_seq , pos_ts_score, pos_ts_start, pos_ts_end = mark_adapter(mark_seq, TS_seq, TS_cutoff, '@', "TS")
    mark_seq , neg_ts_score, neg_ts_start, neg_ts_end = mark_adapter(mark_seq, rc_Ts_seq, TS_cutoff, '@', "rcTS")
    mark_seq, cb1_alignment_all = mark_cb1_matches(mark_seq, cb1_list, cb1_cutoff, "CB1")
    mark_seq, rc_cb1_alignment_all = mark_cb1_matches(mark_seq, rc_cb1_list, cb1_cutoff, "rcCB1")

#+++++++++++++++++++++++Step 1-2 Count the sequences +++++++++++++++++++++

    count_pos_smrt = mark_seq.count('%SMRT-')
    count_pos_fwd = mark_seq.count('&FWD-')
    count_pos_read1 = mark_seq.count('*Read1-')
    count_pos_ts = mark_seq.count('@TS-')
    count_pos_pr2 = mark_seq.count('$PR2-')
    count_pos_cb1 = mark_seq.count('#CB1-')
    count_pos_linker = mark_seq.count('=Linker-')
    count_neg_smrt = mark_seq.count('%rcSMRT-')
    count_neg_fwd = mark_seq.count('&rcFWD-')
    count_neg_read1 = mark_seq.count('*rcRead1-')
    count_neg_ts = mark_seq.count('@rcTS-')
    count_neg_pr2 = mark_seq.count('$rcPR2-')
    count_neg_cb1 = mark_seq.count('#rcCB1-')
    count_neg_linker = mark_seq.count('=rcLinker-')
    check_sequences.append({'rid': rid,'id_seq': id_seq,'org_na_seq': org_na_seq, 'mark_na_seq': mark_seq,'p_fWD': count_pos_fwd, 'p_Read1': count_pos_read1, 'p_TS': count_pos_ts, 'p_SMRT': count_pos_smrt, 'p_PR2': count_pos_pr2, 'p_linker': count_pos_linker, 'n_fWD': count_neg_fwd, 'n_Read1': count_neg_read1, 'n_Ts': count_neg_ts, 'n_CB1': count_neg_cb1, 'n_SMRT': count_neg_smrt, 'n_PR2': count_neg_pr2, 'n_linker': count_neg_linker})
#%%
#=================================================================
#++++++++++++++++++++Step 2 Save the result ++++++++++++++++++++++
#=================================================================
df = pd.DataFrame(check_sequences)
df.to_csv(output_name + "_adapter_check.csv", index=False)

print("=" * 20 + "Stat the linker" + "=" * 20)
total_linker = df[(df['p_linker'] > 0) | (df['n_linker'] > 0)]
print("The number of reads with linker sequences: " + str(len(total_linker)))
print("The percentage of reads with linker sequences: " + str(len(total_linker) / len(df) * 100) + "%")
total_linker.to_csv(output_name + "_linker.csv", index=False)
print("\n" + "-" * 20)
fr_linker = df[df["mark_na_seq"].str.contains(r"\$&|&\$|&%|%&", regex=True)]
print("The number of reads with Forward and Reverse: " + str(len(fr_linker)))
print("The percentage of reads with Forward and Reverse: " + str(round(len(fr_linker) / len(df) * 100,2 )) + "%")
fr_linker.to_csv(output_name + "_fr_linker.csv", index=False)

print("\n" + "-" * 20)
more_than_2_ts = df[(df['p_TS'] >= 2) | (df['n_Ts'] >= 2)]
more_than_2_ts_read1_smrt = more_than_2_ts[(more_than_2_ts['p_Read1'] >= 1) | (more_than_2_ts['n_Read1'] >= 1) | (more_than_2_ts['p_SMRT'] >= 1) | (more_than_2_ts['n_SMRT'] >= 1)]
print("The number of reads with TS >= 2 and Read1 or SMRT: " + str(len(more_than_2_ts_read1_smrt)))
print("The percentage of reads with TS >= 2 and Read1 or SMRT: " + str(round(len(more_than_2_ts_read1_smrt) / len(df) * 100, 2)) + "%")

#%%

more_than_2_fwd = df[(df['p_fWD'] >= 2) | (df['n_fWD'] >= 2)]
more_than_2_read1 = df[(df['p_Read1'] >= 2) | (df['n_Read1'] >= 2)]
more_than_2_ts = df[(df['p_TS'] >= 2) | (df['n_Ts'] >= 2)]
more_than_2_smrt = df[(df['p_SMRT'] >= 2) | (df['n_SMRT'] >= 2)]
more_than_2_pr2 = df[(df['p_PR2'] >= 2) | (df['n_PR2'] >= 2)]
more_than_1_linker = df[(df['p_linker'] >= 1) | (df['n_linker'] >= 1)]

#Reads with Linker means that the read has at least one linker sequence.
#Reads with FWD + REV means that the read has at least one FWD|PR2 or FWD|SRMT sequence.
stat_df = pd.DataFrame([
    ['Reads with FWD >= 2', len(more_than_2_fwd), round(len(more_than_2_fwd) / len(df) * 100, 2)],
    ['Reads with Read1 >= 2', len(more_than_2_read1), round(len(more_than_2_read1) / len(df) * 100, 2)],
    ['Reads with TS >= 2', len(more_than_2_ts), round(len(more_than_2_ts) / len(df) * 100, 2)],
    ['Reads with SMRT >= 2', len(more_than_2_smrt), round(len(more_than_2_smrt) / len(df) * 100, 2)],
    ['Reads with PR2 >= 2', len(more_than_2_pr2), round(len(more_than_2_pr2) / len(df) * 100, 2)],
    ['Reads with Linker >= 1', len(more_than_1_linker), round(len(more_than_1_linker) / len(df) * 100, 2)],
    ['Reads with FWD + REV', len(fr_linker), round(len(fr_linker) / len(df) * 100, 2)],
    ['Total Reads', len(df), 100.0]
], columns=['Description', 'Count', 'Percentage'])

stat_df.to_csv(output_name + "_stat.csv", index=False)