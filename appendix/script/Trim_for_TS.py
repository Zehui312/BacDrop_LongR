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
parser.add_argument("--SMRT", type=str, default="CTCTGCGTTGATACCACTGCTT", help="SMART sequence")
parser.add_argument("--TS", type=str, default="TTTCTTATATGGG", help="TS sequence")
parser.add_argument("--READ1", type=str, default="CTACACGACGCTCTTCCGATCT", help="READ1 sequence")
parser.add_argument("--SMRT_cutoff", type=float, default=16, help="SMART alignment score cutoff")
parser.add_argument("--TS_cutoff", type=float, default=8, help="TS alignment score cutoff")
parser.add_argument("--READ1_cutoff", type=float, default=16, help="READ1 alignment score cutoff")
parser.add_argument("--cb1_cutoff", type=float, default=10, help="CB1 alignment score cutoff")
parser.add_argument("--cDNAlength", type=int, default=30, help="Minimum cDNA length")
parser.add_argument("--cb1_path", type=str, default="/research/groups/ma1grp/home/zyu/work_2024/according_meeting/my_ln/common_reference/samples.txt", help="Path to CB1 reference file")
parser.add_argument("--input_fastq", type=str, default="/research/groups/ma1grp/home/zyu/work_2024/according_meeting/nanopore_scRNA_project_initial/1_pipline/1_TS/1_nanopore_data/PM241220/10X5TS_scRNAseq/no_sample_id/20241220_1533_MN47894_FBA86004_50c908a8/fastq_pass/FBA86004_pass_50c908a8_85f93bc0_0.fastq.gz", help="Input FASTQ file path")
parser.add_argument("--output_fastq", type=str, default="/research/groups/ma1grp/home/zyu/work_2024/according_meeting/nanopore_scRNA_project_initial/1_pipline/1_TS/2_trim_out_fastq/test.fastq", help="Output FASTQ file path")

args = parser.parse_args()

SMRT = args.SMRT
TS = args.TS
READ1 = args.READ1
SMRT_cutoff = args.SMRT_cutoff
TS_cutoff = args.TS_cutoff
READ1_cutoff = args.READ1_cutoff
cb1_cutoff = args.cb1_cutoff
cDNAlength = args.cDNAlength
cb1_path = args.cb1_path
input_fastq = args.input_fastq
output_fastq = args.output_fastq

#%%
# import os
# os.chdir('/research/groups/ma1grp/home/zyu/work_2025/scRNA_7_scRNA/update_scRNA_nano_pipeline/develop_tools/trim')
# SMRT ="CTCTGCGTTGATACCACTGCTT"
# TS = "TTTCTTATATGGG"
# READ1 = "CTACACGACGCTCTTCCGATCT"
# SMRT_cutoff = 16
# TS_cutoff = 8
# READ1_cutoff = 16
# cb1_cutoff = 9
# cDNAlength = 30
# cb1_path = "/research/groups/ma1grp/home/zyu/work_2024/according_meeting/my_ln/common_reference/samples.txt"
# input_fastq = "/research/groups/ma1grp/home/zyu/work_2025/scRNA_7_scRNA/update_scRNA_nano_pipeline/develop_tools/trim/chunk_ab.fastq.fq"
# output_fastq = "trim.fq"

print("=" * 20 + "Step 0-1 parameter setting" + "=" * 20)
print("The parameters are as follows:")
print(f"\nSMART sequence: {SMRT}")
print(f"TS sequence: {TS}")
print(f"READ1 sequence: {READ1}")
print(f"\nSMART alignment score cutoff: {SMRT_cutoff}")
print(f"TS alignment score cutoff: {TS_cutoff}")
print(f"READ1 alignment score cutoff: {READ1_cutoff}")
print(f"CB1 alignment score cutoff: {cb1_cutoff}")
print(f"Minimum cDNA length: {cDNAlength}")
print(f"\ncb1_path: {cb1_path}")
print(f"Input FASTQ file path: {input_fastq}")
print(f"Output FASTQ file path: {output_fastq}")
aligner = Align.PairwiseAligner()
aligner.mode = "local"
aligner.match_score = 1
aligner.mismatch_score = -1
aligner.open_gap_score = -0.8
aligner.extend_gap_score = -0.5
#%%
#=================================================================
#++++++++++++++++++++Step 0-2 Setting Custom Function ++++++++++++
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

def save_reads_data(output_fastq,reads_data):
    with open(output_fastq, 'w') as f:
        for reads in reads_data:
            id_seq = reads['id_seq']
            na_seq = reads['cb1_na_seq'] + reads['cb2_na_seq'] + reads['umi_na_seq'] + reads['cDNA_na_seq']
            qu_seq = reads['cb1_qu_seq'] + reads['cb2_qu_seq'] + reads['umi_qu_seq'] + reads['cDNA_qu_seq']
            f.write(id_seq + "\n")
            f.write(na_seq + "\n")
            f.write("+\n")
            f.write(qu_seq + "\n")
def save_reads_data_head(output_fastq,reads_data):
    with open(output_fastq, 'w') as f:
        for reads in reads_data:
            id_seq = reads['id_seq'] + '-' + reads['cb1_na_seq']
            na_seq = reads['cb2_na_seq'] + reads['umi_na_seq'] + reads['cDNA_na_seq']
            qu_seq = reads['cb2_qu_seq'] + reads['umi_qu_seq'] + reads['cDNA_qu_seq']
            f.write(id_seq + "\n")
            f.write(na_seq + "\n")
            f.write("+\n")
            f.write(qu_seq + "\n")
def save_to_txt(output_txt, reads_data):
    with open(output_txt, 'w') as f:
        for reads in reads_data:
            f.write(f"rid: {reads['rid']}\n")
            f.write(f"id_seq: {reads['id_seq']}\n")
            f.write(f"org_seq: {reads['org_seq']}\n")
            f.write(f"rc_org_seq: {reads['rc_org_seq']}\n")
            f.write(f"cb1_na_seq: {reads['cb1_na_seq']}\n")
            f.write(f"cb2_na_seq: {reads['cb2_na_seq']}\n")
            f.write(f"cb2_qu_seq: {reads['cb2_qu_seq']}\n")
            f.write(f"umi_na_seq: {reads['umi_na_seq']}\n")
            f.write(f"umi_qu_seq: {reads['umi_qu_seq']}\n")
            f.write(f"cDNA_na_seq: {reads['cDNA_na_seq']}\n")
            f.write(f"cDNA_qu_seq: {reads['cDNA_qu_seq']}\n")
            f.write(f"smrt_score: {reads['smrt_score']}\n")
            f.write(f"ts_score: {reads['ts_score']}\n")
            f.write(f"read1_score: {reads['read1_score']}\n")
            f.write(f"cb1_align: {reads['cb1_align']}\n")
            f.write(f"best_hit_cb1_seq: {reads['best_hit_cb1_seq']}\n")
            f.write(f"rc: {reads['rc']}\n")
            f.write("\n")

reads_list=[]
read_fastq(input_fastq,reads_list) # all reads save reads_list
print("\nThe input fastq file: " + str(len(reads_list)) + " (num_reads)")
#%%
#=================================================================
#++++++++++++++++++++Step 1 Trim SMART +++++++++++++++++++++++++++
#=================================================================
#Step 1.1 match SMART
trim_pr2_seq = []
match_smart_count = 0
input_reads_list = reads_list

# test_reads_list = reads_list[0:100]
# input_reads_list = test_reads_list

for sequence in input_reads_list:
    id_seq = sequence['id_seq'].split('\t')[0]
    org_seq = sequence['na_seq']
    na_seq = sequence['na_seq']
    qu_seq = sequence['qu_seq']
    rid_num = sequence['rid']
    rc = False
    alignment_smart, align_length, score, start, end = get_alignment_info(na_seq, SMRT, aligner)
    if align_length > 0 and score > SMRT_cutoff:
        match_smart_count += 1
        trim_pr2_na_seq = na_seq[0:start]
        trim_pr2_qu_seq = qu_seq[0:start]
        trim_pr2_seq.append({'rid': rid_num, 'id_seq': id_seq + "-pos",'na_seq': trim_pr2_na_seq, 'qu_seq': trim_pr2_qu_seq,'smrt_score':score,'org_seq':org_seq,'rc':rc})
    
    seq_na_seq = Seq(na_seq)
    rc_na_seq = str(seq_na_seq.reverse_complement())
    rc_qu_seq = qu_seq[::-1]
    rc = True
    rc_alignment_smart, align_length, rc_score, rc_star, rc_end = get_alignment_info(rc_na_seq, SMRT, aligner)
    if align_length > 0  and rc_score > SMRT_cutoff:
        match_smart_count += 1
        trim_pr2_na_seq = rc_na_seq[0:rc_star]
        trim_pr2_qu_seq = rc_qu_seq[0:rc_star]
        trim_pr2_seq.append({'rid': rid_num, 'id_seq': id_seq + "-neg",'na_seq': trim_pr2_na_seq, 'qu_seq': trim_pr2_qu_seq,'smrt_score':rc_score,'org_seq':org_seq,'rc':rc})

print("\n")
print("=" * 20 + "Step 1 Trim SMART PR2" + "=" * 20)
print("Input reads: " + str(len(input_reads_list)))
print(f"Match smart: {match_smart_count}")
print('The percentage of reads with SMART: {:.2f}%'.format(match_smart_count/len(input_reads_list)*100))

#%%
#=================================================================
#++++++++++++++++++++Step 2 Trim TS and READ1 ++++++++++++++++++++
#=================================================================
trim_TS_READ1_seq = []
match_TS_count = 0
match_READ1_count = 0
match_cb2_umi_len_count = 0

for sequence in trim_pr2_seq:
    id_seq = sequence['id_seq']
    org_seq = sequence['org_seq']
    na_seq = sequence['na_seq']
    qu_seq = sequence['qu_seq']
    rid_num = sequence['rid']
    smrt_score = sequence['smrt_score']
    rc = sequence['rc']
    if len(na_seq) != 0 and len(qu_seq) != 0:
        alignment_TS, align_length_TS, ts_score, ts_start, ts_end = get_alignment_info(na_seq, TS, aligner)
        alignment_READ1, align_length_READ1, read1_score, read1_start, read1_end = get_alignment_info(na_seq, READ1, aligner)
        if align_length_TS > 0 and align_length_READ1 > 0:
            loc_dif = abs(ts_start - read1_end -28)
            if ts_score > TS_cutoff and loc_dif < 3:     
                match_TS_count += 1
                if read1_score > READ1_cutoff:
                    match_READ1_count += 1
                    cb2_na_seq = na_seq[read1_end:read1_end+16]
                    cb2_qu_seq = qu_seq[read1_end:read1_end+16]
                    umi_na_seq = na_seq[ts_start-12:ts_start]
                    umi_qu_seq = qu_seq[ts_start-12:ts_start]
                    cDNA_cb1_na_seq = na_seq[ts_end:]
                    cDNA_cb1_qu_seq = qu_seq[ts_end:] 
                    if len(cb2_na_seq) == 16 and len(umi_na_seq) == 12:
                        trim_TS_READ1_seq.append({'rid': rid_num, 'id_seq': id_seq,'org_seq':org_seq,'cb2_na_seq': cb2_na_seq,'cb2_qu_seq': cb2_qu_seq,'umi_na_seq': umi_na_seq,'umi_qu_seq': umi_qu_seq,'cDNA_cb1_na_seq': cDNA_cb1_na_seq,'cDNA_cb1_qu_seq': cDNA_cb1_qu_seq,'smrt_score':smrt_score,'ts_score':ts_score,'read1_score':read1_score,'rc':rc,'TS_start_end': str(ts_start) + "_" + str(ts_end),'READ1_start_end': str(read1_start) + "_" + str(read1_end),'CB2_start_end': str(read1_end) + "_" + str(read1_end+16),'UMI_start_end': str(ts_start-12) + "_" + str(ts_start),'cDNA_cb1_start_end': str(ts_end) + "_" + str(len(na_seq))})
                    
print("\n")           
print("=" * 20 + "Step 2 Trim TS and READ1" + "=" * 20)
print("Input reads: " + str(len(trim_pr2_seq)))
print(f"\nStep 2-1 Match TS: {match_TS_count}")
print(f"The percentage of reads with TS: {match_TS_count/len(trim_pr2_seq)*100:.2f}%")
print(f"\nStep 2-2 Match READ1: {match_READ1_count}")
print(f'The percentage of reads with READ1: {match_READ1_count/match_TS_count*100:.2f}%')

print('\nThe percentage of reads with TS, READ1 and CB2_UMI length: {:.2f}%'.format(match_READ1_count/len(trim_pr2_seq)*100))        
#%%
#=================================================================
#++++++++++++++++++++Step 3 Correction the CB1 +++++++++++++++++++
#=================================================================
cb1_df = pd.read_csv(cb1_path,sep="\t",header=None)
cb1_list = cb1_df[1].apply(lambda x: str(Seq(x).reverse_complement()))
cb1_rp_info = pd.DataFrame({'id': cb1_df[0].str.replace("_","-"), 'cb1_list_seq': cb1_list}) ##add
correction_cb1_seq =[]
match_cb1_count = 0
cDNA_len_qualify_1 = 0
cDNA_len_qualify_2 = 0
location_qualify = 0
stat_max_score = pd.DataFrame()
location_info = pd.DataFrame()
score_info = pd.DataFrame()

for sequence in trim_TS_READ1_seq: 
    if len(sequence['cDNA_cb1_na_seq']) > cDNAlength + 13:
        cDNA_len_qualify_1 += 1
        cDNA_cb1_na_seq = sequence['cDNA_cb1_na_seq']
        cDNA_cb1_qu_seq = sequence['cDNA_cb1_qu_seq']
        cb2_na_seq = sequence['cb2_na_seq']
        cb2_qu_seq = sequence['cb2_qu_seq']
        umi_na_seq = sequence['umi_na_seq']
        umi_qu_seq = sequence['umi_qu_seq']
        id_seq = sequence['id_seq']
        rid_num = sequence['rid']
        rc = sequence['rc']
        org_seq = sequence['org_seq']
        rc_org_seq = str(Seq(org_seq).reverse_complement())
        smrt_score = sequence['smrt_score']
        ts_score = sequence['ts_score']
        read1_score = sequence['read1_score']
        smrt_score = sequence['smrt_score']
        ts_score = sequence['ts_score']
        read1_score = sequence['read1_score']
        READ1_start_end = sequence['READ1_start_end']
        CB2_start_end = sequence['CB2_start_end']
        UMI_start_end = sequence['UMI_start_end']
        TS_start_end = sequence['TS_start_end']
        cDNA_cb1_start_end = sequence['cDNA_cb1_start_end']
        cb1_alignment_all = pd.DataFrame()
        for cb1_list_seq in cb1_list:
            alignment, align_length, score, start, end = get_alignment_info(cDNA_cb1_na_seq, cb1_list_seq, aligner)
            if align_length > 0 :
                alignment_table = pd.DataFrame({'cb1_list_seq': cb1_list_seq, 'score': score, 'start': start, 'end': end},index=[0])
                cb1_alignment_all =pd.concat([alignment_table,cb1_alignment_all],axis=0)
        max_score = cb1_alignment_all[cb1_alignment_all['score'] == cb1_alignment_all['score'].max()].reset_index(drop=True)
        max_score_start = max_score['start'].max()
        max_score_end = max_score['end'].max()
        if max_score['score'].max() >= cb1_cutoff and len(umi_na_seq) == 12:
            match_cb1_count += 1
            cDNA_na_seq = cDNA_cb1_na_seq[:max_score_start]
            cDNA_qu_seq = cDNA_cb1_qu_seq[:max_score_start]
            if len(cDNA_na_seq) >= cDNAlength:
                cDNA_len_qualify_2 += 1
                cb1_na_seq = max_score[max_score['start']==max_score_start].iloc[0]['cb1_list_seq']
                cb1_qu_seq = cDNA_cb1_qu_seq[len(cDNA_cb1_qu_seq)-13:len(cDNA_cb1_qu_seq)]
                cb1_id = cb1_rp_info[cb1_rp_info['cb1_list_seq'] == cb1_na_seq].iloc[0]['id'] ##add
                org_cb1_na_seq = cDNA_cb1_na_seq[max_score_start:max_score_end] 
                cb1_start_end = str(int(cDNA_cb1_start_end.split("_")[0]) + max_score_start) + "_" + str(int(cDNA_cb1_start_end.split("_")[0]) + max_score_end)
                cDNA_start_end = cDNA_cb1_start_end.split("_")[0] + "_" + str(int(cDNA_cb1_start_end.split("_")[0]) + max_score_start)
    
                if abs(max_score_end - len(cDNA_cb1_na_seq)) <= 3:
                    
                    location_qualify += 1
                    correction_cb1_seq.append({'rid': rid_num, 'id_seq': id_seq+'-'+cb1_id,'org_seq':org_seq,'rc_org_seq':rc_org_seq,'org_cb1_na_seq':org_cb1_na_seq,'cb1_na_seq':cb1_na_seq,'cb1_qu_seq':cb1_qu_seq,'cb2_na_seq': cb2_na_seq,'cb2_qu_seq': cb2_qu_seq,'umi_na_seq': umi_na_seq,'umi_qu_seq': umi_qu_seq,'cDNA_na_seq': cDNA_na_seq,'cDNA_qu_seq': cDNA_qu_seq,'smrt_score':smrt_score,'ts_score':ts_score,'read1_score':read1_score,'cb1_align':max_score,'best_hit_cb1_seq':max_score['score'].max(),'rc':rc})
                    location_info = pd.concat([location_info, pd.DataFrame({'id_seq': [id_seq],'READ1': [READ1_start_end],'CB2': [CB2_start_end],'UMI': [UMI_start_end],'TS': [TS_start_end],'cDNA':[cDNA_start_end],'cb1': [cb1_start_end],'cDNA_CB1':[cDNA_cb1_start_end]})], ignore_index=True)
                    # score_info = pd.concat([score_info, pd.DataFrame({'id_seq': [id_seq],'cb1_list_seq': [max_score['cb1_list_seq'].values[0]],'score': [max_score['score'].values[0]],'star': [max_score['star'].values[0]],'end': [max_score['end'].values[0]]})], ignore_index=True)
print("\n")
print("\n")
print("=" * 20 + "Step 3 Correction the CB1" + "=" * 20)
print("Input reads: " + str(len(trim_TS_READ1_seq)))
print(f"\nStep 3-1 Match CB1_cDNA length > {cDNAlength} + 13 (CB1): {cDNA_len_qualify_1}")
print('The percentage of reads with qualified cDNA length: {:.2f}%'.format(cDNA_len_qualify_1/len(trim_TS_READ1_seq)*100))

print(f"\nStep 3-2 Match CB1: {match_cb1_count}")
print('The percentage of reads with CB1: {:.2f}%'.format(match_cb1_count/len(trim_TS_READ1_seq)*100))

print(f"\nStep 3-3 Match cDNA length > {cDNAlength}: {cDNA_len_qualify_2}")
print('The percentage of reads with qualified cDNA length: {:.2f}%'.format(cDNA_len_qualify_2/match_cb1_count*100))

print(f"\nStep 3-4 Match CB1 location: {location_qualify}")
print('The percentage of reads with CB1 location: {:.2f}%'.format(location_qualify/cDNA_len_qualify_2*100))

print('\nThe percentage of reads with CB1 and cDNA length: {:.2f}%'.format(cDNA_len_qualify_2/len(trim_TS_READ1_seq)*100))

#%%
#=================================================================
#++++++++++++++++++++Step 4 Output the FASTQ +++++++++++++++++++++
#=================================================================
save_reads_data(output_fastq,correction_cb1_seq)
save_reads_data_head(output_fastq + "_head",correction_cb1_seq)
# check_out_file_1000reads = correction_cb1_seq[0:1000]
check_out_file_1000reads = correction_cb1_seq
save_to_txt(output_fastq + ".txt", check_out_file_1000reads)

stat_percentage = pd.DataFrame({
    'Name': [
        'Step_1_match_smart', 
        'Step_2_1_match_TS', 
        'Step_2_2_match_READ1', 
        'Step_3_1_CB1_and_cDNA_length',
        'Step_3_2_match_CB1', 
        'Step_3_3_cDNA_length',
        'Step_3_4_Match_CB1_location',
        'Step_4_save_trim_fastq_file'
    ], 
    'The percentage of total alignment': [
        round(match_smart_count/len(input_reads_list)*100, 2), 
        round(match_TS_count/len(trim_pr2_seq)*100, 2), 
        round(match_READ1_count/match_TS_count*100, 2), 
        round(cDNA_len_qualify_1/len(trim_TS_READ1_seq)*100, 2), 
        round(match_cb1_count/len(trim_TS_READ1_seq)*100, 2), 
        round(cDNA_len_qualify_2/match_cb1_count*100, 2),
        round(location_qualify/cDNA_len_qualify_2*100, 2), 
        round(len(correction_cb1_seq)/len(input_reads_list)*100, 2)
    ]
})

stat_percentage.to_csv(output_fastq + "_stat.csv", index=False)
location_info.to_csv(output_fastq + "_loc.csv", index=False)
print("\n")
print("=" * 20 + "Step 4 save trim fastq file" + "=" * 20)
print("Output reads: " + str(len(correction_cb1_seq)))
print("The percentage of qualified reads: {:.2f}%".format(len(correction_cb1_seq)/len(input_reads_list)*100))
print("\n")

