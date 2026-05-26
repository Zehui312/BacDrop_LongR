# Default values
# out_put_path="/research/groups/ma1grp/home/zyu/work_2026/scRNA_longer_2_Feb/BacDrop_longR/output_result"
# appendix_path="/research/groups/ma1grp/home/zyu/work_2026/scRNA_longer_2_Feb/BacDrop_longR/appendix"
# pod5_path="/research/groups/ma1grp/home/common/Nanopore_project/PM251113/scRNA-seq_10x_TS_Kp_Ef/LibraryA/20251114_1422_P2S-02829-A_PBG70674_0f198224/pod5_skip"
# linker_seq="GCAATATCAGCACCAACAGAAAACTTGCCTGTCGCTCTATCTTC"
# linker_cutoff=30
# sample_name="libA"
# demultiplexing_type="by_column"
# demultiplexing_sampleID="sample3"
#=================================================================
#+++++++++++++++++++++++Parse options+++++++++++++++++++++++++++++
#=================================================================

while getopts "o:a:p:s:l:c:d:i:" opt; do
    case $opt in
        o) out_put_path="$OPTARG" ;;
        a) appendix_path="$OPTARG" ;;
        p) pod5_path="$OPTARG" ;;
        s) sample_name="$OPTARG" ;;
        l) linker_seq="$OPTARG" ;;
        c) linker_cutoff="$OPTARG" ;;
        d) demultiplexing_type="$OPTARG" ;;
        i) demultiplexing_sampleID="$OPTARG" ;;
        *) echo "Usage: $0 [-o out_put_path] [-a appendix_path] [-p pod5_path] [-s sample_name] [-l linker_seq] [-c linker_cutoff] [-d demultiplexing_type <by_column|by_row>] [-i demultiplexing_sample]"; exit 1 ;;
    esac
done


#1 basecalling 
basecalling_module=${appendix_path}/model_files/dna_r10.4.1_e8.2_400bps_sup@v5.0.0

#2 stat
check_adapter_python_path=${appendix_path}/script/fr_Check_adapter.py

#3 trim
Split=${appendix_path}/script/Split_linker.py
Trim_TS=${appendix_path}/script/Trim_for_TS.py
cb1_path=${appendix_path}/barcode_files/samples.txt

#4 Demultiplexing
cb1_demultiplexing=${appendix_path}/barcode_files/CB1_demultiplexing.csv
sample_barcode_meta_data=${appendix_path}/barcode_files/meta_data.txt


#4 extract and mapping
extract_mapping_path=${appendix_path}/script/Extract_Mapping_TS.sh
cb2_path=${appendix_path}/barcode_files/3M-5pgex-jan-2023.txt
ref_path=${appendix_path}/ref

#5 Seurat single cell
Seurat_pipeline=${appendix_path}/script/Seurat_pipeline.R

#6 Scanpy single cell
Scanpy_pipeline=${appendix_path}/script/Scanpy_pipeline.py 

jobs_check_shell=${appendix_path}/script/Jobs_check.sh

echo ">>> Starting TS_linker_workflow.sh <<<"
echo "==============================================================="
echo -e "+++ Parameters summary +++\n"
echo "Output path                : $out_put_path"
echo "Appendix path              : $appendix_path"
echo "Pod5 path                  : $pod5_path"
echo "Jobs check shell           : $jobs_check_shell"
echo "Sample name                : $sample_name"
echo "Linker sequence            : $linker_seq"
echo "Linker cutoff              : $linker_cutoff"
echo "---------------------------------------------------------------"
echo "1  Basecalling module              : $basecalling_module"
echo "2  Check adapter Python script    : $check_adapter_python_path"
echo "3.1 Split script                   : $Split"
echo "3.2 Trim script                    : $Trim_TS"
echo "3.3 Cell barcode 1 path            : $cb1_path"
echo "4.1 Extract and mapping script     : $extract_mapping_path"
echo "4.2 Cell barcode 2 path            : $cb2_path"
echo "4.3 Reference path                 : $ref_path"
echo "5  Seurat pipeline                 : $Seurat_pipeline"
echo "6  Scanpy pipeline                 : $Scanpy_pipeline"
echo "==============================================================="

#=================================================================
#+++++++++++++++++++++++Step 1_1 dorado  +++++++++++++++++++++++++++
#=================================================================

mkdir -p ${out_put_path}/1_1_dorado
cd ${out_put_path}/1_1_dorado

# Step 1 generate dorado basecalling script 
ls ${pod5_path} | grep "pod5" | cut -f 1 -d "." | awk -v basecalling_module=${basecalling_module} -v pod5_path=${pod5_path} '{print "dorado basecaller "basecalling_module" "pod5_path"/"$1".pod5 --no-trim --emit-fastq > "$1".fastq"}' > basecalling.sh

# Step 2 submit dorado basecalling jobs
count=1
while read runcode; do
    bsub -q gpu -gpu "num=1/host" -R a100_80g -R "rusage[mem=16GB]" -P ${sample_name}_basecalling_${count} -J ${sample_name}_basecalling_${count} -eo ${sample_name}_basecalling_${count}.err -oo ${sample_name}_basecalling_${count}.out $runcode
    count=$((count+1))
done < basecalling.sh

sh ${jobs_check_shell} -f basecalling.sh -l ${sample_name}_basecalling

# #=================================================================
# #+++++++++++++++++++++++Step 1_2 QC and stat++++++++++++++++++++++
# #=================================================================
mkdir -p ${out_put_path}/1_2_QC_stat
cd ${out_put_path}/1_2_QC_stat

# Step 1 merge dorado fastq files
cat ${out_put_path}/1_1_dorado/*fastq > ${sample_name}.fastq
chopper --trim-approach best-read-segment --cutoff 10 -i ${sample_name}.fastq > ${sample_name}_chopper.fastq

# Step 2 filter fastq files based on length and quality
NanoFilt -l 100 --maxlength 3000 -q 15 ${sample_name}_chopper.fastq > ${sample_name}.filtered.fastq > ${sample_name}_filter.sh

# Step 3 NanoPlot and Seqkit stat
NanoPlot --fastq ${sample_name}.fastq -o ${sample_name}_NanoPlot 

# Step 4 stat after filtering
seqkit stat *.fastq > ${sample_name}_QC_stat.txt

#=================================================================
#+++++++++++++++++++++++Step 2 chunck and check ++++++++++++++++++
#=================================================================
mkdir -p ${out_put_path}/2_1_chunk
cd ${out_put_path}/2_1_chunk

# Step 2-1 split fastq files into chunks
split -l 400000 --additional-suffix=.fastq ${out_put_path}/1_2_QC_stat/${sample_name}.filtered.fastq chunk_


# Step 2-2 randomly select 5 chunks for checking
mkdir -p ${out_put_path}/2_2_check_fastq
cd ${out_put_path}/2_2_check_fastq
ls "${out_put_path}/2_1_chunk/"*fastq | shuf | head -n 5 | while read -r file; do
    base=$(basename "$file")
    head -n 4000 "$file" > "${base}"
done

# Step 2-3 check adapter by marking
ls | grep "fastq" | awk -v check_adapter_python_path=${check_adapter_python_path} -v linker_seq=${linker_seq} -v linker_cutoff=${linker_cutoff} -v cb1_path=${cb1_path} '{print "python3 "check_adapter_python_path" --input_fastq "$1" --linker_seq "linker_seq" --linker_cutoff "linker_cutoff" --cb1_path "cb1_path}' > check_adapter.sh

count=1
while read runcode; do
    bsub -P ${sample_name}_check_adapter_${count} -J ${sample_name}_check_adapter_${count} -n 1 -R "rusage[mem=2GB]" -eo ${sample_name}_check_adapter_${count}.err -oo ${sample_name}_check_adapter_${count}.out $runcode
    count=$((count + 1))
done < check_adapter.sh 


seqkit stat *fastq > stat_chunk_check_fastq.txt
#=================================================================
#+++++++++++++++++++++++Step 3 Trim ++++++++++++++++++++++++++++++
#=================================================================

mkdir -p $out_put_path/3_1_split
cd $out_put_path/3_1_split

#+++++++++Step 3-1 split +++++++++++++++#
ln -s ${out_put_path}/2_1_chunk/*.fastq .
ls | grep "fastq" | awk -v Split=${Split} -v linker_seq=${linker_seq} -v linker_cutoff=${linker_cutoff} '{print "python3 "Split" --input_fastq "$1" --output_fastq "$1".fq --linker_cutoff "linker_cutoff" --linker_seq "linker_seq}' > split.sh

count=1
while read runcode; do
    bsub -P ${sample_name}_split_${count} -J ${sample_name}_split_${count} -n 1 -R "rusage[mem=2GB]" -eo ${sample_name}_split_${count}.err -oo ${sample_name}_split_${count}.out $runcode
    count=$((count + 1))
done < split.sh

sh ${jobs_check_shell} -f split.sh -l ${sample_name}_split

#+++++++++Step 3-2 trim and summary +++++++++#
mkdir -p $out_put_path/3_2_trim
cd $out_put_path/3_2_trim
ln -s $out_put_path/3_1_split/*.fq .

ls | grep "fq" | awk -v Trim_TS=${Trim_TS} -v cb1_path=${cb1_path} '{print "python3 "Trim_TS" --input_fastq "$1" --output_fastq trim_"$1" --SMRT_cutoff 16 --TS_cutoff 8 --READ1_cutoff 16 --cDNAlength 30 --cb1_path "cb1_path}' > trim.sh

count=1
while read runcode; do
    bsub -P ${sample_name}_trim_${count} -J ${sample_name}_trim_${count} -n 1 -R "rusage[mem=2GB]" -eo ${sample_name}_trim_${count}.err -oo ${sample_name}_trim_${count}.out $runcode
    count=$((count + 1))
done < trim.sh

sh ${jobs_check_shell} -f trim.sh -l ${sample_name}_trim

touch stat_trim_fastq.txt
grep 'The input fastq file:' *out|awk '{print $5}' | awk '{sum += $1} END {printf "Input_reads (the reads after split):%\047d\n", sum}' >> stat_trim_fastq.txt
grep 'Match smart: ' *out| cut -f 3 -d ":" | awk '{sum += $1} END {printf "1_Match_smart:%\047d\n", sum}' >> stat_trim_fastq.txt
grep '2-1 Match TS:' *out| cut -f 3 -d ":" | awk '{sum += $1} END {printf "2_1_Match_TS:%\047d\n", sum}' >> stat_trim_fastq.txt
grep '2-2 Match READ1:' *out| cut -f 3 -d ":" | awk '{sum += $1} END {printf "2_2_Match_READ1:%\047d\n", sum}' >> stat_trim_fastq.txt
grep '3-1 Match CB1_cDNA length' *out| cut -f 3 -d ":" | awk '{sum += $1} END {printf "3_1_CB1_cDNA length:%\047d\n", sum}' >> stat_trim_fastq.txt
grep '3-2 Match CB1' *out |cut -f 3 -d ":" | awk '{sum += $1} END {printf "3_2_Match_CB1:%\047d\n", sum}' >> stat_trim_fastq.txt
grep '3-3 Match cDNA length' *out| cut -f 3 -d ":" | awk '{sum += $1} END {printf "3_3_Match_cDNA_length:%\047d\n", sum}' >> stat_trim_fastq.txt
grep '3-4 Match CB1 location' *out| cut -f 3 -d ":" | awk '{sum += $1} END {printf "3_4_Match_CB1_location:%\047d\n", sum}' >> stat_trim_fastq.txt
grep 'Output reads:' *out| cut -f 3 -d ":" | awk '{sum += $1} END {printf "Output_reads:%\047d\n", sum}' >> stat_trim_fastq.txt

#+++++++++Step 3-3 reads after split stat +++++++++#
mkdir -p ${out_put_path}/3_3_split_stat
cd ${out_put_path}/3_3_split_stat
for file in ${out_put_path}/2_2_check_fastq/*fastq; do
    base=$(basename "$file")
    chunck_name=$(echo "$base" | sed 's/\.fastq//')
    cat ${out_put_path}/3_1_split/*${chunck_name}*fq |head -n 4000 > ${chunck_name}_head.fq

done

ls | grep "fq" | awk -v check_adapter_python_path=${check_adapter_python_path} -v linker_seq=${linker_seq} -v linker_cutoff=${linker_cutoff} -v cb1_path=${cb1_path} '{print "python3 "check_adapter_python_path" --input_fastq "$1" --linker_seq "linker_seq" --linker_cutoff "linker_cutoff" --cb1_path "cb1_path}' > check_adapter.sh
count=1
while read runcode; do
    bsub -P ${sample_name}_check_adapter_${count} -J ${sample_name}_check_adapter_${count} -n 1 -R "rusage[mem=2GB]" -eo ${sample_name}_check_adapter_${count}.err -oo ${sample_name}_check_adapter_${count}.out $runcode
    count=$((count + 1))
done < check_adapter.sh 

#=================================================================
#+++++++++++++++++++++++Step 4 Demultiplexing ++++++++++++++++++++
#=================================================================
mkdir -p ${out_put_path}/4_demultiplexing
cd ${out_put_path}/4_demultiplexing


cat $out_put_path/3_2_trim/trim_chunk_*.fq > ${sample_name}_trimmed.fastq

mkdir -p ${out_put_path}/4_demultiplexing/1_barcode
cat $cb1_demultiplexing |tail -n+2 |cut -f 1 -d "," | while read barcode_id; do
    seqkit seq -n "${sample_name}_trimmed.fastq" | grep -F "$barcode_id" > ${out_put_path}/4_demultiplexing/1_barcode/"${barcode_id}.ids"
    seqkit grep -n -f "${out_put_path}/4_demultiplexing/1_barcode/${barcode_id}.ids" "${sample_name}_trimmed.fastq" > "${out_put_path}/4_demultiplexing/1_barcode/${sample_name}.${barcode_id}.fq"
done 


bsub -P stat_demultiplex -J stat_demultiplex -n 2 -R "rusage[mem=8GB]" -eo stat_demultiplex.err -oo stat_demultiplex.out "
seqkit stat ${out_put_path}/4_demultiplexing/1_barcode/*.fq > ${out_put_path}/4_demultiplexing/barcode_demultiplexing_stat.txt
"

rm ${out_put_path}/4_demultiplexing/1_barcode/*.ids

mkdir -p ${out_put_path}/4_demultiplexing/2_${demultiplexing_type}
cat $cb1_demultiplexing |tail -n+2 | while IFS=',' read -r barcode_id by_column_id by_row_id; do 
    if [[ ${demultiplexing_type} = "by_column" ]]; then
        demultiplexing_id=${by_column_id}
        touch ${out_put_path}/4_demultiplexing/2_${demultiplexing_type}/${sample_name}_${demultiplexing_id}.fastq
    elif [[ ${demultiplexing_type} = "by_row" ]]; then
        demultiplexing_id=${by_row_id}
        touch ${out_put_path}/4_demultiplexing/2_${demultiplexing_type}/${sample_name}_${demultiplexing_id}.fastq
    else
        echo "Error: Invalid demultiplexing_type: ${demultiplexing_type}"
        continue
    fi
done

cat $cb1_demultiplexing |tail -n+2 | while IFS=',' read -r barcode_id by_column_id by_row_id; do 
    if [[ ${demultiplexing_type} = "by_column" ]]; then
        demultiplexing_id=${by_column_id}
        cat ${out_put_path}/4_demultiplexing/1_barcode/${sample_name}.${barcode_id}.fq >> ${out_put_path}/4_demultiplexing/2_${demultiplexing_type}/${sample_name}_${demultiplexing_id}.fastq
    elif [[ ${demultiplexing_type} = "by_row" ]]; then
        demultiplexing_id=${by_row_id}
        cat ${out_put_path}/4_demultiplexing/1_barcode/${sample_name}.${barcode_id}.fq >> ${out_put_path}/4_demultiplexing/2_${demultiplexing_type}/${sample_name}_${demultiplexing_id}.fastq
    else
        echo "Error: Invalid demultiplexing_type: ${demultiplexing_type}"
        continue
    fi
done

bsub -P stat_demultiplex -J stat_demultiplex -n 2 -R "rusage[mem=8GB]" -eo stat_demultiplex.err -oo stat_demultiplex.out "
seqkit stat ${out_put_path}/4_demultiplexing/2_${demultiplexing_type}/*.fastq > ${out_put_path}/4_demultiplexing/demultiplexing_stat.txt
"

#=================================================================
#+++++++++++++++++++++++Step 5 Merge +++++++++++++++++++++++++++++
#=================================================================
mkdir -p ${out_put_path}/5_merge
cd ${out_put_path}/5_merge

$sample_barcode_meta_data
cat $sample_barcode_meta_data |cut -d $'\t' -f2 |sort|uniq | while read sample_id ; do    
   touch ${sample_name}_${sample_id}.fastq
done

cat $sample_barcode_meta_data | while IFS=$'\t' read -r barcode_id sample_id ; do 
   cat ${out_put_path}/4_demultiplexing/2_${demultiplexing_type}/${sample_name}_${barcode_id}.fastq >> ${sample_name}_${sample_id}.fastq
done


# #=================================================================
# #+++++++++++++++++++++++Step 6_Extract barcode and Mapping 10K++++
# #=================================================================
mkdir -p ${out_put_path}/6_extract_mapping
cd ${out_put_path}/6_extract_mapping
ln -s ${out_put_path}/5_merge/${sample_name}_${demultiplexing_sampleID}.fastq .
cp $cb2_path .
cp $extract_mapping_path .
ln -s $ref_path ref

# Step 4-2 run Extract_Mapping_TS.sh
echo "sh Extract_Mapping_TS.sh -i ${sample_name}_trimmed.fastq -c 3M-5pgex-jan-2023.txt -n 10000 -g Ma_L5H_1_mark.gff3 " > run_Extract_Mapping_TS.sh
bsub -P ${sample_name}_extract -J ${sample_name}_extract -n 16 -R "rusage[mem=32GB]" -eo ${sample_name}_extract.err -oo ${sample_name}_extract.out "
sh run_Extract_Mapping_TS.sh"

sh ${jobs_check_shell} -f run_Extract_Mapping_TS.sh -l ${sample_name}_extract

# Step 4-3 Organize output files
mkdir 1_1_umi_wl 1_2_umi_log 1_3_umi_png 2_fastp_log 3_genome_mapping_log 4_feature_count_log 5_umi_count_log 6_run_log 0_1_ext_fastq 0_2_mapping_sam_bam 0_3_umi_gene_count 

mv *check_barcode.txt *correction.txt *_error.txt *wl.txt 1_1_umi_wl
mv *wl*log *ext*log 1_2_umi_log
mv *.png 1_3_umi_png
mv *sorted.json *sorted.html 2_fastp_log
mv *alignment_stats.txt 3_genome_mapping_log
mv *summary *.count  4_feature_count_log
mv *count_log.txt 5_umi_count_log
mv *ext*.fastq 0_1_ext_fastq
mv *.sam *.bam *.bai 0_2_mapping_sam_bam
mv *gene.tsv.gz 0_3_umi_gene_count
mv *err *out *.sh 6_run_log

# Step 4-3 Generate summary
seqkit stat ${sample_name}_trimmed.fastq > extract_fq.stat.txt
seqkit stat ./0_1_ext_fastq/${sample_name}_trimmed.extracted.fastq >> extract_fq.stat.txt

touch ${sample_name}_trimmed_alignment_summary.txt
cat extract_fq.stat.txt | grep ${sample_name}_trimmed.fastq | awk '{print "Trimmed fastq reads:" $4}' > ${sample_name}_trimmed_alignment_summary.txt
cat extract_fq.stat.txt |grep ${sample_name}_trimmed.extracted.fastq | awk '{print "UMI tool extract reads: " $4}'  >> ${sample_name}_trimmed_alignment_summary.txt
cat 3_genome_mapping_log/${sample_name}_trimmed_alignment_stats.txt | grep "primary mapped" | awk '{printf "Genome mapping primary mapped: %'\''d\n", $1}' >> ${sample_name}_trimmed_alignment_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_Cntt.count.summary |grep "Assigned" | awk '{printf "Feature count Assigned: %'\''d\n", $2}' >> ${sample_name}_trimmed_alignment_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_rRNA.count.summary |grep "Assigned" | awk '{printf "Feature count rRNA Assigned: %'\''d\n", $2}' >> ${sample_name}_trimmed_alignment_summary.txt
cat 5_umi_count_log/${sample_name}_trimmed_Cntt_umi_count_log.txt |grep "reads counted" |sed 's/^.*: //g'| awk '{printf "UMI tool count reads counted: %'\''d\n", $1}' >> ${sample_name}_trimmed_alignment_summary.txt
cat ${sample_name}_trimmed_alignment_summary.txt

touch ${sample_name}_mapping_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_all.count.summary |grep "Assigned" | awk '{printf "Feature count CDS ncRNA tmRNA tRNA rRNA Assigned: %'\''d\n", $2}' > ${sample_name}_mapping_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_CDS.count.summary |grep "Assigned" | awk '{printf "Feature count CDS Assigned: %'\''d\n", $2}' >> ${sample_name}_mapping_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_Cnctm.count.summary |grep "Assigned" | awk '{printf "Feature count CDS ncRNA tmRNA Assigned: %'\''d\n", $2}' >> ${sample_name}_mapping_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_Cntt.count.summary |grep "Assigned" | awk '{printf "Feature count CDS ncRNA tmRNA tRNA Assigned: %'\''d\n", $2}' >> ${sample_name}_mapping_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_rRNA.count.summary |grep "Assigned" | awk '{printf "Feature count rRNA Assigned: %'\''d\n", $2}' >> ${sample_name}_mapping_summary.txt

cat 4_feature_count_log/${sample_name}_trimmed_all_O.count.summary | grep "Assigned" | awk '{printf "Feature count CDS ncRNA tmRNA tRNA rRNA Assigned (overlap): %'\''d\n", $2}' >> ${sample_name}_mapping_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_CDS_O.count.summary | grep "Assigned" | awk '{printf "Feature count CDS Assigned (overlap): %'\''d\n", $2}' >> ${sample_name}_mapping_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_Cnctm_O.count.summary | grep "Assigned" | awk '{printf "Feature count CDS ncRNA tmRNA Assigned (overlap): %'\''d\n", $2}' >> ${sample_name}_mapping_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_Cntt_O.count.summary | grep "Assigned" | awk '{printf "Feature count CDS ncRNA tmRNA tRNA Assigned (overlap): %'\''d\n", $2}' >> ${sample_name}_mapping_summary.txt
cat 4_feature_count_log/${sample_name}_trimmed_rRNA_O.count.summary | grep "Assigned" | awk '{printf "Feature count rRNA Assigned (overlap): %'\''d\n", $2}' >> ${sample_name}_mapping_summary.txt

cat ${sample_name}_mapping_summary.txt
# Step 4-4 Seurat single cell analysis
mkdir -p ${out_put_path}/4_extract_mapping_10k/Seurat
cd ${out_put_path}/4_extract_mapping_10k/Seurat
cp ${Seurat_pipeline} .

count_table_path="${out_put_path}/4_extract_mapping_10k/0_3_umi_gene_count"
output_path="${out_put_path}/4_extract_mapping_10k/Seurat"
gff_file="${out_put_path}/4_extract_mapping_10k/ref/Ma_L5H_1_polished_original.gff3"

ls ${count_table_path}/*.gz|grep -v "_O" | awk -v output_path=${output_path} -v gff_file=${gff_file} '{print "Rscript Seurat_pipeline.R -t " $1 " -o " output_path " -g " gff_file " -l F"}' > run_seurat.sh
ls ${count_table_path}/*.gz|grep "_O" | awk -v output_path=${output_path} -v gff_file=${gff_file} '{print "Rscript Seurat_pipeline.R -t " $1 " -o " output_path " -g " gff_file" -l T"}' >> run_seurat.sh


count=1
while read runcode; do
    bsub -P ${sample_name}_seurat_${count} -J ${sample_name}_seurat_${count} -n 4 -R "rusage[mem=16GB]" -eo ${sample_name}_seurat_${count}.err -oo ${sample_name}_seurat_${count}.out $runcode
    count=$((count + 1))
done < run_seurat.sh


# Step 4-5 Scanpy single cell analysis
mkdir -p ${out_put_path}/4_extract_mapping_10k/Scanpy
cd ${out_put_path}/4_extract_mapping_10k/Scanpy
cp ${Scanpy_pipeline} .
output_path="${out_put_path}/4_extract_mapping_10k/Scanpy"
count_table_path="${out_put_path}/4_extract_mapping_10k/0_3_umi_gene_count"
gff_file="${out_put_path}/4_extract_mapping_10k/ref/Ma_L5H_1_polished_original.gff3"

ls ${count_table_path}/*.tsv.gz |grep  "_O" | awk -v gff_file="$gff_file" -v output_dir="$output_path" '{print "python Scanpy_pipeline.py --count_table " $0 " --gff_file " gff_file " --output_dir " output_dir " --overlap T"}' > run_scanpy.sh
ls ${count_table_path}/*.tsv.gz |grep -v "_O" | awk -v gff_file="$gff_file" -v output_dir="$output_path" '{print "python Scanpy_pipeline.py --count_table " $0 " --gff_file " gff_file " --output_dir " output_dir " --overlap F"}' >> run_scanpy.sh

count=1
while read runcode; do
    bsub -P ${sample_name}_scanpy_${count} -J ${sample_name}_scanpy_${count} -n 4 -R "rusage[mem=8GB]" -eo ${sample_name}_scanpy_${count}.err -oo ${sample_name}_scanpy_${count}.out $runcode
    count=$((count + 1))
done < run_scanpy.sh

cd ${out_put_path}/4_extract_mapping_10k/Scanpy
sh ${jobs_check_shell} -f run_scanpy.sh -l ${sample_name}_scanpy
cd ${out_put_path}/4_extract_mapping_10k/Seurat
sh ${jobs_check_shell} -f run_seurat.sh -l ${sample_name}_seurat
#=================================================================
#+++++++++++++++++++++++Step Summarize +++++++++++++++++++++++++++
#=================================================================
mkdir -p ${out_put_path}/Total_Summary
cd ${out_put_path}/Total_Summary
mkdir -p 1_dorado 2_chunk_check 3_trim 4_extract_mapping_10k 5_seurat 6_scanpy


cp -r ${out_put_path}/1_2_QC_stat/${sample_name}_NanoPlot ${out_put_path}/Total_Summary/1_dorado
cp -r ${out_put_path}/1_2_QC_stat/${sample_name}_QC_stat.txt ${out_put_path}/Total_Summary/1_dorado

cd ${out_put_path}/Total_Summary/2_chunk_check
mkdir -p 1_adapter_check 2_select_linker 3_stat 4_out_log
cp -r ${out_put_path}/2_2_check_fastq/*adapter_check.csv ${out_put_path}/Total_Summary/2_chunk_check/1_adapter_check/
cp -r ${out_put_path}/2_2_check_fastq/*linker.csv ${out_put_path}/Total_Summary/2_chunk_check/2_select_linker/
cp -r ${out_put_path}/2_2_check_fastq/*stat.csv ${out_put_path}/Total_Summary/2_chunk_check/3_stat/
cp -r ${out_put_path}/2_2_check_fastq/*out ${out_put_path}/Total_Summary/2_chunk_check/4_out_log/


cd ${out_put_path}/Total_Summary/3_trim
mkdir -p 1_split 2_trim 3_trim_record 4_trim_check

for file in ${out_put_path}/Total_Summary/2_chunk_check/3_stat/*; do
    base=$(basename "$file")
    chunck_name=$(echo "$base" | sed 's/_stat.csv//')
    echo "Processing chunk: $chunck_name"
    split_log_path=$(grep $chunck_name ${out_put_path}/3_1_split/*out |head -n 1|cut -f 1 -d ":")
    trim_log_path=$(grep $chunck_name ${out_put_path}/3_2_trim/*out |head -n 1|cut -f 1 -d ":")
    cp ${split_log_path} ${out_put_path}/Total_Summary/3_trim/1_split/${chunck_name}.out
    cp ${trim_log_path} ${out_put_path}/Total_Summary/3_trim/2_trim/${chunck_name}.out
    cp ${out_put_path}/3_2_trim/*${chunck_name}*csv ${out_put_path}/Total_Summary/3_trim/3_trim_record/
    cp ${out_put_path}/3_2_trim/*${chunck_name}*fq.txt ${out_put_path}/Total_Summary/3_trim/3_trim_record/
done

cd ${out_put_path}/Total_Summary/3_trim/4_trim_check
mkdir 1_adapter_check 2_select_linker 3_stat 4_out_log 
cp -r ${out_put_path}/3_3_split_stat/*adapter_check.csv ${out_put_path}/Total_Summary/3_trim/4_trim_check/1_adapter_check/
cp -r ${out_put_path}/3_3_split_stat/*linker.csv ${out_put_path}/Total_Summary/3_trim/4_trim_check/2_select_linker/
cp -r ${out_put_path}/3_3_split_stat/*stat.csv ${out_put_path}/Total_Summary/3_trim/4_trim_check/3_stat/
cp -r ${out_put_path}/3_3_split_stat/*out ${out_put_path}/Total_Summary/3_trim/4_trim_check/4_out_log/
# ls ${out_put_path}/3_1_split/*out | shuf|head -n 5| xargs -I {} cp {} ${out_put_path}/Total_Summary/3_trim/1_split 
# ls ${out_put_path}/3_2_trim/*out | shuf|head -n 5| xargs -I {} cp {} ${out_put_path}/Total_Summary/3_trim/2_trim
cp -r ${out_put_path}/3_2_trim/stat_trim_fastq.txt ${out_put_path}/Total_Summary/3_trim/
cp -r ${out_put_path}/4_extract_mapping_10k/${sample_name}_trimmed_alignment_summary.txt ${out_put_path}/Total_Summary/4_extract_mapping_10k
cp -r ${out_put_path}/4_extract_mapping_10k/${sample_name}_mapping_summary.txt ${out_put_path}/Total_Summary/4_extract_mapping_10k
cp -r ${out_put_path}/4_extract_mapping_10k/0_2_mapping_sam_bam/*_sorted_reads* ${out_put_path}/Total_Summary/4_extract_mapping_10k
cp -r ${out_put_path}/4_extract_mapping_10k/Seurat/* ${out_put_path}/Total_Summary/5_seurat
cp -r ${out_put_path}/4_extract_mapping_10k/Scanpy/* ${out_put_path}/Total_Summary/6_scanpy
#=================================================================
#+++++++++++++++++++++++Step All Step checking +++++++++++++++++++
#=================================================================
# out_put_path="/research/groups/ma1grp/home/zyu/work_2025/scRNA_6_June/TS_pipeline/PM250617"
cd ${out_put_path}
job_check() {
    check_path="$1"
    echo "Checking job statuses in: $check_path"
    failed=$(grep Exited "$check_path"/*.out 2>/dev/null | grep Job | wc -l)
    success=$(grep "Successfully completed" "$check_path"/*.out 2>/dev/null | wc -l)
    total=$(ls "$check_path"/*.err 2>/dev/null | wc -l)
    echo "The number of failed jobs: $failed"
    echo "The number of successful jobs: $success"
    echo "The number of all files: $total"
}

# Start log
echo -e ">>> Starting All Step Checking <<<\n" > "${out_put_path}/All_step_check.txt"

# Define logging function
log_step() {
    local step_name="$1"
    local step_path="$2"
    echo -e "=== [${step_name}] ===" >> "${out_put_path}/All_step_check.txt"
    job_check "${step_path}" >> "${out_put_path}/All_step_check.txt"
    echo -e "\n------------------------------\n" >> "${out_put_path}/All_step_check.txt"
}

# Run checks
log_step "Step 1_1: Dorado checking" "${out_put_path}/1_1_dorado"
log_step "Step 1_2: QC and stat checking" "${out_put_path}/1_2_QC_stat"
log_step "Step 2_2: Check fastq checking" "${out_put_path}/2_2_check_fastq"
log_step "Step 3_1: Split checking" "${out_put_path}/3_1_split"
log_step "Step 3_2: Trim checking" "${out_put_path}/3_2_trim"
log_step "Step 4: Extract and mapping checking" "${out_put_path}/4_extract_mapping_10k/6_run_log"
log_step "Step 5: Seurat checking" "${out_put_path}/4_extract_mapping_10k/Seurat"
log_step "Step 6: Scanpy checking" "${out_put_path}/4_extract_mapping_10k/Scanpy"

# Final message
echo ">>> All step checks completed. <<<" >> "${out_put_path}/All_step_check.txt"

#=================================================================
#+++++++++++++++++++++++Step Delete intermediate files +++++++++++
#=================================================================
# cd ${out_put_path}
# rm -rf ${out_put_path}/1_1_dorado/*.fastq
# rm -rf ${out_put_path}/1_2_QC_stat/*.fastq
# rm -rf ${out_put_path}/2_1_chunk/chunk_*.fastq
# # rm -rf ${out_put_path}/2_2_check_fastq/*.fastq
# rm -rf ${out_put_path}/3_1_split/*.fq
# rm -rf ${out_put_path}/3_2_trim/*.fq
# rm -rf ${out_put_path}/3_2_trim/*.fq_head
# rm -rf ${out_put_path}/3_2_trim/*.txt
# rm -rf ${out_put_path}/4_extract_mapping_10k/TSlinker_trimmed.fastq
# rm -rf ${out_put_path}/4_extract_mapping_10k/0_2_mapping_sam_bam/TSlinker_trimmed_aligned_reads.sam
