#!/bin/bash


# Function to display usage
usage() {
    echo "Usage: $0 -s SAMPLE_NAME"
    echo "  -s    Sample name (required)"
    echo "  -h    Show this help message"
    exit 1
}

# Parse command line options
while getopts "s:h" opt; do
    case $opt in
        s)
            sample_name="$OPTARG"
            ;;
        h)
            usage
            ;;
        \?)
            echo "Invalid option: -$OPTARG" >&2
            usage
            ;;
        :)
            echo "Option -$OPTARG requires an argument" >&2
            usage
            ;;
    esac
done

# Check if required parameter is provided
if [ -z "$sample_name" ]; then
    echo "Error: Sample name is required" >&2
    usage
fi
#=================================================================
#+++++++++++++++++++++++Step 1 seqkit +++++++++++++++++++++++++++++
#=================================================================
seqkit stat ${sample_name}_trimmed.fastq > extract_fq.stat.txt
seqkit stat ./0_1_ext_fastq/${sample_name}_trimmed.extracted.fastq >> extract_fq.stat.txt

#=================================================================
#+++++++++++++++++++++++Step 2 mapping stat ++++++++++++++++++++++
#=================================================================
trimmed_reads=$(cat extract_fq.stat.txt | grep ${sample_name}_trimmed.fastq | awk '{print $4}')
umi_extracted_reads=$(cat extract_fq.stat.txt |grep ${sample_name}_trimmed.extracted.fastq | awk '{print $4}')
genome_mapped_reads=$(cat 3_genome_mapping_log/${sample_name}_trimmed_alignment_stats.txt | grep "primary mapped" | awk '{printf "%'\''d\n",$1}')
feature_count_Assigned_Cntt=$(cat 4_feature_count_log/${sample_name}_trimmed_Cntt.count.summary |grep "Assigned" | awk '{printf "%'\''d\n",$2}')
umi_counted_reads=$(cat 5_umi_count_log/${sample_name}_trimmed_Cntt_umi_count_log.txt |grep "reads counted" |sed 's/^.*: //g'| awk '{printf "%'\''d\n",$1}')

clean_trimmed_reads=$(echo "$trimmed_reads" | tr -d ',')
clean_extracted_reads=$(echo "$umi_extracted_reads" | tr -d ',')
clean_genome_mapped_reads=$(echo "$genome_mapped_reads" | tr -d ',')
clean_feature_count_Assigned_Cntt=$(echo "$feature_count_Assigned_Cntt" | tr -d ',')
clean_umi_counted_reads=$(echo "$umi_counted_reads" | tr -d ',')

echo "Trimmed fastq reads: $trimmed_reads" > ${sample_name}_trimmed_alignment_summary.txt
echo "UMI extracted reads: $umi_extracted_reads ($(awk -v ex=$clean_extracted_reads -v total=$clean_trimmed_reads 'BEGIN {printf "%.2f", (ex/total)*100}')%)" >> ${sample_name}_trimmed_alignment_summary.txt
echo "Genome mapped reads: $genome_mapped_reads ($(awk -v map=$clean_genome_mapped_reads -v ex=$clean_extracted_reads 'BEGIN {printf "%.2f", (map/ex)*100}')%)" >> ${sample_name}_trimmed_alignment_summary.txt
echo "Feature count Assigned reads (Cntt): $feature_count_Assigned_Cntt ($(awk -v fc=$clean_feature_count_Assigned_Cntt -v map=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (fc/map)*100}')%)" >> ${sample_name}_trimmed_alignment_summary.txt
echo "UMI counted reads: $umi_counted_reads ($(awk -v uc=$clean_umi_counted_reads -v fc=$clean_feature_count_Assigned_Cntt 'BEGIN {printf "%.2f", (uc/fc)*100}')%)" >> ${sample_name}_trimmed_alignment_summary.txt

cat ${sample_name}_trimmed_alignment_summary.txt

#=================================================================
#+++++++++++++++++++++++Step 2 mapping stat ++++++++++++++++++++++
#=================================================================
comma() {
    printf "%'d" "$1"
}
all_O_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_all_O.count.summary | grep "Assigned" | awk '{print $2}') 
all_O_reads_rate=$(awk -v all=$all_O_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (all/gn)*100}')
Cntt_O_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_Cntt_O.count.summary | grep "Assigned" | awk '{print $2}')
Cntt_O_reads_rate=$(awk -v cntt=$Cntt_O_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (cntt/gn)*100}')
CDS_O_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_CDS_O.count.summary | grep "Assigned" | awk '{print $2}')
CDS_O_reads_rate=$(awk -v cds=$CDS_O_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (cds/gn)*100}')
ncRNA_O_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_ncRNA_O.count.summary | grep "Assigned" | awk '{print $2}') 
ncRNA_O_reads_rate=$(awk -v ncrna=$ncRNA_O_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (ncrna/gn)*100}') 
tmRNA_O_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_tmRNA_O.count.summary | grep "Assigned" | awk '{print $2}')  
tmRNA_O_reads_rate=$(awk -v tmrna=$tmRNA_O_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (tmrna/gn)*100}')
tRNA_O_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_tRNA_O.count.summary | grep "Assigned" | awk '{print $2}')    
tRNA_O_reads_rate=$(awk -v trna=$tRNA_O_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (trna/gn)*100}')
rRNA_O_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_rRNA_O.count.summary | grep "Assigned" | awk '{print $2}') 
rRNA_O_reads_rate=$(awk -v rrna=$rRNA_O_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (rrna/gn)*100}')

echo ">>>>>>> Overlap mapping <<<<<<<<< " > ${sample_name}_RNA_type_summary.txt
echo -e "All Assigned:\t$(comma $all_O_reads) ($(echo $all_O_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "Cntt Assigned:\t$(comma $Cntt_O_reads) ($(echo $Cntt_O_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "CDS Assigned:\t$(comma $CDS_O_reads) ($(echo $CDS_O_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "ncRNA Assigned:\t$(comma $ncRNA_O_reads) ($(echo $ncRNA_O_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "tmRNA Assigned:\t$(comma $tmRNA_O_reads) ($(echo $tmRNA_O_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "tRNA Assigned:\t$(comma $tRNA_O_reads) ($(echo $tRNA_O_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "rRNA Assigned:\t$(comma $rRNA_O_reads) ($(echo $rRNA_O_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt

all_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_all.count.summary | grep "Assigned" | awk '{print $2}') 
all_reads_rate=$(awk -v all=$all_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (all/gn)*100}')
Cntt_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_Cntt.count.summary | grep "Assigned" | awk '{print $2}')
Cntt_reads_rate=$(awk -v cntt=$Cntt_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (cntt/gn)*100}')
CDS_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_CDS.count.summary | grep "Assigned" | awk '{print $2}')
CDS_reads_rate=$(awk -v cds=$CDS_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (cds/gn)*100}')
ncRNA_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_ncRNA.count.summary | grep "Assigned" | awk '{print $2}') 
ncRNA_reads_rate=$(awk -v ncrna=$ncRNA_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (ncrna/gn)*100}') 
tmRNA_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_tmRNA.count.summary | grep "Assigned" | awk '{print $2}')  
tmRNA_reads_rate=$(awk -v tmrna=$tmRNA_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (tmrna/gn)*100}')
tRNA_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_tRNA.count.summary | grep "Assigned" | awk '{print $2}')    
tRNA_reads_rate=$(awk -v trna=$tRNA_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (trna/gn)*100}')
rRNA_reads=$(cat 4_feature_count_log/${sample_name}_trimmed_rRNA.count.summary | grep "Assigned" | awk '{print $2}') 
rRNA_reads_rate=$(awk -v rrna=$rRNA_reads -v gn=$clean_genome_mapped_reads 'BEGIN {printf "%.2f", (rrna/gn)*100}')

echo ">>>>>>> non Overlap mapping <<<<<<<<< " >> ${sample_name}_RNA_type_summary.txt
echo -e "All Assigned:\t$(comma $all_reads) ($(echo $all_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "Cntt Assigned:\t$(comma $Cntt_reads) ($(echo $Cntt_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "CDS Assigned:\t$(comma $CDS_reads) ($(echo $CDS_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "ncRNA Assigned:\t$(comma $ncRNA_reads) ($(echo $ncRNA_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "tmRNA Assigned:\t$(comma $tmRNA_reads) ($(echo $tmRNA_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "tRNA Assigned:\t$(comma $tRNA_reads) ($(echo $tRNA_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt
echo -e "rRNA Assigned:\t$(comma $rRNA_reads) ($(echo $rRNA_reads_rate)%)" >> ${sample_name}_RNA_type_summary.txt

cat ${sample_name}_RNA_type_summary.txt