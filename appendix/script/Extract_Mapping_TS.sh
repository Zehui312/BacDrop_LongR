while getopts i:c:n:g:f: flag
do
  case "${flag}" in
    i) input_fastq=${OPTARG};;
    c) cell_barcode=${OPTARG};;
    n) set_cell_number=${OPTARG};;
    g) gff_file=${OPTARG};;
    f) fna_file=${OPTARG};;
  esac
done

printf "input_fastq: %s\n" $input_fastq
printf "cell_barcode: %s\n" $cell_barcode
printf "set_cell_number: %s\n" $set_cell_number
printf "gff_file: %s\n" $gff_file
printf "fna_file: %s\n" $fna_file
sample_name=$(echo ${input_fastq} | cut -d "." -f 1)
echo "sample_name: ${sample_name}"

#=================================================================
#+++++++++++++++++++++++Step 1 UMI extract++++++++++++++++++++++++
#=================================================================
umi_tools whitelist --extract-method=string \
  --bc-pattern=CCCCCCCCCCCCCCCCCCCCCCCCCCCCCNNNNNNNNNNNN \
  -I ${input_fastq} \
  --plot-prefix="${sample_name}" \
  --method=umis \
  --set-cell-number=$set_cell_number \
  --error-correct-threshold=2 \
  -L "${sample_name}.wl.log" > "${sample_name}.wl.txt" 

grep -f $cell_barcode  ${sample_name}.wl.txt  > ${sample_name}_correction.txt
grep -v -f $cell_barcode  ${sample_name}.wl.txt > ${sample_name}_error.txt
grep "^" -c ${sample_name}.wl.txt ${sample_name}_correction.txt ${sample_name}_error.txt > ${sample_name}_check_barcode.txt


umi_tools extract --extract-method=string \
  --bc-pattern=CCCCCCCCCCCCCCCCCCCCCCCCCCCCCNNNNNNNNNNNN \
  -I "${input_fastq}" \
  --whitelist="${sample_name}_correction.txt" \
  --filter-cell-barcode \
  --error-correct-cell \
  -S "${sample_name}.extracted.fastq" \
  --log="${sample_name}.extract.log"  # Extract reads from whitelist

#=================================================================
#+++++++++++++++++++++++Step 2 Mapping +++++++++++++++++++++++++++
#=================================================================

# Step 0: Sort the extracted FASTQ file
fastp -i ${sample_name}.extracted.fastq -o ${sample_name}.extracted.sort.fastq -l 30 -j ${sample_name}.ext.sorted.json -h ${sample_name}.ext.sorted.html

# Step 1: Align Nanopore FASTQ reads to the reference genome
minimap2 -ax map-ont $fna_file ${sample_name}.extracted.sort.fastq --secondary=no > ${sample_name}_aligned_reads.sam
#-a output in the SAM format (PAF by default)
#-x map-ont preset for mapping ONT reads
#--secondary=no do not output secondary alignments

# Step 2: Convert SAM to BAM and sort
samtools view -S -b ${sample_name}_aligned_reads.sam | samtools sort -o ${sample_name}_sorted_reads.bam

# Step 3: Index the sorted BAM file
samtools index ${sample_name}_sorted_reads.bam

# Step 4: (Optional) View alignment stats
samtools flagstat ${sample_name}_sorted_reads.bam > ${sample_name}_alignment_stats.txt

# Step 5: featureCounts
ln ${sample_name}_sorted_reads.bam ${sample_name}.Cntt.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.all.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.CDS.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.ncRNA.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.tmRNA.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.tRNA.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.rRNA.bam

ln ${sample_name}_sorted_reads.bam ${sample_name}.Cntt_O.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.all_O.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.CDS_O.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.ncRNA_O.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.tmRNA_O.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.tRNA_O.bam
ln ${sample_name}_sorted_reads.bam ${sample_name}.rRNA_O.bam

featureCounts -d 30 -D 3000 -t CDS,ncRNA,tmRNA,tRNA,rRNA -g ID -a $gff_file -o ${sample_name}_all.count -R BAM ${sample_name}.all.bam  -T 4 -L
featureCounts -d 30 -D 3000 -t CDS,ncRNA,tmRNA,tRNA -g ID -a $gff_file -o ${sample_name}_Cntt.count -R BAM ${sample_name}.Cntt.bam  -T 4 -L
featureCounts -d 30 -D 3000 -t CDS -g ID -a $gff_file -o ${sample_name}_CDS.count -R BAM ${sample_name}.CDS.bam  -T 4 -L
featureCounts -d 30 -D 3000 -t ncRNA -g ID -a $gff_file -o ${sample_name}_ncRNA.count -R BAM ${sample_name}.ncRNA.bam  -T 4 -L
featureCounts -d 30 -D 3000 -t tmRNA -g ID -a $gff_file -o ${sample_name}_tmRNA.count -R BAM ${sample_name}.tmRNA.bam  -T 4 -L
featureCounts -d 30 -D 3000 -t tRNA -g ID -a $gff_file -o ${sample_name}_tRNA.count -R BAM ${sample_name}.tRNA.bam  -T 4 -L
featureCounts -d 30 -D 3000 -t rRNA -g ID -a $gff_file -o ${sample_name}_rRNA.count -R BAM ${sample_name}.rRNA.bam  -T 4 -L

featureCounts -d 30 -D 3000 -t CDS,ncRNA,tmRNA,tRNA,rRNA -g ID -a $gff_file -O -L --minOverlap 30 -o ${sample_name}_all_O.count -R BAM ${sample_name}.all_O.bam  -T 4
featureCounts -d 30 -D 3000 -t CDS,ncRNA,tmRNA,tRNA -g ID -a $gff_file -O -L --minOverlap 30  -o ${sample_name}_Cntt_O.count -R BAM ${sample_name}.Cntt_O.bam  -T 4 
featureCounts -d 30 -D 3000 -t CDS -g ID -a $gff_file -O -L --minOverlap 30  -o ${sample_name}_CDS_O.count -R BAM ${sample_name}.CDS_O.bam  -T 4 
featureCounts -d 30 -D 3000 -t ncRNA -g ID -a $gff_file -O -L --minOverlap 30  -o ${sample_name}_ncRNA_O.count -R BAM ${sample_name}.ncRNA_O.bam  -T 4
featureCounts -d 30 -D 3000 -t tRNA -g ID -a $gff_file -O -L --minOverlap 30  -o ${sample_name}_tRNA_O.count -R BAM ${sample_name}.tRNA_O.bam  -T 4 
featureCounts -d 30 -D 3000 -t tmRNA -g ID -a $gff_file -O -L --minOverlap 30  -o ${sample_name}_tmRNA_O.count -R BAM ${sample_name}.tmRNA_O.bam  -T 4
featureCounts -d 30 -D 3000 -t rRNA -g ID -a $gff_file -O -L --minOverlap 30  -o ${sample_name}_rRNA_O.count -R BAM ${sample_name}.rRNA_O.bam  -T 4
#-p libraries are assumed to contain paired-endreads
#-d <int> Minimum fragment/template length, 50 by default.
#-D <int> Maximum fragment/template length, 600 by default.
#-t <string> Specify feature type(s) in a GTF annotation.
#-g <string> Specify attribute type in GTF annotation. 'gene_id' by default.
#-a <string> Name of an annotation file. GTF/GFF format by default.
#-o <string> Name of output file including read counts
#-O Assign reads to all their overlapping meta-features.
#-R <format> Output detailed assignment results for each read or read-pair. Following formats: CORE, SAM and BAM.
#-T <int> Number of threads to use. 1 by default.

#7. Sort and Index bam file
samtools sort ${sample_name}.Cntt.bam.featureCounts.bam -o ${sample_name}.Cntt.sort.bam
samtools index ${sample_name}.Cntt.sort.bam

samtools sort ${sample_name}.Cntt_O.bam.featureCounts.bam -o ${sample_name}.Cntt_O.sort.bam
samtools index ${sample_name}.Cntt_O.sort.bam

#8. umitool count
umi_tools count --per-gene --gene-tag=XT --assigned-status-tag=XS --per-cell -I ${sample_name}.Cntt.sort.bam --wide-format-cell-counts -S "${sample_name}_Cntt.gene.tsv.gz" > ${sample_name}_Cntt_umi_count_log.txt
umi_tools count --per-gene --gene-tag=XT --assigned-status-tag=XS --per-cell -I ${sample_name}.Cntt_O.sort.bam --wide-format-cell-counts -S "${sample_name}_Cntt_O.gene.tsv.gz" > ${sample_name}_Cntt_O_umi_count_log.txt
