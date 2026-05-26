
input_reads=$(grep 'The input fastq file:' ./*out|awk '{print $5}' | awk '{sum += $1} END {print sum}' )

match_smart=$(grep 'Match smart: ' ./*out| cut -f 3 -d ":" | awk '{sum += $1} END {print sum}')
match_smart_percentage=$(echo "scale=4;$(echo $match_smart | tr -d ,)/$(echo $input_reads | tr -d ,) " | bc | awk '{printf "%.1f\n", $0*100 }')

match_ts=$(grep '2-1 Match TS:' ./*out| cut -f 3 -d ":" | awk '{sum += $1} END {print sum}')
match_ts_percentage=$(echo "scale=4;$(echo $match_ts | tr -d ,)/$(echo $match_smart | tr -d ,) " | bc | awk '{printf "%.1f\n", $0*100 }')

match_read1=$(grep '2-2 Match READ1:' ./*out| cut -f 3 -d ":" | awk '{sum += $1} END {print sum}')
match_read1_percentage=$(echo "scale=4;$(echo $match_read1 | tr -d ,)/$(echo $match_ts | tr -d ,) " | bc | awk '{printf "%.1f\n", $0*100 }')

CB1_cDNA=$(grep '3-1 Match CB1_cDNA length' ./*out| cut -f 3 -d ":" | awk '{sum += $1} END {print sum}')
CB1_cDNA_percentage=$(echo "scale=4;$(echo $CB1_cDNA | tr -d ,)/$(echo $match_read1 | tr -d ,) " | bc | awk '{printf "%.1f\n", $0*100 }')

Match_CB1=$(grep "3-2 Match CB1" ./*out |cut -f 3 -d ":" | awk '{sum += $1} END {print sum}')
Match_CB1_percentage=$(echo "scale=4;$(echo $Match_CB1 | tr -d ,)/$(echo $CB1_cDNA | tr -d ,) " | bc | awk '{printf "%.1f\n", $0*100 }')

Match_cDNA_length=$(grep "3-3 Match cDNA length" ./*out| cut -f 3 -d ":" | awk '{sum += $1} END {print sum}')
Match_cDNA_length_percentage=$(echo "scale=4;$(echo $Match_cDNA_length | tr -d ,)/$(echo $Match_CB1 | tr -d ,) " | bc | awk '{printf "%.1f\n", $0*100 }')

Match_CB1_location=$(grep "3-4 Match CB1 location" ./*out| cut -f 3 -d ":" | awk '{sum += $1} END {print sum}')
Match_CB1_location_percentage=$(echo "scale=4;$(echo $Match_CB1_location | tr -d ,)/$(echo $Match_cDNA_length | tr -d ,) " | bc | awk '{printf "%.1f\n", $0*100 }')

trim_percentage=$(echo "scale=4;$(echo $Match_CB1_location | tr -d ,)/$(echo $input_reads | tr -d ,) " | bc | awk '{printf "%.1f\n", $0*100 }')

comma() {
    printf "%'d" "$1"
}
echo "Input_reads (the reads after split):$(comma ${input_reads})" > Trim_statistics.txt
echo "1_Match_smart:$(comma ${match_smart}) (${match_smart_percentage}%)" >> Trim_statistics.txt
echo "2_1_Match_TS:$(comma ${match_ts}) (${match_ts_percentage}%)" >> Trim_statistics.txt
echo "2_2_Match_READ1:$(comma ${match_read1}) (${match_read1_percentage}%)" >> Trim_statistics.txt
echo "3_1_CB1_cDNA_length:$(comma ${CB1_cDNA}) (${CB1_cDNA_percentage}%)" >> Trim_statistics.txt
echo "3_2_Match_CB1:$(comma ${Match_CB1}) (${Match_CB1_percentage}%)" >> Trim_statistics.txt
echo "3_3_Match_cDNA_length:$(comma ${Match_cDNA_length}) (${Match_cDNA_length_percentage}%)" >> Trim_statistics.txt
echo "3_4_Match_CB1_location:$(comma ${Match_CB1_location}) (${Match_CB1_location_percentage}%)" >> Trim_statistics.txt
echo "Trim_output: $(comma ${Match_CB1_location}) (${trim_percentage}%)" >> Trim_statistics.txt
cat Trim_statistics.txt
