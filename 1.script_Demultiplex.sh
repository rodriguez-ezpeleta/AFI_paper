### PIPELINE FOR PROCESSING RAW DATA of ESTUARY samples -Tagsteady protocol- ###
### TELEO primers ###

## STEP 1: DEMULTIPLEX MIX's
mix=(`cut -f 1 /share/projects/OCEAN_eDNA/ESTUARIES/GIT/01.AFI_paper/Mix_path_to_R1_R2_files.txt`)
R1=(`cut -f 2 /share/projects/OCEAN_eDNA/ESTUARIES/GIT/01.AFI_paper/Mix_path_to_R1_R2_files.txt`)
R2=(`cut -f 3 /share/projects/OCEAN_eDNA/ESTUARIES/GIT/01.AFI_paper/Mix_path_to_R1_R2_files.txt`)
x=(`wc -l /share/projects/OCEAN_eDNA/ESTUARIES/GIT/01.AFI_paper/Mix_path_to_R1_R2_files.txt`)
y=$((x-1))

echo "Mix,MixRaw,Sample,RawReads_step1,RawReads_step2" > reads_stats_samples.txt

for i in `seq 0 $x`; do
  gzip -dc < ${R1[i]} > ${mix[i]}_R1.fastq
  gzip -dc < ${R2[i]} > ${mix[i]}_R2.fastq
  r="$(grep -c '^@A0' ${mix[i]}_R1.fastq)"
  echo "" > ${mix[i]}.log

  sample=(`cut -f 1 /share/projects/OCEAN_eDNA/ESTUARIES/GIT/01.AFI_paper/${mix[i]}_barcodes.txt`)
  Tags=(`cut -f 2 /share/projects/OCEAN_eDNA/ESTUARIES/GIT/01.AFI_paper/${mix[i]}_barcodes.txt`)
  a=(`wc -l /share/projects/OCEAN_eDNA/ESTUARIES/GIT/01.AFI_paper/${mix[i]}_barcodes.txt`)
  b=$((a-1))

  for j in `seq 0 $a`; do
    cutadapt -g ${Tags[j]} -G ${Tags[j]} --action=none --discard-untrimmed -e 0 -O 6 -o ${sample[j]}_${mix[i]}_R1_temp.fastq -p ${sample[j]}_${mix[i]}_R2_temp.fastq ${mix[i]}_R1.fastq ${mix[i]}_R2.fastq >> ${mix[i]}.log
    echo -n ${mix[i]} >> reads_stats_samples.txt
    echo -n "," >> reads_stats_samples.txt
    echo -n $r >> reads_stats_samples.txt
    echo -n "," >> reads_stats_samples.txt
    echo -n ${sample[j]} >> reads_stats_samples.txt
    echo -n "," >> reads_stats_samples.txt
    s="$(grep -c '^@A0' ${sample[j]}_${mix[i]}_R1_temp.fastq)"
    echo -n $s >> reads_stats_samples.txt
    echo -n "," >> reads_stats_samples.txt
    t="$(grep -c '^@A0' ${sample[j]}_${mix[i]}_R1.fastq)"
    echo -n $t >> reads_stats_samples.txt
    echo -e "" >> reads_stats_samples.txt
  done
rm -f *_temp.fastq
done
