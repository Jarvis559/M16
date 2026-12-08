

wd=$1
thread=16
log_file=$wd/pipeline_progress.log

# Software and reference files
bowtie2_index=~/Index/Bowtie2/mm10
chrom_size=~/gsize/mm10_chrom.sizes
picard=~/Software/picard.jar

mkdir -p "$wd"
cd "$wd"
touch "$log_file"

# Collect sample directories
samples=()
for d in "$wd"/mESC_ChIRP_*; do
    if [ -d "$d" ]; then
        samples+=("$(basename "$d")")
    fi
done

# Input and IP samples
input_samples=()
ip_samples=()
for sample in "${samples[@]}"; do
    if [[ "$sample" == *Input* ]]; then
        input_samples+=("$sample")
    elif [[ "$sample" == *L1_IP* ]]; then
        ip_samples+=("$sample")
    fi
done

# Trim adapters and low-quality bases
for sample in "${samples[@]}"; do
    input_dir=$wd/$sample
    output_dir=$input_dir/trim
    mkdir -p "$output_dir"
    cd "$output_dir"
    trim_galore --phred33 --illumina --clip_R1 9 --clip_R2 9 --paired \
        "$input_dir"/*R1*fastq.gz "$input_dir"/*R2*fastq.gz -o "$output_dir" \
        2>&1 | tee -a "$log_file"
done

# Map paired-end reads to mm10 genome
for sample in "${samples[@]}"; do
    input_dir=$wd/$sample/trim
    cd "$input_dir"
    bowtie2 -p $thread -x "$bowtie2_index" \
        -1 ./*val_1.fq.gz -2 ./*val_2.fq.gz \
        -S ./${sample}.sam > mapping.log 2>&1
    samtools view -bht "$chrom_size" ./${sample}.sam > ${sample}.bam
    rm ${sample}.sam
done

# Sort BAM, remove duplicates and count mapped reads
for sample in "${samples[@]}"; do
    cd "$wd/$sample/trim"
    samtools sort -o ${sample}.sort.bam ${sample}.bam
    java -jar "$picard" MarkDuplicates \
        I=${sample}.sort.bam \
        O=${sample}.sort.noDup.bam \
        REMOVE_DUPLICATES=true \
        M=${sample}_dup_metrics.txt >> "$log_file" 2>&1
    samtools view -c -F 4 ${sample}.sort.noDup.bam > ${sample}_cal.txt
    rm ${sample}.sort.bam
done

# Index BAM and generate bigWig
for sample in "${samples[@]}"; do
    cd "$wd/$sample/trim"
    samtools index ${sample}.sort.noDup.bam
    bamCoverage -b ${sample}.sort.noDup.bam -o ${sample}.bw >> "$log_file" 2>&1
done

# Merge Input replicates and count merged reads
mkdir -p "$wd/BAM"
cd "$wd/BAM"

for condition in Ctrl cKO; do
    merge_inputs=()
    for rep in 1 2 3; do
        s=mESC_ChIRP_Input_${condition}_${rep}
        merge_inputs+=("$wd/$s/trim/${s}.sort.noDup.bam")
    done

    samtools merge ${condition}_Input_merge.bam \
        "${merge_inputs[@]}" >> "$log_file" 2>&1

    samtools view -c -F 4 ${condition}_Input_merge.bam > ${condition}_Input_merge_cal.txt
done
wait

# Index merged Input BAM and generate bigWig for merged Input
for condition in Ctrl cKO; do
    cd "$wd/BAM"
    samtools index ${condition}_Input_merge.bam
    bamCoverage -b ${condition}_Input_merge.bam -o ${condition}_Input_merge.bw >> "$log_file" 2>&1
done

# Summarize merged Input bigWig signals and plot Pearson correlation heatmap
cd "$wd"
bw_files=()
labels=()
for condition in Ctrl cKO; do
    bw_files+=("$wd/BAM/${condition}_Input_merge.bw")
    labels+=("mESC_ChIRP_Input_${condition}_merge")
done

nohup multiBigwigSummary bins \
    --bwfiles "${bw_files[@]}" \
    -o ChIRP_input_reads_summary.npz \
    -l "${labels[@]}" \
    --outRawCounts ChIRP_input_reads_summary.txt >> "$log_file" 2>&1

nohup plotCorrelation \
    --corData ChIRP_input_reads_summary.npz \
    --corMethod pearson \
    --whatToPlot heatmap \
    --plotFile ChIRP_input_cor.pdf \
    --skipZeros --removeOutliers --plotNumbers >> "$log_file" 2>&1

# Downsample BAM files
declare -A downsample_P=(
    [mESC_ChIRP_Input_Ctrl]=0.597725224418256
    [mESC_ChIRP_Input_cKO]=0.413462684200096
    [mESC_ChIRP_L1_IP_Ctrl_1]=0.953431379471442
    [mESC_ChIRP_L1_IP_Ctrl_2]=0.887070257496985
    [mESC_ChIRP_L1_IP_Ctrl_3]=0.842609128137586
    [mESC_ChIRP_L1_IP_cKO_1]=1
    [mESC_ChIRP_L1_IP_cKO_2]=0.98927868930456
    [mESC_ChIRP_L1_IP_cKO_3]=0.973094731183113
)

for condition in Ctrl cKO; do
    cd "$wd/BAM"
    key=mESC_ChIRP_Input_${condition}
    nohup java -jar "$picard" DownsampleSam \
        I=${condition}_Input_merge.bam \
        O=${condition}_Input.norm.bam \
        P=${downsample_P[$key]} >> "$log_file" 2>&1 &
done

for sample in "${ip_samples[@]}"; do
    cd "$wd/$sample/trim"
    nohup java -jar "$picard" DownsampleSam \
        I=${sample}.sort.noDup.bam \
        O=${sample}.norm.bam \
        P=${downsample_P[$sample]} >> "$log_file" 2>&1 &
done
wait

# Index normalized BAM and generate bigWig for merged Input
cd "$wd/BAM"
for condition in Ctrl cKO; do
    samtools index ${condition}_Input.norm.bam
    bamCoverage -b ${condition}_Input.norm.bam -o ${condition}_Input.norm.bw >> "$log_file" 2>&1
done

# Index normalized BAM for IP samples
for sample in "${ip_samples[@]}"; do
    cd "$wd/$sample/trim"
    samtools index ${sample}.norm.bam
done

# Call ChIRP peaks (IP vs matched merged Input)
for sample in "${ip_samples[@]}"; do
    if [[ "$sample" == *Ctrl* ]]; then
        condition=Ctrl
    else
        condition=cKO
    fi

    cd "$wd/$sample/trim"
    mkdir -p macs2
    cd macs2

    nohup macs2 callpeak -g mm -n ${sample} -B -f BAM --SPMR --nomodel --extsize 400 -p 0.01 \
        -t ../${sample}.norm.bam \
        -c "$wd/BAM/${condition}_Input.norm.bam" \
        > callpeak.log 2>&1 &
done
wait

# Intersect biological replicates and merge peaks
mkdir -p "$wd/intersect_ChIRP"
cd "$wd/intersect_ChIRP"

for condition in Ctrl cKO; do
    prefix=mESC_ChIRP_L1_IP_${condition}

    pair_index=0
    for pair in "1 2" "2 3" "1 3"; do
        i=${pair% *}
        j=${pair#* }
        pair_index=$((pair_index + 1))

        si=${prefix}_${i}
        sj=${prefix}_${j}

        bedtools intersect \
            -a "$wd/$si/trim/macs2/${si}_peaks.broadPeak" \
            -b "$wd/$sj/trim/macs2/${sj}_peaks.broadPeak" \
            -wa | sort | uniq > ${condition}_L1_interPeak${i}${j}.bed

        bedtools intersect \
            -a "$wd/$sj/trim/macs2/${sj}_peaks.broadPeak" \
            -b "$wd/$si/trim/macs2/${si}_peaks.broadPeak" \
            -wa | sort | uniq > ${condition}_L1_interPeak${j}${i}.bed

        cat ${condition}_L1_interPeak${i}${j}.bed \
            ${condition}_L1_interPeak${j}${i}.bed \
            | sort -k1,1 -k2,2n > ${condition}_L1_interPeak${pair_index}.bed

        bedtools merge -c 7 -o mean -i ${condition}_L1_interPeak${pair_index}.bed \
            | awk -v tag="mESC_ChIRP_${condition}${i}${j}" \
                '{OFS="\t"}{print $1,$2,$3,tag"_ChIRP_peak"NR,$4,"."}' \
            > ${condition}_L1_interPeak${pair_index}M.bed
    done

    bedtools intersect \
        -a ${condition}_L1_interPeak1M.bed \
        -b ${condition}_L1_interPeak2M.bed \
        -wa | sort | uniq > ${condition}_L1_interPeak12M.bed

    bedtools intersect \
        -a ${condition}_L1_interPeak2M.bed \
        -b ${condition}_L1_interPeak1M.bed \
        -wa | sort | uniq > ${condition}_L1_interPeak21M.bed

    cat ${condition}_L1_interPeak12M.bed \
        ${condition}_L1_interPeak21M.bed \
        | sort -k1,1 -k2,2n > ${condition}_L1_interPeak.bed

    bedtools merge -c 5 -o mean -i ${condition}_L1_interPeak.bed \
        | awk -v tag="mESC_ChIRP_${condition}" \
            '{OFS="\t"}{print $1,$2,$3,tag"_ChIRP_peak"NR,$4,"."}' \
        > ${condition}_L1_interPeakM.bed
done






