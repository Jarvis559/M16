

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
for d in "$wd"/mESC_ChIP_*; do
    if [ -d "$d" ]; then
        samples+=("$(basename "$d")")
    fi
done

# Input and IP samples
input_samples=()
ip_samples=()
for sample in "${samples[@]}"; do
    if [[ "$sample" == *_Input_* ]]; then
        input_samples+=("$sample")
    elif [[ "$sample" == *_IP_* ]]; then
        ip_samples+=("$sample")
    fi
done

# IP groups 
ip_groups=(G9A KAP1 H3K9me2 H3K9me3)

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
    for rep in 1 2; do
        s=mESC_ChIP_Input_${condition}_${rep}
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

# Input merge Downsample P: key = <group>_<condition>, 4 groups x 2 conditions = 8
declare -A input_P=(
    [G9A_Ctrl]=0.55213049
    [G9A_cKO]=0.50787887
    [KAP1_Ctrl]=0.454443039
    [KAP1_cKO]=0.442561754
    [H3K9me2_Ctrl]=0.345435834
    [H3K9me2_cKO]=0.336404511
    [H3K9me3_Ctrl]=0.493740256
    [H3K9me3_cKO]=0.480831555
)

# IP sample Downsample P: key = sample name, 4 groups x 2 conditions x 2 reps = 16
declare -A ip_P=(
    [mESC_ChIP_G9A_IP_Ctrl_1]=0.891858302
    [mESC_ChIP_G9A_IP_Ctrl_2]=0.961387356
    [mESC_ChIP_G9A_IP_cKO_1]=0.896071159
    [mESC_ChIP_G9A_IP_cKO_2]=1
    [mESC_ChIP_KAP1_IP_Ctrl_1]=0.793619008
    [mESC_ChIP_KAP1_IP_Ctrl_2]=0.725853247
    [mESC_ChIP_KAP1_IP_cKO_1]=0.84702785
    [mESC_ChIP_KAP1_IP_cKO_2]=1
    [mESC_ChIP_H3K9me2_IP_Ctrl_1]=0.802019642
    [mESC_ChIP_H3K9me2_IP_Ctrl_2]=0.65647891
    [mESC_ChIP_H3K9me2_IP_cKO_1]=1
    [mESC_ChIP_H3K9me2_IP_cKO_2]=0.823505338
    [mESC_ChIP_H3K9me3_IP_Ctrl_1]=0.776357276
    [mESC_ChIP_H3K9me3_IP_Ctrl_2]=0.743409673
    [mESC_ChIP_H3K9me3_IP_cKO_1]=0.874961906
    [mESC_ChIP_H3K9me3_IP_cKO_2]=1
)

# Downsample IP samples (one norm BAM per IP sample)
for sample in "${ip_samples[@]}"; do
    cd "$wd/$sample/trim"
    nohup java -jar "$picard" DownsampleSam \
        I=${sample}.sort.noDup.bam \
        O=${sample}.norm.bam \
        P=${ip_P[$sample]} >> "$log_file" 2>&1 &
done

# Downsample merged Input separately for each group (4 sets of normalized BAM)
# Output: $wd/BAM/<group>/<condition>_Input.norm.bam
for group in "${ip_groups[@]}"; do
    mkdir -p "$wd/BAM/$group"
    for condition in Ctrl cKO; do
        cd "$wd/BAM"
        nohup java -jar "$picard" DownsampleSam \
            I=${condition}_Input_merge.bam \
            O=$group/${condition}_Input.norm.bam \
            P=${input_P[${group}_${condition}]} >> "$log_file" 2>&1 &
    done
done
wait

# Index norm BAM and generate bigWig for each group
for group in "${ip_groups[@]}"; do
    for condition in Ctrl cKO; do
        cd "$wd/BAM/$group"
        samtools index ${condition}_Input.norm.bam
        bamCoverage -b ${condition}_Input.norm.bam -o ${condition}_Input.norm.bw >> "$log_file" 2>&1
    done
done

# Index norm BAM for IP samples
for sample in "${ip_samples[@]}"; do
    cd "$wd/$sample/trim"
    samtools index ${sample}.norm.bam
done

# Plot Pearson correlation heatmaps
cd "$wd"
for group in "${ip_groups[@]}"; do
    bw_files=()
    labels=()

    for condition in Ctrl cKO; do
        bw_files+=("$wd/BAM/$group/${condition}_Input.norm.bw")
        labels+=("${group}_Input_${condition}_norm")
    done

    for condition in Ctrl cKO; do
        for rep in 1 2; do
            s=mESC_ChIP_${group}_IP_${condition}_${rep}
            bw_files+=("$wd/$s/trim/${s}.bw")
            labels+=("${s}")
        done
    done

    nohup multiBigwigSummary bins \
        --bwfiles "${bw_files[@]}" \
        -o ChIP_${group}_reads_summary.npz \
        -l "${labels[@]}" \
        --outRawCounts ChIP_${group}_reads_summary.txt >> "$log_file" 2>&1

    nohup plotCorrelation \
        --corData ChIP_${group}_reads_summary.npz \
        --corMethod pearson \
        --whatToPlot heatmap \
        --plotFile ChIP_${group}_cor.pdf \
        --skipZeros --removeOutliers --plotNumbers >> "$log_file" 2>&1
done

# Call ChIP peaks for G9A and KAP1 
declare -A macs2_params=(
    [G9A]="--nomodel --extsize 200 -p 0.01"
    [KAP1]="--nomodel --shift 37 --extsize 73 -q 0.05"
)

for group in G9A KAP1; do
    for condition in Ctrl cKO; do
        for rep in 1 2; do
            sample=mESC_ChIP_${group}_IP_${condition}_${rep}

            cd "$wd/$sample/trim"
            mkdir -p macs2
            cd macs2

            nohup macs2 callpeak -g mm -n ${sample} -B -f BAM --SPMR \
                ${macs2_params[$group]} \
                -t ../${sample}.norm.bam \
                -c "$wd/BAM/$group/${condition}_Input.norm.bam" \
                > callpeak.log 2>&1 &
        done
    done
done
wait

# Intersect narrowPeak replicates for G9A and KAP1 
# Output directory: $wd/intersect_ChIP
mkdir -p "$wd/intersect_ChIP"
cd "$wd/intersect_ChIP"

for group in G9A KAP1; do
    for condition in Ctrl cKO; do
        s1=mESC_ChIP_${group}_IP_${condition}_1
        s2=mESC_ChIP_${group}_IP_${condition}_2

        bedtools intersect \
            -a "$wd/$s1/trim/macs2/${s1}_peaks.narrowPeak" \
            -b "$wd/$s2/trim/macs2/${s2}_peaks.narrowPeak" \
            -wa | sort | uniq > ${group}_${condition}_interPeak1.bed

        bedtools intersect \
            -a "$wd/$s2/trim/macs2/${s2}_peaks.narrowPeak" \
            -b "$wd/$s1/trim/macs2/${s1}_peaks.narrowPeak" \
            -wa | sort | uniq > ${group}_${condition}_interPeak2.bed

        cat ${group}_${condition}_interPeak1.bed \
            ${group}_${condition}_interPeak2.bed \
            | sort -k1,1 -k2,2n > ${group}_${condition}_interPeak.bed

        bedtools merge -c 7 -o mean -i ${group}_${condition}_interPeak.bed \
            | awk -v tag="mESC_ChIP_${group}_${condition}" \
                '{OFS="\t"}{print $1,$2,$3,tag"_peak"NR,$4,"."}' \
            > ${group}_${condition}_interPeakM.bed
    done
done



