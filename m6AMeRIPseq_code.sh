wd=$1
thread=16
log_file=$wd/pipeline_progress.log

# Annotation and reference files
spikein_gtf=~/GTF/GlucCluc_mm10.gtf
bowtie2_index=~/Index/Bowtie2/GlucCluc_mm10
chrom_size=~/gsize/mm10_chrom_GlucCluc.sizes

mkdir -p "$wd"
cd "$wd"
touch "$log_file"

# Collect sample directories
samples=()
for d in "$wd"/mESC_m6A_*; do
    if [ -d "$d" ]; then
        samples+=("$(basename "$d")")
    fi
done

# IP samples and their matched Input samples
declare -A input_for_sample=(
    [mESC_m6A_IP_Ctrl_1]=mESC_m6A_Input_Ctrl_1
    [mESC_m6A_IP_Ctrl_2]=mESC_m6A_Input_Ctrl_2
    [mESC_m6A_IP_cKO_1]=mESC_m6A_Input_cKO_1
    [mESC_m6A_IP_cKO_2]=mESC_m6A_Input_cKO_2
)

ip_samples=()
for sample in "${samples[@]}"; do
    if [[ "$sample" == *_IP_* ]]; then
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

# Map paired-end reads with spike-in genome
for sample in "${samples[@]}"; do
    input_dir=$wd/$sample/trim
    output_dir=$input_dir/with_spikein
    mkdir -p "$output_dir"
    cd "$output_dir"
    tophat2 -p $thread --library-type fr-firststrand -o "$output_dir" \
        -G "$spikein_gtf" "$bowtie2_index" \
        "$input_dir"/*val_1.fq.gz "$input_dir"/*val_2.fq.gz \
        2>&1 | tee -a "$log_file"
done

# Index BAM, extract spike-in reads and count mapped reads
for sample in "${samples[@]}"; do
    cd "$wd/$sample/trim/with_spikein"
    samtools index accepted_hits.bam

    samtools view -b accepted_hits.bam Gluc > Gluc.bam
    samtools view -c -F 4 Gluc.bam > "$wd/${sample}_Gluc_cal.txt"

    samtools view -b accepted_hits.bam Cluc > Cluc.bam
    samtools view -c -F 4 Cluc.bam > "$wd/${sample}_Cluc_cal.txt"

    samtools view -c -F 4 accepted_hits.bam > "$wd/${sample}_cal.txt"
done

# Sort BAM, generate bedGraph and bigWig files
for sample in "${samples[@]}"; do
    cd "$wd/$sample/trim/with_spikein"
    samtools sort accepted_hits.bam -o ${sample}.sort.bam
    bedtools genomecov -bga -split -ibam ${sample}.sort.bam > ${sample}.bg
    bedGraphToBigWig ${sample}.bg "$chrom_size" ${sample}.bw
    rm ${sample}.bg
done

# Summarize bigWig signals and plot Pearson correlation heatmap
cd "$wd"
bw_files=()
labels=()
for sample in "${samples[@]}"; do
    bw_files+=("$wd/$sample/trim/with_spikein/$sample.bw")
    labels+=("$sample")
done

nohup multiBigwigSummary bins \
    --bwfiles "${bw_files[@]}" \
    -o m6A_reads_summary.npz \
    -l "${labels[@]}" \
    --outRawCounts m6A_reads_summary.txt >> "$log_file" 2>&1

nohup plotCorrelation \
    --corData m6A_reads_summary.npz \
    --corMethod pearson \
    --whatToPlot heatmap \
    --plotFile m6A_reads_summary.pdf \
    --skipZeros --removeOutliers --plotNumbers >> "$log_file" 2>&1
# Inline version of split_bam_PairedEnd.sh
# Usage: split_bam_PairedEnd <BAM> <TARGET_D>
split_bam_PairedEnd() {
    set -ue
    BAM=$1
    TARGET_D=$2

    FILE=$(basename "$BAM")
    NAME=${FILE%.*}
    BAMF1=${TARGET_D}/${NAME}_fwd1.bam
    BAMF2=${TARGET_D}/${NAME}_fwd2.bam
    BAMF=${TARGET_D}/${NAME}_fwd.bam
    BAMR1=${TARGET_D}/${NAME}_rev1.bam
    BAMR2=${TARGET_D}/${NAME}_rev2.bam
    BAMR=${TARGET_D}/${NAME}_rev.bam

    # Forward strand
    # 0x1 + 0x2 + 0x20 + 0x40 = 0x63 = 99
    samtools view -bh -f 99 "$BAM" > "$BAMF1"
    samtools index "$BAMF1"

    # 0x1 + 0x2 + 0x10 + 0x80 = 0x93 = 147
    samtools view -bh -f 147 "$BAM" > "$BAMF2"
    samtools index "$BAMF2"

    samtools merge -f "$BAMF" "$BAMF1" "$BAMF2"
    samtools index "$BAMF"

    # Reverse strand
    # 0x1 + 0x2 + 0x10 + 0x40 = 0x53 = 83
    samtools view -bh -f 83 "$BAM" > "$BAMR1"
    samtools index "$BAMR1"

    # 0x1 + 0x2 + 0x20 + 0x80 = 0xA3 = 163
    samtools view -bh -f 163 "$BAM" > "$BAMR2"
    samtools index "$BAMR2"

    samtools merge -f "$BAMR" "$BAMR1" "$BAMR2"
    samtools index "$BAMR"
}

# Split BAM by strand
for sample in "${samples[@]}"; do
    bam_dir=$wd/$sample/trim/with_spikein
    in_bam=$bam_dir/accepted_hits.bam

    if [ ! -s "$in_bam" ]; then
        echo "[WARN] Missing $in_bam, skip strand split for $sample" >> "$log_file"
        continue
    fi

    mkdir -p "$bam_dir/split_strand"
    (
        split_bam_PairedEnd "$in_bam" "$bam_dir/split_strand" "${sample}"
    ) >> "$log_file" 2>&1 &
done
wait

# Call m6A peaks (IP vs matched Input)
for sample in "${ip_samples[@]}"; do
    input=${input_for_sample[$sample]}

    cd "$wd/$sample/trim/with_spikein"
    mkdir -p macs2
    cd macs2

    nohup macs2 callpeak -g mm -n ${sample}_fwd -B -f BAM --SPMR --nomodel --extsize 150 -q 0.05 \
        -t ../split_strand/${sample}_fwd.bam \
        -c "$wd/$input/trim/with_spikein/split_strand/${input}_fwd.bam" \
        > callpeak_fwd.log 2>&1 &

    nohup macs2 callpeak -g mm -n ${sample}_rev -B -f BAM --SPMR --nomodel --extsize 150 -q 0.05 \
        -t ../split_strand/${sample}_rev.bam \
        -c "$wd/$input/trim/with_spikein/split_strand/${input}_rev.bam" \
        > callpeak_rev.log 2>&1 &
done
wait

# Convert narrowPeak to bed and merge forward/reverse peaks
for sample in "${ip_samples[@]}"; do
    cd "$wd/$sample/trim/with_spikein/macs2"

    awk '{FS="\t";OFS="\t"}{gsub(".","-",$6)}{print $0}' \
        ${sample}_fwd_peaks.narrowPeak > ${sample}_fwd_peaks.bed
    awk '{FS="\t";OFS="\t"}{gsub(".","+",$6)}{print $0}' \
        ${sample}_rev_peaks.narrowPeak > ${sample}_rev_peaks.bed
    cat ${sample}_fwd_peaks.bed ${sample}_rev_peaks.bed > ${sample}_peaks.bed
done

# Intersect biological replicates and merge peaks
cd "$wd"
mkdir -p intersect
cd intersect

for condition in Ctrl cKO; do
    s1=mESC_m6A_IP_${condition}_1
    s2=mESC_m6A_IP_${condition}_2

    bedtools intersect \
        -a "$wd/$s1/trim/with_spikein/macs2/${s1}_peaks.bed" \
        -b "$wd/$s2/trim/with_spikein/macs2/${s2}_peaks.bed" \
        -s -wa | sort | uniq > mESC_m6A_IP_${condition}_interPeak1.bed

    bedtools intersect \
        -a "$wd/$s2/trim/with_spikein/macs2/${s2}_peaks.bed" \
        -b "$wd/$s1/trim/with_spikein/macs2/${s1}_peaks.bed" \
        -s -wa | sort | uniq > mESC_m6A_IP_${condition}_interPeak2.bed

    cat mESC_m6A_IP_${condition}_interPeak1.bed \
        mESC_m6A_IP_${condition}_interPeak2.bed \
        | sort -k1,1 -k2,2n > mESC_m6A_IP_${condition}_interPeak.bed

    bedtools merge -s -c 6,7 -o distinct,mean \
        -i mESC_m6A_IP_${condition}_interPeak.bed \
        | awk -v c="$condition" '{OFS="\t"}{print $1,$2,$3,"mESC_m6A_IP_"c"_peak"NR,$5,$4}' \
        > mESC_m6A_IP_${condition}_interPeakM.bed
done

# Define retained, lost and gained m6A peaks (cKO vs Ctrl)
bedtools intersect \
    -a mESC_m6A_IP_Ctrl_interPeakM.bed \
    -b mESC_m6A_IP_cKO_interPeakM.bed \
    -wa | sort | uniq > mESC_m6A_cKO_retain_m6A.bed

bedtools intersect \
    -a mESC_m6A_IP_Ctrl_interPeakM.bed \
    -b mESC_m6A_IP_cKO_interPeakM.bed \
    -v | sort | uniq > mESC_m6A_cKO_loss_m6A.bed

bedtools intersect \
    -a mESC_m6A_IP_cKO_interPeakM.bed \
    -b mESC_m6A_IP_Ctrl_interPeakM.bed \
    -v | sort | uniq > mESC_m6A_cKO_gain_m6A.bed






