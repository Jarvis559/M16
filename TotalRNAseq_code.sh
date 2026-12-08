





wd=$1
thread=16
log_file=$wd/pipeline_progress.log

# Annotation and reference files
genome_gtf=~/GTF/mm10_gene.gtf
bowtie2_index=~/Index/Bowtie2/mm10
chrom_size=~/gsize/mm10_chrom.sizes
picard=~/code/picard.jar
region_bed=~/Region/Gene_repeats_forCor.bed
repeats_gtf=~/GTF/mm10_repeats_dup.gtf

mkdir -p "$wd"
cd "$wd"
touch "$log_file"

# Collect sample directories
samples=()
for d in "$wd"/mESC_Total_RNA_*; do
    if [ -d "$d" ]; then
        samples+=("$(basename "$d")")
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
    output_dir=$input_dir/mm10
    mkdir -p "$output_dir"
    cd "$output_dir"
    tophat2 -p $thread --library-type fr-firststrand -o "$output_dir" \
        -G "$genome_gtf" "$bowtie2_index" \
        "$input_dir"/*val_1.fq.gz "$input_dir"/*val_2.fq.gz \
        2>&1 | tee -a "$log_file"
done

# Count mapped reads and downsample BAM files
declare -A downsample_P=(
    [mESC_Total_RNA_Ctrl_1]=0.747843664151617
    [mESC_Total_RNA_Ctrl_2]=0.701350144538746
    [mESC_Total_RNA_Ctrl_3]=0.715456554372293
    [mESC_Total_RNA_cKO_1]=0.77034411793783
    [mESC_Total_RNA_cKO_2]=1
    [mESC_Total_RNA_cKO_3]=0.890419117873734
)

for sample in "${!downsample_P[@]}"; do
    input_dir=$wd/$sample/trim
    cd "$input_dir"
    samtools view -c -F 4 accepted_hits.bam > ${sample}_cal.txt
    nohup java -jar "$picard" DownsampleSam \
        I=accepted_hits.bam \
        O=${sample}.norm.bam \
        P=${downsample_P[$sample]} >> "$log_file" 2>&1 &
done
wait

# Sort BAM, generate bedGraph and bigWig files
for sample in "${!downsample_P[@]}"; do
    input_dir=$wd/$sample/trim
    cd "$input_dir"
    samtools sort ./${sample}.norm.bam -o ${sample}.norm.sort.bam
    bedtools genomecov -bga -split -ibam ./${sample}.norm.sort.bam > ${sample}.bg
    bedGraphToBigWig ${sample}.bg "$chrom_size" ${sample}.norm.bw
    rm ${sample}.bg
done

# Summarize bigWig signals and plot Pearson correlation heatmap
cd "$wd"
bw_files=()
labels=()
for sample in "${samples[@]}"; do
    bw_files+=("$wd/$sample/trim/$sample.norm.bw")
    labels+=("${sample#mESC_Total_RNA_}")   
done

nohup multiBigwigSummary BED-file \
    --bwfiles "${bw_files[@]}" \
    --BED "$region_bed" \
    -o RNAtotal1_reads_summary.npz \
    -l "${labels[@]}" \
    --outRawCounts RNAtotal1_reads_summary.txt >> "$log_file" 2>&1

nohup plotCorrelation \
    --corData RNAtotal1_reads_summary.npz \
    --corMethod pearson \
    --whatToPlot heatmap \
    --plotFile RNAtotal1_cor.pdf \
    --skipZeros --removeOutliers --plotNumbers >> "$log_file" 2>&1

# Quantify gene and repeat expression
cd "$wd"
fc_bams=()
for sample in "${samples[@]}"; do
    fc_bams+=("$wd/$sample/trim/$sample.norm.sort.bam")
done

nohup featureCounts -T 8 \
    -a "$genome_gtf" \
    -o RNA_Total1_gene.count \
    --primary -M -p -B -C -t exon -g gene_id \
    "${fc_bams[@]}" >> "$log_file" 2>&1 &

nohup featureCounts -T 16 \
    -a "$repeats_gtf" \
    -o RNA_Total1_repeats.count \
    --primary -M -p -B -C -t exon -g gene_id \
    "${fc_bams[@]}" >> "$log_file" 2>&1 &

nohup featureCounts -T 16 \
    -a "$repeats_gtf" \
    -o RNA_Total1_repeatsDup.count \
    --primary -M -p -B -C -t exon -g transcript_id \
    "${fc_bams[@]}" >> "$log_file" 2>&1 &
wait



