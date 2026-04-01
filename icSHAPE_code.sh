wd=
thread=50
log_file=$wd/pipeline_progress.log

# dedup
input_dir=$wd/00_rawdata
output_dir=$wd/01_seqkit_dedup
mkdir -p $output_dir
cd $output_dir
ls $input_dir/*.fq.gz | while read id; do
    base=$(basename $id .fq.gz)
    output_file=$output_dir/${base}_dedup.fq.gz
    seqkit rmdup -j $thread -s $id -o $output_file 2>&1 | tee -a ${base}_dedup.log
done

# trim
input_dir=$wd/01_seqkit_dedup
output_dir=$wd/02_trim_galore
mkdir -p $output_dir
cd $output_dir
ls $input_dir/*.fq.gz | while read id
do
    base=$(basename $id .fq.gz)
    trim_galore -q 20 -j $thread \
    --clip_R1 13 \
    --phred33 --length 25 -e 0.1 --stringency 3 \
    --trim-n -o $output_dir $id 2>&1 | tee -a ${base}_trim_galore.log
done

# map2genome
input_dir=$wd/02_trim_galore
output_dir=$wd/03_map2genome
mkdir -p $output_dir
cd $output_dir
ls $input_dir/*_dedup_trimmed.fq.gz | while read id; do
base=$(basename $id _dedup_trimmed.fq.gz)
icSHAPE-pipe mapGenome \
-p $thread \
-i $id \
-o $output_dir/${base} \
-x $index \
--tool STAR \
--alignMode EndToEnd \
--noWithin 2>&1 | tee -a ${base}_map2genome.log
done


# sam2tab
input_dir=$wd/03_map2genome
output_dir=$wd/05_sam2tab_genome
mkdir -p $output_dir
cd $output_dir
ls $input_dir/*.sorted.bam | while read id; do
base=$(basename $id .sorted.bam)
icSHAPE-pipe sam2tab \
-in $id \
-out $output_dir/${base}.tab \
-sort yes 2>&1 | tee -a ${base}_sam2tab.log
done

# calcSHAPE
input_dir=$wd/05_sam2tab_genome
output_dir=$wd/06_calcSHAPE_genome
mkdir -p $output_dir
cd $output_dir
icSHAPE-pipe calcSHAPE \
-D $input_dir/v65_dm_rep1.tab,$input_dir/v65_dm_rep2.tab \
-N $input_dir/v65_n3_rep1.tab,$input_dir/v65_n3_rep2.tab \
-size $size_file \
-ijf $ijf_file \
-out $output_dir/v65.gTab \
-omc 1 -mc 1 \
-genome $genome_fa \
-bases A,T,C,G


# genSHAPEToBedGraph
input_dir=$wd/06_calcSHAPE_genome
output_dir=$wd/07_genSHAPEToBedGraph_genome
mkdir -p $output_dir
ls $input_dir/*.gTab | while read id; do
base=$(basename $id .gTab)
output_dir2=$output_dir/${base}
mkdir -p $output_dir2
cd $output_dir2
icSHAPE-pipe genSHAPEToBedGraph \
-i $id \
-c 1 \
-o $output_dir2
done
