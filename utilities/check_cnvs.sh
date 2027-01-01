


# For a segment chr1:100000-105000 in SAMPLE
bam1=/mnt/data8Ta/cbra_exomes_2026.2/output/bams/NMD28_bqsr.bam
bam2=/mnt/data8Ta/cbra_exomes_2026.2/output/bams/NMD29_bqsr.bam
bam3=/mnt/data8Ta/cbra_exomes_2026.2/output/bams/NMD30_bqsr.bam
bam4=/mnt/data8Ta/cbra_exomes_2026.2/output/bams/NMD31_bqsr.bam
bam5=/mnt/data8Ta/cbra_exomes_2026.2/output/bams/NMD35_bqsr.bam

interval=chr6:132538040-132589936

for bam in "$bam1" "$bam2" "$bam3" "$bam4" "$bam5"; do
    name=$(basename "$bam")
    printf "%s\t" "$name"
    samtools depth -a -r "$interval" "$bam" 2> >(grep -v "The index file is older than the data file" >&2) | \
    awk '{s+=$3; n++} END{if (n>0) printf "%.1f\n", s/n; else print "0.0"}'
done
