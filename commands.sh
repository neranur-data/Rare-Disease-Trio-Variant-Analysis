#!/usr/bin/env bash
# Rare Disease Trio Variant Analysis
# Reconstructed from the analysis session; run from the repository root.
# Setup (performed separately during the original analysis):
# conda create -n final -c conda-forge -c bioconda samtools bcftools snpeff -y
# conda activate final
# snpEff download -v hg19
# Recorded versions: SAMtools 1.25, BCFtools 1.25, SnpEff 5.4c, Conda 26.7.3.
# Re-running requires matching software and hg19 annotation data and overwrites results.
set -euo pipefail

mkdir -p data ref results

# 1. Download the pre-aligned trio and chromosome 8 reference.
base_url="https://zenodo.org/record/3243160/files"
for sample in father mother proband; do
  curl -fL "$base_url/mapped_reads_${sample}.bam" -o "data/mapped_reads_${sample}.bam"
done
curl -fL "$base_url/hg19_chr8.fa.gz" -o ref/hg19_chr8.fa.gz
gunzip -f ref/hg19_chr8.fa.gz
samtools faidx ref/hg19_chr8.fa

# 2. Review BAM integrity, mapping statistics, and clean the three samples.
samtools quickcheck -v data/*.bam
for sample in father mother proband; do
  input="data/mapped_reads_${sample}.bam"
  samtools index "$input"
  samtools flagstat "$input" | tee "results/${sample}_flagstat.txt"

  samtools view -b -q 20 -f 2 "$input" -o "results/${sample}.filt.bam"
  samtools sort -n "results/${sample}.filt.bam" -o "results/${sample}.nsort.bam"
  samtools fixmate -m "results/${sample}.nsort.bam" "results/${sample}.fixmate.bam"
  samtools sort "results/${sample}.fixmate.bam" -o "results/${sample}.sorted.bam"
  samtools markdup -r "results/${sample}.sorted.bam" "results/${sample}.bam"
  samtools index "results/${sample}.bam"
done
samtools quickcheck -v results/father.bam results/mother.bam results/proband.bam

# 3. Joint variant calling and site-level quality filtering.
bcftools mpileup -f ref/hg19_chr8.fa -a AD,DP \
  results/father.bam results/mother.bam results/proband.bam \
  | bcftools call -mv -Oz -o results/trio.vcf.gz

# Confirm the sample order before using genotype indices in the candidate filter.
bcftools query -l results/trio.vcf.gz
expected_samples="$(printf 'father\nmother\nproband')"
actual_samples="$(bcftools query -l results/trio.vcf.gz)"
if [[ "$actual_samples" != "$expected_samples" ]]; then
  printf 'Unexpected sample order; review before continuing.\n' >&2
  exit 1
fi

bcftools view -H results/trio.vcf.gz | wc -l
bcftools filter -i 'QUAL>=30 && INFO/DP>=10' -Oz \
  -o results/trio.filt.vcf.gz results/trio.vcf.gz
bcftools view -H results/trio.filt.vcf.gz | wc -l
bcftools stats results/trio.filt.vcf.gz > results/trio_stats.txt
grep '^SN' results/trio_stats.txt

# 4. VCF header and example records (sed keeps the pipeline safe under pipefail).
bcftools view -h results/trio.filt.vcf.gz | tail -n 5
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP[\t%GT]\n' \
  results/trio.filt.vcf.gz | sed -n '1,10p'

# 5. Functional annotation and inheritance-based candidate selection.
snpEff -Xmx4g hg19 results/trio.filt.vcf.gz > results/trio.ann.vcf
grep -m 1 '^##INFO=<ID=ANN,' results/trio.ann.vcf
bcftools view -H results/trio.ann.vcf | wc -l

# Exact genotype pattern used in the original session:
# father 0/1, mother 0/1, proband 1/1 (allele 1).
bcftools view -i 'GT[2]="1/1" && GT[0]="0/1" && GT[1]="0/1"' results/trio.ann.vcf \
  | grep -E '^#|\|HIGH\||\|MODERATE\|' > results/adaylar.vcf
bcftools view -H results/adaylar.vcf | wc -l
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/ANN\n' results/adaylar.vcf \
  | cut -d'|' -f1-4

# 6. Inspect the four HIGH-impact candidates reviewed during the project.
# Check full ANN records and sample-level GT, DP, AD.
for pos in 86385980 19819724 22570907 124154697; do
  bcftools query -i "CHROM=\"chr8\" && POS=$pos" \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP[\t%SAMPLE:%GT:%DP:%AD]\n%INFO/ANN\n' \
    results/adaylar.vcf
done
bcftools view -i 'CHROM="chr8" && POS=86385980' results/adaylar.vcf \
  -Ov -o results/CA2_candidate.vcf

# 7. Manual clinical review in gnomAD, ClinVar, dbSNP, OMIM, DECIPHER and Franklin.
# 8. IGV: Human hg19; load results/{father,mother,proband}.bam and inspect
#    chr8:86385980 (G>A), including base counts and strand distribution.
#    The figure and clinical report document this manual evaluation.
