# Rare Disease Trio Variant Analysis

## Overview

An end-to-end, command-line clinical genomics case study using publicly available, pre-aligned whole-exome sequencing (WES) data from a family trio (father, mother, and affected child). The goal was to identify and prioritize a candidate variant associated with osteopetrosis under an autosomal recessive inheritance model.

The analysis is restricted to chromosome 8 of the human reference genome GRCh37 (hg19).

**Key finding:** A homozygous nonsense variant in **CA2**, NM_000067.3:c.291G>A (p.Trp97Ter), was prioritized as the strongest candidate based on inheritance, molecular consequence, population rarity, disease relevance, and read-level evidence.

## Dataset and tools

- Source: [Zenodo record 3243160](https://zenodo.org/records/3243160), accessed for this educational case study.
- Input: three pre-aligned BAM files and the matching hg19 chromosome 8 reference.
- Platform: local macOS command line using Conda.

| Tool | Version | Purpose |
| --- | --- | --- |
| Conda | 26.7.3 | Environment management |
| SAMtools | 1.25 | BAM indexing, alignment QC, filtering, duplicate removal |
| BCFtools | 1.25 | Joint variant calling, quality filtering, VCF queries |
| SnpEff | 5.4c | Functional annotation using the hg19 database |
| IGV | 2.19.8 | Visual inspection of aligned reads |

## Analysis workflow

1. Download reference and trio BAM files, verify integrity, index BAMs, and review alignment statistics.
2. Retain properly paired reads with mapping quality (MAPQ) >= 20.
3. Name-sort reads, repair mate information, coordinate-sort, remove duplicates, and re-index cleaned BAM files.
4. Perform joint variant calling using BCFtools mpileup and call, recording allele depth (AD) and read depth (DP).
5. Apply site-level filters: QUAL >= 30 and INFO/DP >= 10 (combined depth across the trio).
6. Annotate variants with SnpEff and retain records with parental genotypes 0/1, child genotype 1/1, and at least one HIGH or MODERATE annotation.
7. Prioritize candidates using gnomAD, ClinVar, dbSNP, OMIM, DECIPHER/GenCC, and Franklin.
8. Inspect the prioritized variant in IGV across all three samples.

See [commands.sh](commands.sh) for the documented computational workflow.

## Results

### Initial alignment quality

| Sample | Total reads | Mapped reads (%) | Properly paired (%) |
| --- | ---: | ---: | ---: |
| Father | 4,048,036 | 99.78 | 99.25 |
| Mother | 3,553,180 | 99.70 | 99.20 |
| Child | 4,786,432 | 99.74 | 99.21 |

### Variant filtering

| Stage | VCF records |
| --- | ---: |
| Joint variant calling | 7,937 |
| Quality filtering | 6,842 |
| Functional annotation | 6,842 |
| Inheritance and impact filtering | 25 |

Quality filtering removed 1,095 records (13.8%). Counts refer to VCF records, not necessarily distinct alternate alleles.

### Example VCF records

| GRCh37 position | REF > ALT | QUAL | INFO/DP | Father GT | Mother GT | Child GT |
| --- | --- | ---: | ---: | --- | --- | --- |
| chr8:116079 | G > A | 119.823 | 77 | 0/1 | 0/0 | 0/1 |
| chr8:116895 | A > G | 181.932 | 20 | 1/1 | 1/1 | 1/1 |
| chr8:86385980 (CA2) | G > A | 703.441 | 198 | 0/1 | 0/1 | 1/1 |

All three examples pass the quality and depth filters. The first two do not match the target recessive segregation pattern. CA2 does.

### Candidate prioritization

Four HIGH-impact candidates from the initial annotation view were reviewed:

| Gene | Observed consequence | Prioritization rationale |
| --- | --- | --- |
| **CA2** | p.Trp97Ter, stop gained | Early premature stop and established association with recessive osteopetrosis |
| LPL | p.Ser474Ter, stop gained | rs328; ClinVar benign/likely benign |
| PEBP4 | p.Asn220fs, frameshift | Last exon; established gene–disease association not demonstrated in reviewed sources |
| TBC1D31 | c.2835+1G>T, splice donor | Limited gene–disease evidence in DECIPHER/GenCC |

HIGH impact is a predicted molecular consequence, not proof of pathogenicity. Other candidates were not definitively excluded; MODERATE candidates were not individually clinically classified.

## Prioritized CA2 variant

| Field | Finding |
| --- | --- |
| Gene | CA2 (carbonic anhydrase II) |
| GRCh37 coordinate | chr8:86385980 G>A |
| Transcript | NM_000067.3 |
| Coding change | c.291G>A |
| Protein change | p.Trp97Ter (p.Trp97*) |
| dbSNP | rs1173332839 |
| SnpEff annotation | Stop gained, HIGH impact, exon 3 of 7 |
| gnomAD v2.1.1 | AC = 1; AN = 251,400; AF = 0.000003978; no homozygotes |
| OMIM | CA2: 611492; autosomal recessive osteopetrosis with renal tubular acidosis: 259730 |
| ClinVar | No clinical classification reported in the reviewed dbSNP record |
| Franklin | Automated suggestion: Likely Pathogenic (PVS1 and PM2) |

The premature stop codon predicts possible nonsense-mediated decay (NMD) and loss of function (LoF). The known CA2–osteopetrosis association, rare population frequency, and recessive inheritance support prioritization.

Franklin suggested PVS1 (very strong predicted loss-of-function evidence) and PM2 (moderate rarity evidence). ClinGen SVI guidance recommends using PM2 at supporting strength; if full PVS1 strength is independently established, PVS1 plus PM2_Supporting can also support likely pathogenicity. Clinical phenotype details were not recorded in Franklin. This is an automated suggestion, not an independently curated classification or a clinical diagnosis.

### Trio segregation and IGV evidence

| Sample | Genotype | Read depth | Reference G reads | Alternative A reads | A fraction |
| --- | --- | ---: | ---: | ---: | ---: |
| Father | 0/1 | 63 | 35 | 28 | 44.4% |
| Mother | 0/1 | 69 | 28 | 41 | 59.4% |
| Child | 1/1 | 66 | 1 | 65 | 98.5% |

The aligned reads support heterozygous parents and a homozygous-alternate child. Reverse-strand predominance was observed and is a technical limitation.

![IGV visualization of the CA2 variant across the trio](figures/IGV_CA2_Trio_Allele_Distribution.png)

*IGV visualization of chr8:86,385,980 (hg19). The read-level evidence agrees with the reported genotypes.*

## Repository structure

After adding the actual local analysis outputs, the repository will contain:

```text
.
├── README.md
├── commands.sh
├── .gitignore
├── figures/
│   └── IGV_CA2_Trio_Allele_Distribution.png
├── report/
│   └── Trio_Klinik_Rapor.pdf
└── results/
    ├── father_flagstat.txt
    ├── mother_flagstat.txt
    ├── proband_flagstat.txt
    ├── trio_stats.txt
    ├── trio.filt.vcf.gz
    ├── adaylar.vcf
    └── CA2_candidate.vcf
```

The original Turkish two-page [clinical report](report/Trio_Klinik_Rapor.pdf) is included for the course submission. Source BAMs, reference FASTA, indexes, and intermediate BAMs are not included; they can be obtained or regenerated using the documented workflow. The supplied script is a reconstruction of the analysis commands, not an independently executed validation or a complete shell history. Review its environment-specific setup before running.

## Limitations and conclusion

CA2 is the strongest prioritized candidate in this educational analysis, not a confirmed diagnosis. The investigation was limited to chromosome 8 and a homozygous autosomal recessive model; other inheritance mechanisms and variant classes were not comprehensively assessed. Annotation predictions and population rarity alone do not establish pathogenicity. Additional clinical evaluation, independent laboratory confirmation, and qualified variant interpretation are required.

## References

- [Zenodo dataset 3243160](https://zenodo.org/records/3243160)
- [gnomAD v2.1.1: CA2 variant](https://gnomad.broadinstitute.org/variant/8-86385980-G-A?dataset=gnomad_r2_1)
- [dbSNP rs1173332839](https://www.ncbi.nlm.nih.gov/snp/rs1173332839)
- [ClinVar LPL rs328](https://www.ncbi.nlm.nih.gov/clinvar/variation/1534/)
- [OMIM CA2 (611492)](https://omim.org/entry/611492) and [associated phenotype (259730)](https://omim.org/entry/259730)
- [DECIPHER](https://www.deciphergenomics.org/) and [Franklin](https://franklin.genoox.com/)
- [ClinGen SVI PM2 recommendation (2020)](https://clinicalgenome.org/site/assets/files/5182/pm2_-_svi_recommendation_-_approved_sept2020.pdf)
- [Abou Tayoun et al. (2018), PVS1 recommendations](https://pubmed.ncbi.nlm.nih.gov/30192042/)
