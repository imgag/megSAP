# Long-read phasing

Phasing (step `ph` of [analyze_longread.php](dna_longread_single_sample.md)) works in three stages:

1. **Read-based phase blocks:** LongPhase phases the heterozygous PASS variants: SNVs, SVs and, if the reads carry methylation tags, 5mC sites (`--disableGNN`).
   - Non-PASS variants are left out, because they are mostly false heterozygous calls that cause wrong joins of phase blocks. They are added back to the output unphased.
   - Indels are not phased by LongPhase.
2. **Optional statistical phasing (`-statistical_phasing`):** SHAPEIT4 with the 1000 Genomes reference panel orients and joins the read-based phase blocks. A join across a gap of at least 0.1 cM is split again, because such joins are often wrong.
3. **Haplotagging:** ngs-bits BamHaplotag tags the reads with the haplotype and phase set. Then it phases the remaining unphased PASS variants, mainly indels, using the alleles seen in the tagged reads. Variants that are already phased are not changed.


## Benchmark

All call sets are HG002 on GRCh38, scored against the phased GIAB v5.0q benchmark (heterozygous variants of the autosomes):
- `vcf_check_phasing` for the phased percentages and the indel check;
- `whatshap compare` (switch and flip rate, Hamming rate) and `whatshap stats` (block NG50).

The Hamming rate is computed per phase block and is weighted by the number of variants per block. *Correct NG50* is the block NG50 after splitting the blocks at every switch error.

| | wf-human-variation (ONT) | megSAP before (ONT) | megSAP new (ONT) | megSAP new + `-statistical_phasing` (ONT) | megSAP (PacBio) |
|---|---|---|---|---|---|
| Phased PASS hets | 94.21% | 92.86% | 96.81% | 96.83% | 97.43% |
| Phased PASS SNVs | 95.60% | 94.94% | 98.25% | 98.25% | 98.66% |
| Phased PASS indels | 86.27% | 81.06% | 88.63% | 88.72% | 91.82% |
| Indels wrong vs SNVs | 102 | 189 | 91 | 90 | 110 |
| Switch rate | 0.031% | 0.150% | 0.023% | 0.046% | 0.032% |
| Flip rate | 0.009% | 0.013% | 0.004% | 0.006% | 0.003% |
| Hamming rate | 0.49% | 11.26% | 1.38% | 11.01% | 2.10% |
| Block NG50 | 289 kb | 804 kb | 415 kb | 2,071 kb | 520 kb |
| Correct NG50 | 261 kb | 459 kb | 367 kb | 1,756 kb | 447 kb |

**Data:**
- **ONT:** R10.4.1, Dorado SUP v5.2.0, 42.8x, read N50 14.6 kb. All four ONT columns use the same reads.
- **PacBio:** HiFi, 31.8x.

**Pipelines:**
- **wf-human-variation:** EPI2ME, Clair3 v1.0.8, phased by whatshap.
- **megSAP before:** release 2026_06 (LongPhase v2.0.1 `phase --indels` and `haplotag`). The PacBio column uses this version too.
- **megSAP new:** currently in pull request

**Summary:**
- **Default:** for ONT, the new default phases more variants with fewer switch errors than both previous ONT pipelines. On these two data sets it is close to PacBio HiFi.
- **`-statistical_phasing`:** gives about 5x longer correct blocks. It roughly doubles the switch rate, and a few wrong joins flip long stretches (Hamming rate 11%).
- **Read length:** with reads of this length (N50 14.6 kb), read-based phase blocks stay at about 0.4 Mb. Ultra-long reads are needed for longer read-based blocks.


# Benchmark script: vcf_check_phasing

`src/Tools/vcf_check_phasing.php` computes phasing statistics of a phased single-sample VCF:

```
php src/Tools/vcf_check_phasing.php -in HG002_var.vcf.gz -out phasing.tsv \
	-truth HG002_truth_phased.vcf.gz -roi HG002_benchmark.bed -chrs chr1,chr2,...,chr22
```

It considers biallelic heterozygous variants with FILTER `PASS` or `.`. A variant counts as phased if its GT uses `|` and it has a phase set (`PS`).

| Metric | Meaning |
|---|---|
| `phased_PASS_hets_pct`, `_SNVs_pct`, `_indels_pct` | Percentage of heterozygous PASS variants (all, SNVs, indels) that are phased. |
| `phased_indels_wrong` | Phased indels whose phase relative to the neighbouring phased SNVs differs from the truth. Requires `-truth`. |
| `indels_correct_vs_SNVs_pct` | Percentage of the checked indels that are correct. Requires `-truth`. |

**How an indel is checked:** each phased heterozygous indel that is also phased in the truth (inside `-roi`) is compared with the nearest phased SNV on each side in the same phase set. Only SNVs that are phased in the truth are used. The indel is correct if its phase relative to these SNVs is the same as in the truth. This measures how well the indels are placed into the SNV-based phase blocks, independently of switch errors between the SNVs.

**Runtime:** about 20 s and 0.4 GB of memory for a genome.

