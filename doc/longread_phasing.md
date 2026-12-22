# Long-read phasing


**Contents:**
- [Implementation](#implementation)
  - [ONT phasing](#ont-phasing)
  - [PacBio phasing](#pacbio-phasing)
  - [Open issues](#open-issues)
- [Phasing benchmark](#phasing-benchmark)
  - [ONT with DeepVariant](#ont-with-deepvariant)
  - [PacBio HiFi](#pacbio-hifi)
  - [ONT with Clair3](#ont-with-clair3)
  - [ONT read length impact](#ont-read-length-impact)
  - [Multi-allelic variants (ONT)](#multi-allelic-variants-ont)
- [Benchmark script: vcf_check_phasing](#benchmark-script-vcf_check_phasing)


## Implementation

Phasing (step `ph` of [analyze_longread.php](dna_longread_single_sample.md)) uses the variant list in which multi-allelic variants are not split (`_var_raw.vcf.gz`, written by the variant calling). If it is missing (variant calling with an older megSAP version), split multi-allelic variants are merged again for phasing. After phasing, multi-allelic variants are split again: a phased genotype `1|2` becomes `1|0` and `0|1`.

Only heterozygous PASS variants are phased. Non-PASS variants are left out, because they are mostly false heterozygous calls that cause wrong joins of phase blocks. They are added back to the output unphased.

### ONT phasing

ONT phasing works in three stages:

1. **Read-based phase blocks:** LongPhase phases the SNVs, SVs and, if the reads carry methylation tags, 5mC sites (`--disableGNN`). Indels and multi-allelic variants are not phased by LongPhase.
2. **Optional statistical phasing (`-statistical_phasing`):** SHAPEIT4 with the 1000 Genomes reference panel orients and joins the read-based phase blocks. A join across a gap of at least 0.1 cM is split again, because such joins are often wrong. Multi-allelic variants are not used by SHAPEIT4, but are oriented with their block.
3. **Haplotagging:** ngs-bits BamHaplotag tags the reads with the haplotype and phase set. Then it phases the remaining unphased PASS variants, mainly indels and multi-allelic variants, using the alleles seen in the tagged reads. Variants that are already phased are not changed.

### PacBio phasing

PacBio data is phased by HiPhase alone: it phases all small variants (including indels and multi-allelic variants) together with the SVs and haplotags the reads. In the benchmark, this phases more indels with fewer flips than the ONT method (LongPhase and BamHaplotag) and gives longer correct phase blocks.

With `-statistical_phasing`, SHAPEIT4 orients and joins the HiPhase blocks as for ONT. The reads are then haplotagged by BamHaplotag, using the joined blocks. BamHaplotag also phases variants that HiPhase leaves unphased: in the benchmark 0.6% more heterozygous variants, mostly outside the GIAB benchmark regions, but with 17% more switch errors and 55% more flips. Without `-statistical_phasing`, BamHaplotag is therefore not used for PacBio.

The HiPhase license allows only data from PacBio instruments, so HiPhase is not used for ONT.

### Open issues

- https://github.com/imgag/megSAP/issues/619  DeepVariant writes all candidate ALT alleles of a site, also those not in the genotype (e.g. `0/2`, or `0/1` with two ALT alleles; about 39,000 PASS records in HG002 ONT). After splitting, the unused allele becomes a PASS record without ALT allele in the genotype (e.g. `0|0`). This does not affect the phasing or the GSvar file (these records are skipped as wildtype), but these records are in `_var.vcf.gz`. Possible fix: VcfBreakMulti skips alleles that are not in any genotype.


## Phasing benchmark

All call sets are HG002 on GRCh38, scored with `vcf_check_phasing` (see below) against the phased GIAB v5.0q benchmark (heterozygous variants of the autosomes).

The Hamming rate is computed per phase block and is weighted by the number of variants per block. *Correct NG50* is the block NG50 after splitting the blocks at every switch error.

In the table headers, *PR #608* is megSAP PR #608 with its default settings (ONT: LongPhase and BamHaplotag, PacBio: HiPhase), *+ SHAPEIT4* is with `-statistical_phasing`.

The megSAP PR #608 columns use the variant calling of the pull request (same callers and reads). There, the alleles of split multi-allelic variants are written as `0/1` instead of `./1`, so they count as heterozygous variants. The percentages of phased variants of megSAP PR #608 therefore include the alleles of multi-allelic variants, those of the other columns mostly do not.

### ONT with DeepVariant

All columns use the same reads (42.8x, read N50 14.6 kb), small variants called by megSAP with DeepVariant (`use_clair3 = false`, the megSAP default for ONT). *PR #608, DV 1.10* is PR #608 with DeepVariant 1.10 (container `1.10.0-20260318`) instead of 1.9; the other columns use DeepVariant 1.9.

| | megSAP 2026_06-86 | PR #608 | PR #608 + SHAPEIT4 | PR #608, DV 1.10 |
|---|---|---|---|---|
| Phased PASS hets | 95.10% | 97.61% | 97.63% | 97.94% |
| Phased PASS SNVs | 97.99% | 99.55% | 99.56% | 99.55% |
| Phased PASS indels | 78.83% | 88.27% | 88.35% | 90.18% |
| Indels wrong vs SNVs | 209 | 144 | 145 | 104 |
| Switch rate | 0.144% | 0.023% | 0.043% | 0.021% |
| Flip rate | 0.011% | 0.006% | 0.008% | 0.004% |
| Hamming rate | 10.62% | 1.03% | 9.94% | 1.01% |
| Block NG50 | 790 kb | 417 kb | 2,025 kb | 414 kb |
| Correct NG50 | 462 kb | 364 kb | 1,821 kb | 366 kb |

### PacBio HiFi

All columns use the same reads (31.8x). hifi-human-wgs uses its own variant calls (DeepVariant 1.10); the other megSAP columns phase megSAP DeepVariant 1.9 call sets. *PR #608* phases with HiPhase only. *LongPhase* phases PacBio with the ONT method of PR #608 (LongPhase and BamHaplotag) instead of HiPhase. *PR #608, DV 1.10* is HiPhase with DeepVariant 1.10 calls.

| | hifi-human-wgs | megSAP 2026_06-86 | PR #608 | PR #608 + SHAPEIT4 | LongPhase | PR #608, DV 1.10 |
|---|---|---|---|---|---|---|
| Phased PASS hets | 98.21% | 97.43% | 98.73% | 99.35% | 98.41% | 98.83% |
| Phased PASS SNVs | 98.37% | 98.66% | 98.99% | 99.55% | 99.40% | 99.02% |
| Phased PASS indels | 97.47% | 91.82% | 97.81% | 98.65% | 93.90% | 98.15% |
| Indels wrong vs SNVs | 91 | 110 | 129 | 134 | 252 | 109 |
| Switch rate | 0.023% | 0.032% | 0.028% | 0.054% | 0.030% | 0.023% |
| Flip rate | 0.002% | 0.003% | 0.003% | 0.008% | 0.009% | 0.003% |
| Hamming rate | 1.73% | 2.10% | 1.99% | 16.05% | 0.71% | 1.41% |
| Block NG50 | 608 kb | 520 kb | 596 kb | 2,651 kb | 405 kb | 589 kb |
| Correct NG50 | 542 kb | 447 kb | 525 kb | 2,181 kb | 354 kb | 531 kb |

The remaining difference to hifi-human-wgs comes from the variant calls: phased by HiPhase in the same way, the calls of hifi-human-wgs (DeepVariant 1.10) give fewer switch errors than those of megSAP (DeepVariant 1.9; tested on chr20). With DeepVariant 1.10, PR #608 phases more variants than hifi-human-wgs with about the same switch rate and a lower Hamming rate.

### ONT with Clair3

Same reads as for DeepVariant, small variants called by Clair3 (`use_clair3 = true`).

| | wf-human-variation | megSAP 2026_06-86 | PR #608 | PR #608 + SHAPEIT4 |
|---|---|---|---|---|
| Phased PASS hets | 94.21% | 92.86% | 96.97% | 96.99% |
| Phased PASS SNVs | 95.60% | 94.94% | 98.29% | 98.30% |
| Phased PASS indels | 86.27% | 81.06% | 90.72% | 90.80% |
| Indels wrong vs SNVs | 102 | 189 | 171 | 170 |
| Switch rate | 0.031% | 0.150% | 0.028% | 0.049% |
| Flip rate | 0.009% | 0.013% | 0.007% | 0.009% |
| Hamming rate | 0.49% | 11.26% | 1.10% | 11.63% |
| Block NG50 | 289 kb | 804 kb | 413 kb | 2,068 kb |
| Correct NG50 | 261 kb | 459 kb | 362 kb | 1,711 kb |

### ONT read length impact

ONT with standard read length (42.8x, read N50 14.6 kb) against ultra-long reads (37.5x, read N50 73.2 kb; 24.9x in reads of at least 50 kb). Both are Clair3 call sets of megSAP.

| | megSAP 2026_06-86 | | PR #608 | | PR #608 + SHAPEIT4 | |
|---|---|---|---|---|---|---|
| **Read length** | **standard** | **ultra-long** | **standard** | **ultra-long** | **standard** | **ultra-long** |
| Phased PASS hets | 92.86% | 92.34% | 96.97% | 96.38% | 96.99% | 96.38% |
| Switch rate | 0.150% | 0.021% | 0.028% | 0.017% | 0.049% | 0.017% |
| Hamming rate | 11.26% | 21.07% | 1.10% | 12.49% | 11.63% | 13.49% |
| Block NG50 | 804 kb | 86,811 kb | 413 kb | 53,111 kb | 2,068 kb | 59,331 kb |
| Correct NG50 | 459 kb | 13,329 kb | 362 kb | 13,943 kb | 1,711 kb | 14,323 kb |

With long blocks, a single remaining switch error flips a long stretch of variants, so the Hamming rate is high even at a low switch rate. For ultra-long reads, the correct NG50 is the more useful measure.

### Multi-allelic variants (ONT)

megSAP PR #608 with multi-allelic variants kept for phasing (default) against the same pull request with multi-allelic variants split for phasing (state before the multi-allelic change).
- **Kept:** the phasing input is `_var_raw.vcf.gz`; BamHaplotag phases a multi-allelic variant as a whole (e.g. `1|2`).
- **Split:** each allele of a split multi-allelic variant is phased as a separate variant, independently of the other allele.

Both phase the same variant calls.

*Multi-allelic alleles phased* counts the alleles at positions with two PASS records. *Multi-allelic alleles correct* compares each phased allele with the GIAB multi-allelic heterozygous variants (`1|2`): its phase relative to the nearest phased SNV on each side must be as in the truth (as for indels in `vcf_check_phasing`). *Same haplotype* counts the positions at which both alleles are phased on the same haplotype, which is impossible for a heterozygous variant.

| | DeepVariant: kept | DeepVariant: split | Clair3: kept | Clair3: split | ultra-long: kept | ultra-long: split |
|---|---|---|---|---|---|---|
| Phased PASS hets | 97.61% | 94.28% | 96.97% | 94.99% | 96.38% | 94.39% |
| Phased PASS SNVs | 99.55% | 99.49% | 98.29% | 98.22% | 97.53% | 97.43% |
| Phased PASS indels | 88.27% | 72.08% | 90.72% | 80.33% | 90.85% | 80.38% |
| Indels wrong vs SNVs | 144 | 113 | 171 | 104 | 145 | 81 |
| Switch rate | 0.023% | 0.022% | 0.028% | 0.022% | 0.017% | 0.012% |
| Flip rate | 0.006% | 0.005% | 0.007% | 0.005% | 0.008% | 0.005% |
| Hamming rate | 1.03% | 1.15% | 1.10% | 1.17% | 12.49% | 11.87% |
| Block NG50 | 417 kb | 419 kb | 413 kb | 414 kb | 53,111 kb | 52,643 kb |
| Correct NG50 | 364 kb | 368 kb | 362 kb | 369 kb | 13,943 kb | 17,927 kb |
| Multi-allelic alleles phased | 45.10%* | 32.43%* | 78.63% | 52.66% | 79.19% | 52.10% |
| Multi-allelic alleles correct | 99.40% | 96.19% | 99.60% | 96.67% | 99.70% | 97.63% |
| Same haplotype | 17 | 3,201 | 12 | 3,584 | 8 | 3,030 |
| Runtime of `ph` | 51 min | 50 min | 64 min | 64 min | 62 min | 62 min |
| Memory | 19.7 GB | 21.2 GB | 20.4 GB | 18.3 GB | 43.8 GB | 48.0 GB |

\* DeepVariant keeps candidate ALT alleles that are not in the genotype (e.g. `0/2`, or `0/1` with two ALT alleles; about 39,000 PASS records). After splitting, the record of the unused allele has no ALT allele in the genotype (e.g. `0|0`) and cannot be phased, but is counted here.

Keeping multi-allelic variants for phasing phases 26 percentage points more of their alleles (DeepVariant: 13), and these are more often correct (99.4-99.7% instead of 96.2-97.6%). Split alleles are phased independently, so both alleles end up on the same haplotype at about 3,000 positions.

The slightly higher switch rate of *kept* comes from positions called as multi-allelic where the GIAB benchmark has only one of the two ALT alleles, i.e. one allele is a false call. These alleles were unphased before (`./1`); now they are phased and scored. About 95-96% of them (Clair3, ultra-long) and 99% (DeepVariant) are phased correctly. All additional switch errors of *kept* are at these positions. With the long blocks of ultra-long reads, they reduce the correct NG50 (13.9 Mb instead of 17.9 Mb).

The runtime of `ph` is the same.

For PacBio, HiPhase phases the multi-allelic variants: 85.18% of their alleles are phased, 99.79% of them correctly.

**Data:**
- **ONT standard:** R10.4.1, Dorado SUP v5.2.0, 42.8x, read N50 14.6 kb.
- **ONT ultra-long:** R10.4.1, Dorado SUP, two flow cells, 37.5x, read N50 73.2 kb. Mapped and called (Clair3) by megSAP 2026_06-162. The megSAP 2026_06-86 column of this sample is that phasing run on these calls.
- **PacBio:** HiFi, 31.8x.

**Pipelines:**
- **wf-human-variation:** EPI2ME, Clair3 v1.0.8, phased by whatshap.
- **hifi-human-wgs:** PacBio HiFi-human-WGS-WDL v4.0.0: DeepVariant 1.10, HiPhase 1.7.0 (small variants and SVs phased together).
- **megSAP 2026_06-86:** megSAP release 2026_06 (2026_06-86-g89a65a7e). LongPhase v2.0.1 `phase --indels` on all variants (including non-PASS), then LongPhase `haplotag`. ONT small variants by Clair3, PacBio by DeepVariant 1.9. For the ONT DeepVariant call set, this phasing was run on the DeepVariant calls.
- **megSAP PR #608:** variant calling and phasing as described above. For ONT, LongPhase v2.1.2 `--disableGNN` on PASS variants, optional SHAPEIT4, ngs-bits BamHaplotag. For PacBio, HiPhase 1.7.0 on PASS variants and SVs, optional SHAPEIT4 (then BamHaplotag). Small variants by Clair3 or DeepVariant 1.9 as in megSAP 2026_06-86.
- **LongPhase (PacBio):** benchmark only. The ONT phasing of megSAP PR #608 (LongPhase v2.1.2 `--pb --disableGNN`) on the PacBio call set of megSAP 2026_06-86.

**Summary:**
- **ONT:** the new default phases more variants with fewer switch errors than both previous ONT pipelines, with Clair3 and with DeepVariant calls. Its Hamming rate is 1.1% (Clair3) and 1.0% (DeepVariant) instead of 11% with megSAP 2026_06-86. wf-human-variation has shorter blocks and a lower Hamming rate (0.5%).
- **PacBio:** with HiPhase, the new default phases more variants than megSAP 2026_06-86 (98.7% vs 97.4%, indels 97.8% vs 91.8%), with a lower switch rate and a lower Hamming rate (2.0% vs 2.1%), and longer correct blocks (525 kb vs 447 kb). It is close to hifi-human-wgs; the remaining difference comes from the variant calls (DeepVariant 1.9 vs 1.10). HiPhase phases more indels than LongPhase and has fewer flips.
- **Multi-allelic variants:** keeping them for phasing phases 13-27 percentage points more of their alleles, more of them correctly, and no longer puts both alleles on the same haplotype. The price is a few more switch errors at false multi-allelic calls.
- **`-statistical_phasing`:** gives about 4-5x longer correct blocks. It roughly doubles the switch rate, and a few wrong joins flip long stretches (Hamming rate 10-16%).
- **Read length:** with reads of standard length (N50 14.6 kb), read-based phase blocks stay at about 0.4 Mb. With ultra-long reads, the correct NG50 of the new default is 14 Mb (megSAP 2026_06-86: 13 Mb) at a lower switch rate. `-statistical_phasing` adds nothing there, because the read-based blocks are already long.


# Benchmark script: vcf_check_phasing

`src/Tools/vcf_check_phasing.php` computes phasing statistics of a phased single-sample VCF:

```
php src/Tools/vcf_check_phasing.php -in HG002_var.vcf.gz -out phasing.tsv \
	-truth HG002_truth_phased.vcf.gz -roi HG002_benchmark.bed -chrs chr1,chr2,...,chr22
```

It considers biallelic heterozygous variants with FILTER `PASS` or `.`. A variant counts as phased if its GT uses `|` and it has a phase set (`PS`).

**Metrics:** a *switch error* is a pair of neighbouring variants whose phase relative to each other differs from the truth. Two switch errors in a row are a *flip*: one variant is on the wrong haplotype. A *long switch* swaps the haplotypes for the rest of the block. The *Hamming distance* counts the variants on the wrong haplotype per block, so a single long switch in a long block costs many variants. *Block NG50* is the block length at which the blocks, sorted by length, cover half of the genome. *Correct NG50* does the same after cutting the blocks at every switch error.

| Metric | Meaning |
|---|---|
| `phased_PASS_hets_pct`, `_SNVs_pct`, `_indels_pct` | Percentage of heterozygous PASS variants (all, SNVs, indels) that are phased. |
| `phased_indels_wrong` | Phased indels whose phase relative to the neighbouring phased SNVs differs from the truth. Requires `-truth`. |
| `indels_correct_vs_SNVs_pct` | Percentage of the checked indels that are correct. Requires `-truth`. |
| `phased_hets_in_blocks` | Phased heterozygous variants in phase blocks with at least two variants (as `whatshap stats`). |
| `block_NG50` | Block NG50 in bp (as `whatshap stats`): overlapping blocks are split, NG50 relative to the length of the chromosomes with phase blocks (`##contig` lines of the input). |
| `assessed_pairs`, `switches`, `switch_rate_pct` | Pairs of neighbouring variants phased in the same block in input and truth, and the pairs with a switch error (as `whatshap compare`). Requires `-truth`. |
| `long_switches`, `flips` | Switch errors split into long switches and flips (two switches in a row; as `whatshap compare`). Requires `-truth`. |
| `hamming`, `hamming_rate_pct` | Blockwise Hamming distance: per block the smaller of the two haplotype assignments, summed over blocks (as `whatshap compare`). Requires `-truth`. |
| `correct_NG50` | Block NG50 inside `-roi` after splitting the blocks at every switch error, relative to the length of the evaluated chromosomes. Requires `-truth`. |

**How an indel is checked:** each phased heterozygous indel that is also phased in the truth (inside `-roi`) is compared with the nearest phased SNV on each side in the same phase set. Only SNVs that are phased in the truth are used. The indel is correct if its phase relative to these SNVs is the same as in the truth. This measures how well the indels are placed into the SNV-based phase blocks, independently of switch errors between the SNVs.

The `whatshap` metrics are computed as by whatshap 2.3 (multi-allelic records and records at the position of the previous record are skipped, blocks of the comparison are the variants with the same phase set in input and truth). For 30 call sets (22 genomes, 7 times chr20) all counts are identical to whatshap.

**Runtime:** about 30 s and 0.5 GB of memory for a genome.

