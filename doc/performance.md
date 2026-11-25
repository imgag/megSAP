# megSAP benchmarks for germline pipelines

All benchmarks are perfomed with the megSAP release [2026_06](https://github.com/imgag/megSAP/releases/tag/2026_06).  
As reference genome GRCh38 with decoy chromosomes, without ALT chromosomes and with [masked false duplications](https://www.nature.com/articles/s41587-021-01158-1) was used.

## Small variants benchmark

All small variant benchmarks are done on the GIAB reference sample NA24385/HG002 using the [gold-standard variant list v5.0q](https://42basepairs.com/browse/web/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q).  
The analyses were performed with the short-read and long-read single sample pipelines.

Sensitivity, positive predictive value (PPV) and genotyping accuracy were measured using our [validation tool](https://github.com/imgag/megSAP/blob/master/src/Auxilary/validate_small_variants.php).

<!--- TODO: sample names --->

The following data was used for the benchmark:

<table>
	<tr>
		<th>Type</th>
		<th>DNA Fragmentation</th>
		<th>Kit</th>
		<th>Sequencer</th>
		<th>Mean depth</th>
		<th>Mean insert size / N50</th>
	</tr>
	<tr>
		<td>short-read illumina WES</td>
		<td>Covaris</td>
		<td>Twist custom exome kit (Core, RefSeq, Mito and custom content)</td>
		<td>NovaSeq X Plus - 2x158bp PE</td>
		<td>101.1</td>
		<td>304.4</td>
	</tr>
	<tr>
		<td>short-read illumina WGS</td>
		<td>Covaris</td>
		<td>Illumina TruSeq DNA PCR-Free</td>
		<td>NovaSeq 6000 - 2x159bp PE</td>
		<td>42.6</td>
		<td>377.3</td>
	</tr>
	<tr>
		<td>short-read AXELIOS1 WGS</td>
		<td>Enzymatic</td>
		<td>WGS - Roche AXELIOS 1 (WGS_AXELIOS_1)</td>
		<td>AXELIOS 1</td>
		<td>64.6</td>
		<td>233</td>
	</tr>
	<tr>
		<td>long-read ONT WGS</td>
		<td>-</td>
		<td>Oxford Nanopore Tech. Ligation Sequencing Kit V14e (SQK-LSK114)</td>
		<td>PromethION P24</td>
		<td>44.3</td>
		<td>14642</td>
	</tr>
	<tr>
		<td>long-read PacBio WGS</td>
		<td>-</td>
		<td>LongRead Sequencing with PacBio (LR-PB-highcov)</td>
		<td>Revio</td>
		<td>38.0</td>
		<td>16985</td>
	</tr>
</table>

The benchmarks were performed on the GIAB high-confidence region:

<table>
	<tr>
		<th rowspan=2>Test</th>
		<th colspan=3>SNV</th>
		<th colspan=3>InDel</th>
	</tr>
	<tr>
		<th>sensitivity</th>
		<th>PPV</th>
		<th>genotyping</th>
		<th>sensitivity</th>
		<th>PPV</th>
		<th>genotyping</th>
	</tr>
	<tr>
		<td>short-read illumina WGS (DRAGEN 4.4)</td>
		<td>0.9806</td>
        <td>0.9973</td>
        <td>0.9986</td>
        <td>0.9434</td>
        <td>0.9376</td>
        <td>0.9911</td>
	</tr>
	<tr>
		<td>short-read WGS (bwa-mem2, DeepVariant 1.9)</td>
		<td>0.9794</td>
        <td>0.9758</td>
        <td>0.9987</td>
        <td>0.9155</td>
        <td>0.9302</td>
        <td>0.9931</td>
	</tr>
	<tr>
		<td>short-read AXELIOS1 WGS (DeepVariant v1.9)</td>
		<td>0.9884</td>
        <td>0.9757</td>
        <td>0.9988</td>
        <td>0.9491</td>
        <td>0.9245</td>
        <td>0.9936</td>
	</tr>
	<tr>
		<td>short-read AXELIOS1 WGS (DeepVariant v1.9, 40x)</td>
		<td>0.9880</td>
        <td>0.9755</td>
        <td>0.9987</td>
        <td>0.9412</td>
        <td>0.9224</td>
        <td>0.9898</td>
	</tr>
	<tr>
		<td>long-read ONT WGS (HAC6.0, minimap2, DeepVariant v1.9)</td>
		<td>0.9858</td>
        <td>0.9747</td>
        <td>0.9986</td>
        <td>0.7094</td>
        <td>0.8535</td>
        <td>0.9498</td>
	</tr>
	<tr>
		<td>long-read ONT WGS (SUP5.2, minimap2, DeepVariant v1.9)</td>
		<td>0.9884</td>
        <td>0.9656</td>
        <td>0.9985</td>
        <td>0.7512</td>
        <td>0.8118</td>
        <td>0.9543</td>
	</tr>
	<tr>
		<td>long-read PacBio WGS (minimap2, DeepVariant v1.9)</td>
		<td>0.9962</td>
        <td>0.9747</td>
        <td>0.9991</td>
        <td>0.9707</td>
        <td>0.9559</td>
        <td>0.9937</td>
	</tr>
	<tr>
		<td>long-read PacBio WGS (minimap2, DeepVariant v1.9, 20x)</td>
		<td>0.9945</td>
        <td>0.9741</td>
        <td>0.9987</td>
        <td>0.9440</td>
        <td>0.9318</td>
        <td>0.9830</td>
	</tr>
</table>

	
## Small variants benchmark - coding region

To allow a comparison of WES, WGS and lrGS independent of the coverage, we also perfomed a benchmark without depth cutoff on the coding region of all protein-coding genes padded by two bases to include the consensus splice sites.

<table>
	<tr>
		<th rowspan=2>Test</th>
		<th colspan=3>SNV</th>
		<th colspan=3>InDel</th>
	</tr>
	<tr>
		<th>sensitivity</th>
		<th>PPV</th>
		<th>genotyping</th>
		<th>sensitivity</th>
		<th>PPV</th>
		<th>genotyping</th>
	</tr>
	<tr>
		<td>short-read illumina WES (DRAGEN 4.4)</td>
		<td>0.9671</td>
        <td>0.9903</td>
        <td>0.9971</td>
        <td>0.9032</td>
        <td>0.9128</td>
        <td>0.9742</td>
	</tr>
	<tr>
		<td>short-read illumina WES (bwa-mem2, DeepVariant 1.9)</td>
        <td>0.9739</td>
        <td>0.9557</td>
        <td>0.9954</td>
        <td>0.8743</td>
        <td>0.8728</td>
        <td>0.9753</td>
	</tr>
	<tr>
		<td>short-read illumina WGS (DRAGEN 4.4)</td>
		<td>0.9812</td>
        <td>0.9946</td>
        <td>0.9981</td>
        <td>0.9503</td>
        <td>0.9238</td>
        <td>0.9931</td>
	</tr>
	<tr>
		<td>short-read illumina WGS (bwa-mem2, DeepVariant 1.9)</td>
		<td>0.9824</td>
        <td>0.9707</td>
        <td>0.9970</td>
        <td>0.9425</td>
        <td>0.9081</td>
        <td>0.9931</td>
	</tr>
	<tr>
		<td>short-read AXELIOS1 WGS (DeepVariant 1.9)</td>
		<td>0.9949</td>
        <td>0.9826</td>
        <td>0.9985</td>
        <td>0.9556</td>
        <td>0.9183</td>
        <td>0.9945</td>
	</tr>
	<tr>
		<td>short-read AXELIOS1 WGS (DeepVariant 1.9, 40x)</td>
		<td>0.9944</td>
        <td>0.9822</td>
        <td>0.9984</td>
        <td>0.9464</td>
        <td>0.9141</td>
        <td>0.9890</td>
	</tr>
	<tr>
		<td>long-read ONT WGS (HAC6.0, minimap2, DeepVariant v1.9)</td>
		<td>0.9940</td>
        <td>0.9843</td>
        <td>0.9985</td>
        <td>0.8915</td>
        <td>0.9179</td>
        <td>0.9853</td>
	</tr>
	<tr>
		<td>long-read ONT WGS (SUP5.2, minimap2, DeepVariant v1.9)</td>
		<td>0.9953</td>
        <td>0.9559</td>
        <td>0.9984</td>
        <td>0.8993</td>
        <td>0.8557</td>
        <td>0.9898</td>
	</tr>
	<tr>
		<td>long-read PacBio WGS (minimap2, DeepVariant v1.9)</td>
		<td>0.9962</td>
        <td>0.9835</td>
        <td>0.9985</td>
        <td>0.9908</td>
        <td>0.9768</td>
        <td>0.9974</td>
	</tr>
	<tr>
		<td>long-read PacBio WGS (minimap2, DeepVariant v1.9, 20x)</td>
		<td>0.9908</td>
        <td>0.9817</td>
        <td>0.9976</td>
        <td>0.9686</td>
        <td>0.9598</td>
        <td>0.9879</td>
	</tr>
</table>


## Structural variant calling benchmarks

All structural variant benchmarks are done on the GIAB reference sample NA24385/HG002 using the [gold-standard variant list v5.0q](https://42basepairs.com/browse/web/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q).  
The analyses were performed with the short-read and long-read single sample pipelines.

samples: see [Small variants benchmark](#Small-variants-benchmark)

Sensitivity and positive predictive value (PPV) were measured using [Hap-Eval](https://github.com/Sentieon/hap-eval).

<table>
	<tr>
		<th>Test</th>
		<th>coverage</th>
		<th>sensitivity</th>
		<th>PPV</th>
	</tr>
	<tr>
		<td>short-read illumina WGS (Manta 1.6.0)</td>
		<td>42.6</td>
		<td>0.3650</td>
		<td>0.9656</td>
	</tr>
	<tr>
		<td>short-read illumina WGS (DRAGEN 4.4)</td>
		<td>42.6</td>
		<td>0.6453</td>
		<td>0.9473</td>
	</tr>
	<tr>
		<td>ONT long-read WGS (HAC6.0, minimap2, Sniffles 2.7)</td>
		<td>44.3</td>
		<td>0.8985</td>
		<td>0.9635</td>
	</tr>
	<tr>
		<td>ONT long-read WGS (SUP5.2, minimap2, Sniffles 2.7)</td>
		<td>44.3</td>
		<td>0.9031</td>
		<td>0.9652</td>
	</tr>
	<tr>
		<td>PacBio long-read WGS (minimap2, SawFish 2)</td>
		<td>38.0</td>
		<td>0.9588</td>
		<td>0.9807</td>
	</tr>
	<tr>
		<td>PacBio long-read WGS (minimap2, SawFish 2, 20x)</td>
		<td>20.0</td>
		<td>0.9542</td>
		<td>0.9813</td>
	</tr>
</table>
