<?php 
/** 
	@page vc_himito
*/

require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

$parser = new ToolBase("vc_himito", "Mito variant calling with Himito.");
$parser->addInfile("bam",  "Indexed BAM/CRAM file to call variants on.", false);
$parser->addOutfile("out", "Output file in VCF.GZ format.", false);
$parser->addEnum("data_type", "Data type of the input data", false, ["pacbio", "ont-r9", "ont-r10"]);
//optional
$parser->addInt("threads", "The maximum number of threads used.", true, 1);
$parser->addString("build", "The genome build to use.", true, "GRCh38");
$parser->addString("name", "Sample name used for output VCF. If unset, BAM base name is used.", true, "");
extract($parser->parse($argv));

//init
$genome = genome_fasta($build);
$gz_output = ends_with(strtolower($out), ".vcf.gz");
if ($name=="") $name = basename2($bam);
$out = realpath2($out);

//extract chrMT
$genome_mito = $parser->tempFile("chrMT.fa");
$parser->execApptainer("samtools", "samtools faidx", "-o {$genome_mito} {$genome} chrMT", [$genome]);
$parser->execApptainer("samtools", "samtools faidx", "{$genome_mito}");

//extract MT reads
$mt_bam = $parser->tempFile("_mtDNA.bam");
$numts_bam = $parser->tempFile("_numts.bam");
$args = [];
$args[] = "--input-bam {$bam}";
$args[] = "--threads {$threads}";
$args[] = "--chromo chrMT";
$args[] = "--mt-output {$mt_bam}";
$args[] = "--numts-output {$numts_bam}";
$parser->execApptainer("Himito", "Himito filter", implode(" ", $args), [$bam]);

//denoise ONT reads
if (($data_type == "ont-r10") || ($data_type == "ont-r9"))
{
	$mt_bam_denoised = $parser->tempFile("_mtDNA.bam");
	$args = [];
	$args[] = "--input {$mt_bam}";
	$args[] = "--threads {$threads}";
	$args[] = "--output {$mt_bam_denoised}";
	$args[] = "--reference {$genome_mito}";
	$args[] = "--data-type {$data_type}";
	$args[] = "--indels";
	$parser->execApptainer("Himito", "Himito denoise", implode(" ", $args), [$bam]);
	$data_type = "ont-denoised";
}
else
{
	//PacBio data doesn't need denoising
	$mt_bam_denoised = $mt_bam;
}

//build mito graph
$mito_graph = $parser->tempFile("_mito_graph.gfa");
$args = [];
$args[] = "--input-read-path {$mt_bam_denoised}";
$args[] = "--threads {$threads}";
$args[] = "--reference-path {$genome_mito}";
$args[] = "--output {$mito_graph}";
$parser->execApptainer("Himito", "Himito build", implode(" ", $args), [$bam]);

//call variants
$mito_vcf = $parser->tempFile("_mito.vcf");
$args = [];
$args[] = "--graphfile {$mito_graph}";
$args[] = "--threads {$threads}";
$args[] = "--reference-fasta {$genome_mito}";
$args[] = "--sample-id {$name}";
$args[] = "--data-type {$data_type}";
$args[] = "--output-file {$mito_vcf}";
if ($data_type === "ont-denoised") $args[] = "--bam {$mt_bam}";

$parser->execApptainer("Himito", "Himito call", implode(" ", $args), [$bam]);


//post-processing
$pipeline = [];
$pipeline[] = ["cat", $mito_vcf];
$pipeline[] = ["sed", "'s/^chrM/chrMT/1'"];
$pipeline[] = ["", $parser->execApptainer("vcflib", "vcfallelicprimitives", "-kg", [], [], true)];
$pipeline[] = ["", $parser->execApptainer("ngs-bits", "VcfBreakMulti", "", [], [], true)];
$pipeline[] = ["", $parser->execApptainer("ngs-bits", "VcfLeftNormalize", "-stream -ref $genome", [$genome], [], true)];
if ($gz_output) 
{
	$pipeline[] = ["", $parser->execApptainer("ngs-bits", "VcfStreamSort", "", [], [], true)];
	$pipeline[] = ["", $parser->execApptainer("htslib", "bgzip", "-c -@ {$threads} > $out", [], [dirname($out)], true)];
}
else
{
	$pipeline[] = ["", $parser->execApptainer("ngs-bits", "VcfStreamSort", "-out {$out}", [], [dirname($out)], true)];
}
$parser->execPipeline($pipeline, "Himito post processing");

if ($gz_output) $parser->execApptainer("htslib", "tabix", "-f -p vcf $out", [], [dirname($out)]);

?>
