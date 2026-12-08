<?php
/** 
	@page index_genome
*/

require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

//parse command line arguments
$parser = new ToolBase("index_genome", "Indexes a genome FASTA with the short_read_aligner setting (bwa-mem2 or minibwa) and samtools.");
$parser->addInfile("in", "FASTA file to index.", false);
$parser->addInt("threads", "Number of threads for minibwa indexing (requires OpenMP).", true, 2);
$parser->addFlag("low_mem", "Use minibwa's slower, low-memory indexing algorithm.");
$parser->addFlag("mask", "Mask false duplications in GRCh38 (see https://www.nature.com/articles/s41587-021-01158-1).");
$parser->addInfile("additional_masking_region", "BED file containing additional regions which should be masked (e.g. for targeted calling)", true);
$parser->addFlag("skip_checksum_update", "Do not update FASTA checksums to prevent problems with IGV and custom masked genomes.");
extract($parser->parse($argv));

$aligner = short_read_aligner();
if ($low_mem && $aligner!="minibwa")
{
	trigger_error("The -low_mem option requires short_read_aligner = minibwa.", E_USER_ERROR);
}
if ($threads<1)
{
	trigger_error("The -threads option must be at least 1.", E_USER_ERROR);
}
$parser->log("Short-read aligner: {$aligner}");

if ($mask || ($additional_masking_region != ""))
{
	$exclusion_bed_files = [];
	if ($mask)	
	{
		$false_duplications = $parser->tempFile("_false_duplications.bed");
		exec2("wget -O {$false_duplications} https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_GRC_exclusions.bed");
		$exclusion_bed_files[] = $false_duplications;
	}
	if ($additional_masking_region != "") $exclusion_bed_files[] = $additional_masking_region;
	
	$combined_exclusion_bed = $parser->tempFile("_exclusions.bed");
	$parser->execApptainer("ngs-bits", "BedAdd", "-in ".implode(" ", $exclusion_bed_files)." -out {$combined_exclusion_bed}", $exclusion_bed_files);
	$tmp = $parser->tempFile("_masked.fa");
	$parser->execApptainer("ngs-bits", "FastaMask", "-in {$in} -reg {$combined_exclusion_bed} -out {$tmp}", [$in]);	
	if (!$skip_checksum_update) $parser->execApptainer("ngs-bits", "FastaChecksumUpdate", "-in {$tmp} -out {$in}", [$in]);
	else $parser->moveFile($tmp, $in);
}

if ($aligner=="bwa-mem2")
{
	$suffix = trim(get_path("bwa_mem2_suffix", false));
	$parser->execApptainer("bwa-mem2", "bwa-mem2{$suffix}", "index ".escapeshellarg($in), [$in], [dirname($in)]);
}
else
{
	//minibwa indexes: <FASTA>.l2b and <FASTA>.mbw
	$index_params = "index -t {$threads}";
	if ($low_mem) $index_params .= " -l";
	$index_params .= " ".escapeshellarg($in);
	$parser->execApptainer("minibwa", "minibwa", $index_params, [$in], [dirname($in)]);
}

//samtools FAI file
$parser->execApptainer("samtools", "samtools", "faidx {$in}", [$in]);
exec2("md5sum -b {$in} > {$in}.md5");

//create samtools ref_cache
$parser->execApptainer("samtools", "seq_cache_populate.pl", "-root ".dirname($in)."/samtools_ref_cache {$in}", [$in]);

?>
