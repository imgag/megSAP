<?php

/** 
	@page mapping_minimap
*/

require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

// parse command line arguments
$parser = new ToolBase("mapping_minimap", "Maps reads to a reference genome using minimap2.");
$parser->addOutfile("out",  "Output file in BAM format (sorted).", false);
//optional
$parser->addString("sample", "Sample name to use in BAM header. If unset the basename of the 'out' file is used.", true, "");
$parser->addInfileArray("in_fastq",  "Input file(s) in FASTQ format.", true);
$parser->addInfileArray("in_bam", "Input BAM file(s), with modified bases information (MM ML tags).", true);
$parser->addInfileArray("in_aligned_bam", "Input BAM file(s) aligned by 'basecall_ont_run -align' (*.mod.dorado-aligned.bam). Alignment is kept, only read group, sorting, QC and output format are handled.", true);
$parser->addInfile("system",  "Processing system INI file (automatically determined from NGSD if 'sample' or 'out' is a valid processed sample name).", true);
$parser->addOutfile("local_bam", "Filename the local BAM file is written to. It can be used to speed up variant calling etc. Not created if unset.", true);
$parser->addFlag("bam_output", "Output is BAM instead of CRAM.");
$parser->addInt("threads", "Maximum number of threads used.", true, 2);
$parser->addFlag("softclip_supplements", "Use soft clipping for supplementary alignments.");
$parser->addFlag("no_qc", "Do not perform QC.");
extract($parser->parse($argv));

$bam_input = !is_null($in_bam) && (count($in_bam) > 0);
$aligned_input = !is_null($in_aligned_bam) && (count($in_aligned_bam) > 0);
$fastq_input = !is_null($in_fastq) && (count($in_fastq) > 0);
if (((int)$bam_input + (int)$aligned_input + (int)$fastq_input) != 1)
{
	trigger_error("Please specify exactly one of 'in_fastq', 'in_bam' or 'in_aligned_bam'!", E_USER_ERROR);
}

//init vars
if($sample == "") $sample = basename2($out);
$basename = dirname($out)."/".$sample;
$bam_current = $parser->tempFile(".bam", $sample);
$qcml_reads = $basename."_stats_fastq.qcML";
$qcml_map = $basename."_stats_map.qcML";


//extract processing system information from DB
$sys = load_system($system, $sample);
$genome_fasta = genome_fasta($sys['build']);
$platform = $sys['platform'];
if ($platform!="PacBio" && $platform!="ONT") trigger_error("Unsupported platform '{$platform}'! Only 'ONT' or 'PacBio' are supported!", E_USER_ERROR);
	
//set read group information
$group_props = [];
$group_props[] = "ID:{$sample}";
$group_props[] = "SM:{$sample}";
$group_props[] = "LB:{$sample}";
$group_props[] = "DT:".date("c");
$group_props[] = $platform=="PacBio" ? "PL:PACBIO" : "PL:ONT";
if(db_is_enabled("NGSD"))
{
	$db_conn = DB::getInstance("NGSD");
	$psample_info = get_processed_sample_info($db_conn, $sample, false);
	if ($psample_info!=NULL)
	{
		$group_props[] = "PM:".$psample_info['device_type'];
		$group_props[] = "en:".$psample_info['sys_name'];
	}
}

// alignment pipeline:
// BAM input available:
// samtools cat <input bams> | samtools fastq | minimap | samtools sort
// FASTQ input:
// zcat <input fastqs>                        | minimap | samtools sort

//input BAMs used for read group description and read count check
$input_bams = $bam_input ? $in_bam : ($aligned_input ? $in_aligned_bam : []);

if (count($input_bams) > 0)
{
	//get read group description (base calling) from input bams
	$rg_description = array();
	foreach ($input_bams as $bam_file) 
	{
		$tmp = get_read_group_description($bam_file);
		$rg_description = array_merge($rg_description, $tmp);	
	}
	//remove duplicates
	$rg_description = array_unique($rg_description);

	//add to '@RG' entry
	foreach ($rg_description as $description) 
	{
		$group_props[] = $description;
	}
}

$minimap_options = array_merge(
	["-a", "--MD"],
	minimap2_alignment_options($platform, $softclip_supplements),
	["-t {$threads}", "-R '@RG\\t" . implode("\\t", $group_props) . "'", $genome_fasta]
);
//include methylation
if ($bam_input) $minimap_options[] = "-y";

$pipeline = [];

if ($aligned_input)
{
	if ($platform!="ONT") trigger_error("Pre-aligned BAM input is only supported for ONT!", E_USER_ERROR);
	foreach ($in_aligned_bam as $file)
	{
		check_genome_build($file, $sys['build']);
		if (!dorado_alignment_matches($file, $softclip_supplements)) trigger_error("BAM '{$file}' was not aligned by 'dorado basecaller' with megSAP minimap2 options!", E_USER_ERROR);
	}

	//replace dorado read groups by sample read group
	list($header) = $parser->execApptainer("samtools", "samtools view", "-H {$in_aligned_bam[0]}", [$in_aligned_bam[0]], [], false, false);
	$header = array_filter($header, fn($line) => !starts_with($line, "@RG\t") && trim($line)!="");
	$header[] = "@RG\t".implode("\t", $group_props);
	$tmp_header = $parser->tempFile(".header.sam");
	file_put_contents($tmp_header, implode("\n", $header)."\n");

	//'samtools cat -h' would keep the input read groups
	$pipeline[] = ["", $parser->execApptainer("samtools", "samtools cat", implode(" ", $in_aligned_bam), $in_aligned_bam, [], true)];
	$pipeline[] = ["", $parser->execApptainer("samtools", "samtools reheader", "{$tmp_header} -", [$tmp_header], [], true)];
	$pipeline[] = ["", $parser->execApptainer("samtools", "samtools addreplacerg", "-m overwrite_all -R {$sample} -u -", [], [], true)];
}
//start from BAM input if available
elseif ($bam_input)
{
	//bam mode: convert bam with samtools fastq
	$met_tag = "";
	foreach ($in_bam as $file) 
	{
		//add methylation tag to output
		if (contains_methylation($file, 100, $sys['build']))
		{
			$met_tag = " -TMM,ML ";
			break;
		} 
	} 
	// make separate calls of samtools fastq in a subshell
	// samtools cat <aligned.bam> <unaligned.bam> creates invalid BAMs due to different headers
	$fastq_cmds = [];
	foreach ($in_bam as $file)
	{
		$command = $parser->execApptainer("samtools", "samtools", "fastq --reference {$genome_fasta} -o /dev/null {$met_tag} {$file}", [$file, $genome_fasta], [], true);
		$fastq_cmds[] = $command;
	}
	$fastq_cmds_str = implode("; ", $fastq_cmds);
	$pipeline[] =  ["", "({$fastq_cmds_str})"];	//perform mapping from STDIN
	$command = $parser->execApptainer("minimap2", "minimap2", implode(" ", $minimap_options)." - ", [genome_fasta($sys['build'])], [], true);
	$pipeline[] = ["", $command];
}
else //fastq_mode
{	
	$in_files = array();
	$in_files = array_merge($in_files, $in_fastq);
	$in_files[] = genome_fasta($sys['build']);

	//FastQ mapping
	$command = $parser->execApptainer("minimap2", "minimap2", implode(" ", $minimap_options)." ".implode(" ", $in_fastq), $in_files, [], true);
	$pipeline[] = ["", $command];
}

//sort BAM by coordinates
$tmp_for_sorting = $parser->tempFile();
$command = $parser->execApptainer("samtools", "samtools", "sort --reference {$genome_fasta} -T {$tmp_for_sorting} -m 1G -@ ".min($threads, 4)." -o {$bam_current} -", [$genome_fasta], [], true);
$pipeline[] = ["", $command];//execute 
$parser->execPipeline($pipeline, "mapping");

//create index
$parser->indexBam($bam_current, $threads);

//check for missing reads
if (count($input_bams) > 0)
{
	//get read count of input BAMs
	$rc_input_bam = 0;
	foreach ($input_bams as $bam_file) 
	{
		$rc_input_bam += get_read_count($bam_file, max(8, $threads), array("-F", "2304"), $sys['build']);
	}
	//get read count of output BAM
	$rc_output_bam = get_read_count($bam_current, max(8, $threads), array("-F", "2304"), $sys['build']);

	// get rel. difference
	$diff = floatval(abs($rc_input_bam - $rc_output_bam));
	$rel_diff = floatval($diff /(($rc_input_bam + $rc_output_bam)/2.0));

	//allow 0.01% difference between input and output 
	if ($rel_diff > 0.0001) 
	{
		trigger_error("Mapped read counts doesn't match input read counts! (Input: {$rc_input_bam} reads vs. Output: {$rc_output_bam} reads (rel. difference: ".($rel_diff*100.0)."%))", E_USER_ERROR);
	}
	else
	{
		trigger_error("Input BAMs: {$rc_input_bam} reads vs. Output BAMs: {$rc_output_bam} reads (rel. difference: ".($rel_diff*100.0)."%)", E_USER_NOTICE);
	}
}

//run mapping QC
if (!$no_qc)
{
	$in_files = array();
	$in_files[] = genome_fasta($sys["build"]);

	$params = [
		"-in $bam_current",
		"-out $qcml_map",
		"-read_qc $qcml_reads",
		"-ref ".genome_fasta($sys["build"]),
		"-build ".ngsbits_build($sys["build"]),
		"-single_end"
	];

	if (target_region_is_genome_wide($sys['target_file']))
	{
		$params[] = "-wgs";
	}
	else
	{
		$params[] = "-roi ".realpath($sys['target_file']);
		$in_files[] = $sys['target_file'];
	}
	if ($sys['build']!="GRCh38")
	{
		$params[] = "-no_cont";
	}

	$parser->execApptainer("ngs-bits", "MappingQC", implode(" ", $params), $in_files, [dirname($out)]);
}

//create CRAM/BAM in output folder
if ($bam_output)
{
	//copy BAM to final output location
	$parser->copyFile($bam_current, $out);
	$parser->copyFile($bam_current.".bai", $out.".bai");

	// check if copy was successful
	if (!file_exists($out) || filesize($bam_current) != filesize($out))
	{
		trigger_error("Error during coping BAM file! File sizes don't match!", E_USER_ERROR);
	}
}
else
{
	$out_cram = $basename.".cram";
	$parser->execTool("Tools/bam_to_cram.php", "-bam {$bam_current} -cram {$out} -build ".$sys['build']." -threads {$threads}");

	//check if conversion was successful
	compare_bam_read_count($bam_current, $out_cram, max(8, $threads), true, true, 0.0, array(), $sys['build']);
	
	//in case we re-map an old analysis with BAM output, we need to delete the BAM file
	$bam = basename2($out).".bam";
	if (file_exists($bam)) unlink($bam);
	$bai = basename2($out).".bam.bai";
	if (file_exists($bai)) unlink($bai);
}

// rename tmp BAM to allow using it for variant calling etc
if (!empty($local_bam))
{
	$parser->moveFile($bam_current, $local_bam);
	$parser->moveFile($bam_current.".bai", $local_bam.".bai");
}


?>