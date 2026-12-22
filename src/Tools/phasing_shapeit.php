<?php
/**
	@page phasing_shapeit
*/

require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

// parse command line arguments
$parser = new ToolBase("phasing_shapeit", "Statistical phasing of read-based phase blocks: SHAPEIT4 (using the read-based phase sets) with a reference panel per autosome, then orientation and joining of the read-based blocks (see vcf_phase_orient).");
$parser->addInfile("in", "Single-sample VCF/VCF.GZ phased by reads (GT and PS).", false);
$parser->addOutfile("out", "Output VCF file.", false);
//optional
$parser->addInfile("sv_in", "Single-sample SV VCF/VCF.GZ phased together with 'in'. The same orientation is applied to it.", true);
$parser->addOutfile("sv_out", "Output SV VCF file (required if 'sv_in' is given).", true);
$parser->addString("chrs", "Comma-separated list of chromosomes to phase statistically. Other chromosomes keep the read-based phasing.", true, "chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22");
$parser->addString("shapeit_args", "Additional SHAPEIT4 arguments.", true, "--use-PS 0.0001 --sequencing --mcmc-iterations 10b,1p,1b,1p,1b,1p,10m");
$parser->addFloat("max_cm", "If >0, joined blocks are split into several phase sets where consecutive blocks are separated by at least this genetic distance (cM), see vcf_phase_orient.", true, 0.0);
$parser->addInt("threads", "The maximum number of threads used. Chromosomes are phased in parallel, one thread each (several if there are more threads than chromosomes).", true, 1);
extract($parser->parse($argv));

//reference panel and genetic maps (placeholder '[chr]' for the chromosome)
$panel_pattern = get_path("phasing_shapeit_panel", false);
$map_pattern = get_path("phasing_shapeit_map", false);
if ($panel_pattern=="" || $map_pattern=="") trigger_error("Statistical phasing requires 'phasing_shapeit_panel' and 'phasing_shapeit_map' in the settings!", E_USER_ERROR);

//(1) write one SHAPEIT target VCF per chromosome: GT and PS only, genotypes with missing alleles (e.g. './1') and multi-allelic variants are skipped
$chrs = explode(",", $chrs);
$targets = [];
$handles = [];
$header = "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n";
$h = gzopen2($in, "r");
while(!gzeof($h))
{
	$line = nl_trim(gzgets($h));
	if ($line=="" || starts_with($line, "##")) continue;
	$parts = explode("\t", $line);
	if (starts_with($line, "#CHROM"))
	{
		$header .= implode("\t", array_slice($parts, 0, 10))."\n";
		continue;
	}
	$chr = $parts[0];
	if (!in_array($chr, $chrs) || count($parts)<10) continue;

	$format = explode(":", $parts[8]);
	$values = explode(":", $parts[9]);
	$i_gt = array_search("GT", $format);
	$i_ps = array_search("PS", $format);
	if ($i_gt===false || !isset($values[$i_gt]) || contains($values[$i_gt], ".") || contains($parts[4], ",")) continue;
	$gt = $values[$i_gt];
	$ps = ($i_ps!==false && isset($values[$i_ps])) ? $values[$i_ps] : ".";

	if (!isset($handles[$chr]))
	{
		$targets[$chr] = $parser->tempFile("_target_{$chr}.vcf");
		$handles[$chr] = fopen2($targets[$chr], "w");
		fwrite($handles[$chr], $header);
	}
	fwrite($handles[$chr], implode("\t", array_slice($parts, 0, 7))."\t.\t".($ps=="." ? "GT\t{$gt}" : "GT:PS\t{$gt}:{$ps}")."\n");
}
gzclose($h);
foreach($handles as $handle) fclose($handle);

//(2) SHAPEIT4 per chromosome, chromosomes in parallel (SHAPEIT4 hardly gets faster with more threads per chromosome)
$stat_files = [];
$jobs = [];
foreach($targets as $chr => $target)
{
	$panel = str_replace("[chr]", $chr, $panel_pattern);
	$map = str_replace("[chr]", $chr, $map_pattern);
	if (!file_exists($panel) || !file_exists($map))
	{
		trigger_error("Reference panel '{$panel}' or genetic map '{$map}' not found. Skipping statistical phasing of {$chr}.", E_USER_WARNING);
		continue;
	}

	$parser->execApptainer("htslib", "bgzip", "-f {$target}", [], [dirname($target)]);
	$target = $target.".gz";
	$parser->execApptainer("htslib", "tabix", "-f -p vcf {$target}", [], [dirname($target)]);

	$stat_file = $parser->tempFile("_shapeit_{$chr}.vcf.gz");
	$shapeit_log = $parser->tempFile("_shapeit_{$chr}.log");
	$jobs[$chr] = [$target, $panel, $map, $stat_file, $shapeit_log, filesize($target)];
	$stat_files[] = $stat_file;
}
if (count($jobs)>0)
{
	//largest chromosomes first, so the small ones fill up the remaining threads at the end
	uasort($jobs, function($a, $b) { return $b[5] - $a[5]; });
	$n_parallel = max(1, min($threads, count($jobs)));
	$threads_per_job = max(1, intdiv($threads, $n_parallel));
	$commands = [];
	foreach($jobs as $chr => list($target, $panel, $map, $stat_file, $shapeit_log))
	{
		//screen output of SHAPEIT is written to a file (pipes of parallel jobs are only read after the job has finished)
		$command = $parser->execApptainer("shapeit4", "shapeit4.2", "--input {$target} --reference {$panel} --map {$map} --region {$chr} --thread {$threads_per_job} --output {$stat_file} --log {$shapeit_log} {$shapeit_args}", [$target, $panel, $map], [dirname($stat_file)], true);
		$commands[] = ["shapeit_{$chr}", "{$command} > {$shapeit_log}.stdout 2>&1"];
	}
	$result = $parser->execParallel($commands, $n_parallel, true, false, false);
	$failed = array_map(function($job_id) { return substr($job_id, 0, strrpos($job_id, "_")); }, $result["jobs_failed"]); //job ID is name + "_" + random string

	//check output (failed jobs only cause a warning in execParallel)
	$errors = [];
	foreach($jobs as $chr => list($target, $panel, $map, $stat_file, $shapeit_log))
	{
		if (!in_array("shapeit_{$chr}", $failed) && file_exists($stat_file) && filesize($stat_file)>0) continue;
		$output = file_exists("{$shapeit_log}.stdout") ? array_slice(file("{$shapeit_log}.stdout", FILE_IGNORE_NEW_LINES), -10) : [];
		$errors[] = "{$chr}:\n".implode("\n", $output);
	}
	if (count($errors)>0) trigger_error("SHAPEIT4 failed for ".count($errors)." chromosome(s):\n".implode("\n", $errors), E_USER_ERROR);
}

//(3) orient and join read-based phase blocks
$args = ["-in {$in}", "-out {$out}"];
if (count($stat_files)>0)
{
	$args[] = "-stat ".implode(" ", $stat_files);
}
else
{
	//nothing phased statistically: orientation tool still normalizes the output (no block is joined)
	$empty = $parser->tempFile("_empty.vcf");
	file_put_contents($empty, $header);
	$args[] = "-stat {$empty}";
}
if ($sv_in!="") $args[] = "-sv_in {$sv_in} -sv_out {$sv_out}";
if ($max_cm>0) $args[] = "-max_cm {$max_cm} -map '{$map_pattern}'";
$parser->execTool("Tools/vcf_phase_orient.php", implode(" ", $args));

?>
