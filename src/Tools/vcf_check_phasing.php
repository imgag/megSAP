<?php
/**
	@page vcf_check_phasing
*/

require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

// parse command line arguments
$parser = new ToolBase("vcf_check_phasing", "Phasing statistics of a phased single-sample VCF: phased heterozygous PASS variants and, if a phased truth is given, the phase of indels relative to the neighbouring SNVs.");
$parser->addInfile("in", "Phased VCF/VCF.GZ file (GT and PS of the first sample, sorted by position).", false);
$parser->addOutfile("out", "Output TSV file with one metric per line (name, value).", false);
//optional
$parser->addInfile("truth", "Phased truth VCF/VCF.GZ of the same sample. If given, each phased heterozygous indel of 'in' that is phased in the truth is compared with the nearest phased SNV on each side in the same phase set (SNVs phased in the truth): the indel is correct if its phase relative to the SNVs is the same as in the truth.", true);
$parser->addInfile("roi", "Target region BED file. If given, only indels inside it are checked against the truth.", true);
$parser->addString("chrs", "Comma-separated list of chromosomes to evaluate. If unset, all chromosomes are evaluated.", true, "");
extract($parser->parse($argv));

//Considered variants (as in the GIAB phasing benchmark): biallelic, FILTER 'PASS' or '.', heterozygous with both alleles called. Phased means GT with '|' and a phase set.

//returns [is_het, is_phased, phase set] of the first sample of a VCF record
function genotype_info($parts)
{
	if (count($parts)<10) return [false, false, ""];
	$format = explode(":", $parts[8]);
	$sample = explode(":", $parts[9]);
	$i_gt = array_search("GT", $format);
	if ($i_gt===false || !isset($sample[$i_gt])) return [false, false, ""];
	$gt = $sample[$i_gt];
	if (!in_array($gt, ["0/1", "1/0", "0|1", "1|0"])) return [false, false, ""];
	$i_ps = array_search("PS", $format);
	$ps = ($i_ps!==false && isset($sample[$i_ps])) ? $sample[$i_ps] : ".";
	$phased = $gt[1]=="|" && $ps!="." && $ps!="";
	return [true, $phased, $phased ? $ps : ""];
}

//returns if the 1-based position is inside the (sorted, non-overlapping) regions [starts, ends] (BED coordinates)
function in_regions($regions, $pos)
{
	list($starts, $ends) = $regions;
	$lo = 0;
	$hi = count($starts) - 1;
	$idx = -1;
	while ($lo<=$hi)
	{
		$mid = intdiv($lo+$hi, 2);
		if ($starts[$mid]<$pos)
		{
			$idx = $mid;
			$lo = $mid + 1;
		}
		else
		{
			$hi = $mid - 1;
		}
	}
	return $idx>=0 && $pos<=$ends[$idx];
}

$chrs = trim($chrs)=="" ? [] : explode(",", $chrs);
$use_chr = function($chr) use ($chrs) { return count($chrs)==0 || in_array($chr, $chrs); };

//load truth: phased heterozygous biallelic variants (chr > "pos:ref:alt" > GT)
$truth_gts = [];
if ($truth!="")
{
	$h = gzopen2($truth, "r");
	while(!gzeof($h))
	{
		$line = nl_trim(gzgets($h));
		if ($line=="" || $line[0]=="#") continue;
		$parts = explode("\t", $line);
		if (count($parts)<10 || !$use_chr($parts[0]) || strpos($parts[4], ",")!==false) continue;
		$sample = explode(":", $parts[9]);
		$gt = $sample[array_search("GT", explode(":", $parts[8]))];
		if ($gt=="0|1" || $gt=="1|0") $truth_gts[$parts[0]]["{$parts[1]}:{$parts[3]}:{$parts[4]}"] = $gt;
	}
	gzclose($h);
}

//load target region (chr > [starts, ends])
$regions = [];
if ($roi!="")
{
	$tmp = [];
	foreach(file($roi, FILE_IGNORE_NEW_LINES | FILE_SKIP_EMPTY_LINES) as $line)
	{
		if ($line[0]=="#" || starts_with($line, "track") || starts_with($line, "browser")) continue;
		list($chr, $start, $end) = explode("\t", $line);
		if (!$use_chr($chr)) continue;
		$tmp[$chr][] = [(int)$start, (int)$end];
	}
	foreach($tmp as $chr => $list)
	{
		sort($list);
		//merge overlapping regions
		$starts = [];
		$ends = [];
		foreach($list as list($start, $end))
		{
			$n = count($starts);
			if ($n>0 && $start<=$ends[$n-1])
			{
				$ends[$n-1] = max($ends[$n-1], $end);
			}
			else
			{
				$starts[] = $start;
				$ends[] = $end;
			}
		}
		$regions[$chr] = [$starts, $ends];
	}
}

//counts
$c = ["het_all"=>0, "het_all_phased"=>0, "het_snvs"=>0, "het_snvs_phased"=>0, "het_indels"=>0, "het_indels_phased"=>0,
	  "het_indels_in_truth"=>0, "het_indels_not_het_in_truth"=>0, "phased_indels_correct"=>0, "phased_indels_wrong"=>0, "phased_indels_ambiguous"=>0, "phased_indels_no_snv_neighbour"=>0];

//compares the phased indels of one chromosome with the nearest phased SNVs of the same phase set
function check_indels(&$snvs, &$indels, &$c)
{
	foreach($snvs as $ps => &$list)
	{
		usort($list, function($a, $b) { return $a[0] - $b[0]; });
	}
	unset($list);
	foreach($indels as list($pos, $ps, $same))
	{
		$neighbours = [];
		if (isset($snvs[$ps]))
		{
			$list = $snvs[$ps];
			//first SNV at or right of the indel
			$lo = 0;
			$hi = count($list);
			while ($lo<$hi)
			{
				$mid = intdiv($lo+$hi, 2);
				if ($list[$mid][0]<$pos) $lo = $mid + 1;
				else $hi = $mid;
			}
			if ($lo>0) $neighbours[] = $list[$lo-1];
			if ($lo<count($list)) $neighbours[] = $list[$lo];
		}
		if (count($neighbours)==0)
		{
			++$c["phased_indels_no_snv_neighbour"];
		}
		else if (count($neighbours)==2 && $neighbours[0][1]!=$neighbours[1][1])
		{
			++$c["phased_indels_ambiguous"];
		}
		else if ($neighbours[0][1]==$same)
		{
			++$c["phased_indels_correct"];
		}
		else
		{
			++$c["phased_indels_wrong"];
		}
	}
	$snvs = [];
	$indels = [];
}

//process input VCF chromosome by chromosome
$snvs = []; //phase set > list of [position, same phase as truth] of phased SNVs in the truth
$indels = []; //list of [position, phase set, same phase as truth] of phased indels in the truth and target region
$chr_current = "";
$chrs_done = [];
$h = gzopen2($in, "r");
while(!gzeof($h))
{
	$line = nl_trim(gzgets($h));
	if ($line=="" || $line[0]=="#") continue;
	$parts = explode("\t", $line);
	if (count($parts)<10) continue;
	list($chr, $pos, , $ref, $alt, , $filter) = $parts;
	if ($chr!=$chr_current)
	{
		check_indels($snvs, $indels, $c);
		if (isset($chrs_done[$chr])) trigger_error("Input VCF is not sorted: chromosome {$chr} occurs in several blocks!", E_USER_ERROR);
		$chrs_done[$chr] = true;
		$chr_current = $chr;
	}
	if (!$use_chr($chr) || strpos($alt, ",")!==false || ($filter!="PASS" && $filter!=".")) continue;
	list($het, $phased, $ps) = genotype_info($parts);
	if (!$het) continue;

	//phased heterozygous PASS variants
	$is_snv = strlen($ref)==1 && strlen($alt)==1;
	$is_indel = strlen($ref)!=strlen($alt);
	++$c["het_all"];
	if ($phased) ++$c["het_all_phased"];
	if ($is_snv)
	{
		++$c["het_snvs"];
		if ($phased) ++$c["het_snvs_phased"];
	}
	if ($is_indel)
	{
		++$c["het_indels"];
		if ($phased) ++$c["het_indels_phased"];
	}

	//phase relative to the truth
	if ($truth=="") continue;
	$gt_truth = $truth_gts[$chr]["{$pos}:{$ref}:{$alt}"] ?? "";
	$in_roi = $roi=="" || (isset($regions[$chr]) && in_regions($regions[$chr], (int)$pos));
	if ($is_indel && $in_roi)
	{
		++$c[$gt_truth!="" ? "het_indels_in_truth" : "het_indels_not_het_in_truth"];
	}
	if (!$phased || $gt_truth=="") continue;
	$gt = explode(":", $parts[9])[array_search("GT", explode(":", $parts[8]))];
	$same = $gt==$gt_truth;
	if ($is_snv) $snvs[$ps][] = [(int)$pos, $same];
	else if ($is_indel && $in_roi) $indels[] = [(int)$pos, $ps, $same];
}
gzclose($h);
check_indels($snvs, $indels, $c);

//write output
$pct = function($a, $b) { return $b>0 ? number_format(100.0*$a/$b, 2, ".", "") : "NA"; };
$output = [];
$output[] = "phased_PASS_hets\t{$c["het_all_phased"]}/{$c["het_all"]}";
$output[] = "phased_PASS_hets_pct\t".$pct($c["het_all_phased"], $c["het_all"]);
$output[] = "phased_PASS_SNVs\t{$c["het_snvs_phased"]}/{$c["het_snvs"]}";
$output[] = "phased_PASS_SNVs_pct\t".$pct($c["het_snvs_phased"], $c["het_snvs"]);
$output[] = "phased_PASS_indels\t{$c["het_indels_phased"]}/{$c["het_indels"]}";
$output[] = "phased_PASS_indels_pct\t".$pct($c["het_indels_phased"], $c["het_indels"]);
if ($truth!="")
{
	foreach(["het_indels_in_truth", "het_indels_not_het_in_truth", "phased_indels_correct", "phased_indels_wrong", "phased_indels_ambiguous", "phased_indels_no_snv_neighbour"] as $key)
	{
		$output[] = "{$key}\t{$c[$key]}";
	}
	$output[] = "indels_correct_vs_SNVs_pct\t".$pct($c["phased_indels_correct"], $c["phased_indels_correct"] + $c["phased_indels_wrong"]);
}
file_put_contents($out, implode("\n", $output)."\n");

?>
