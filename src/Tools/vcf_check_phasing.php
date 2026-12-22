<?php
/**
	@page vcf_check_phasing
*/

require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

// parse command line arguments
$parser = new ToolBase("vcf_check_phasing", "Phasing statistics of a phased single-sample VCF: phased heterozygous PASS variants and phase block NG50 and, if a phased truth is given, switch, flip and Hamming errors (computed as by whatshap stats/compare 2.3) and the phase of indels relative to the neighbouring SNVs.");
$parser->addInfile("in", "Phased VCF/VCF.GZ file (GT and PS of the first sample, sorted by position).", false);
$parser->addOutfile("out", "Output TSV file with one metric per line (name, value).", false);
//optional
$parser->addInfile("truth", "Phased truth VCF/VCF.GZ of the same sample. If given, each phased heterozygous indel of 'in' that is phased in the truth is compared with the nearest phased SNV on each side in the same phase set (SNVs phased in the truth): the indel is correct if its phase relative to the SNVs is the same as in the truth.", true);
$parser->addInfile("roi", "Target region BED file. If given, only variants inside it are compared with the truth.", true);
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

//load truth: phased heterozygous biallelic variants (chr > "pos:ref:alt" > GT, followed by a tab and the phase set if it is not 0)
//as in whatshap, records at the position of the previous record are skipped, and a phased GT without PS field belongs to phase set 0
$truth_gts = [];
if ($truth!="")
{
	$prev_chr = "";
	$prev_pos = -1;
	$h = gzopen2($truth, "r");
	while(!gzeof($h))
	{
		$line = nl_trim(gzgets($h));
		if ($line=="" || $line[0]=="#") continue;
		$parts = explode("\t", $line);
		if (count($parts)<10 || !$use_chr($parts[0]) || $parts[4]=="." || strpos($parts[4], ",")!==false) continue;
		$pos = (int)$parts[1];
		if ($parts[0]==$prev_chr && $pos==$prev_pos) continue;
		$prev_chr = $parts[0];
		$prev_pos = $pos;
		$format = explode(":", $parts[8]);
		$sample = explode(":", $parts[9]);
		$gt = $sample[array_search("GT", $format)];
		if ($gt!="0|1" && $gt!="1|0") continue;
		$ps = "0";
		$i_ps = array_search("PS", $format);
		if ($i_ps!==false)
		{
			$ps = $sample[$i_ps] ?? ".";
			if ($ps=="." || $ps=="") continue;
		}
		$truth_gts[$parts[0]]["{$pos}:{$parts[3]}:{$parts[4]}"] = $ps=="0" ? $gt : "{$gt}\t{$ps}";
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

//whatshap-compatible statistics (whatshap stats/compare 2.3, considered variants as above, records at the position of the previous record are skipped)
$w = ["hets"=>0, "phased"=>0, "pairs"=>0, "switches"=>0, "long_switches"=>0, "flips"=>0, "hamming"=>0, "covered"=>0];
$block_spans = []; //spans of the non-overlapping phase blocks with at least two variants (block NG50)
$block_chrs = []; //chromosomes with phase blocks (block NG50)
$correct_spans = []; //spans of the phase blocks inside the target region, split at each switch error (correct NG50)

//processes the phase blocks of one chromosome:
//stat_blocks: phase set > positions of phased variants
//cmp_blocks: "truth phase set, phase set" > list of [position, first allele in truth, first allele] of variants phased in truth and input inside the target region
//roi_blocks: phase set > positions of phased variants inside the target region (including records at the position of the previous record)
function finish_chromosome($chr, &$stat_blocks, &$cmp_blocks, &$roi_blocks, &$w, &$block_spans, &$block_chrs, &$correct_spans)
{
	//phased variants (whatshap stats): blocks with at least two variants
	$blocks = [];
	foreach($stat_blocks as $positions)
	{
		if (count($positions)<2) continue;
		$w["phased"] += count($positions);
		$blocks[] = $positions;
	}
	//block spans: overlapping blocks are split (whatshap stats: get_nonoverlapping_blocks)
	$by_start = function($a, $b) { return $a[0] <=> $b[0]; };
	usort($blocks, $by_start);
	while (count($blocks)>0)
	{
		$block = array_shift($blocks);
		if (count($blocks)>0)
		{
			$next_start = $blocks[0][0];
			$next_end = $blocks[0][count($blocks[0])-1];
			if ($block[count($block)-1] > $next_start)
			{
				$left = [];
				$right = [];
				foreach($block as $pos)
				{
					if ($pos<$next_start) $left[] = $pos;
					else if ($pos>$next_end) $right[] = $pos;
				}
				if (count($right)>1)
				{
					$blocks[] = $right;
					usort($blocks, $by_start);
				}
				$block = $left;
				if (count($block)<2) continue;
			}
		}
		$block_spans[] = $block[count($block)-1] - $block[0];
		$block_chrs[$chr] = true;
	}

	//switch, flip and Hamming errors (whatshap compare): blocks of variants with the same phase set in truth and input (not necessarily consecutive)
	$cuts = []; //position of the second variant of each switch error
	foreach($cmp_blocks as $list)
	{
		$n = count($list);
		if ($n<2) continue;
		$w["pairs"] += $n - 1;
		$w["covered"] += $n;
		$diff = 0;
		foreach($list as $v)
		{
			if ($v[1]!=$v[2]) ++$diff;
		}
		$w["hamming"] += min($diff, $n - $diff);
		$run = 0; //consecutive switch errors: two form a flip
		for ($i=1; $i<$n; ++$i)
		{
			$switch = ($list[$i-1][1]!=$list[$i-1][2]) != ($list[$i][1]!=$list[$i][2]);
			if ($switch)
			{
				++$w["switches"];
				++$run;
				$cuts[] = $list[$i][0];
			}
			if (!$switch || $i==$n-1)
			{
				$w["flips"] += intdiv($run, 2);
				$w["long_switches"] += $run % 2;
				$run = 0;
			}
		}
	}

	//blocks inside the target region split at each switch error (correct NG50)
	sort($cuts);
	$n_cuts = count($cuts);
	foreach($roi_blocks as $positions)
	{
		sort($positions);
		$start = $positions[0];
		$prev = $positions[0];
		for ($i=1; $i<count($positions); ++$i)
		{
			$pos = $positions[$i];
			//first cut after the previous variant
			$lo = 0;
			$hi = $n_cuts;
			while ($lo<$hi)
			{
				$mid = intdiv($lo+$hi, 2);
				if ($cuts[$mid]<$prev+1) $lo = $mid + 1;
				else $hi = $mid;
			}
			if ($lo<$n_cuts && $cuts[$lo]<=$pos)
			{
				$correct_spans[] = $prev - $start;
				$start = $pos;
			}
			$prev = $pos;
		}
		$correct_spans[] = $prev - $start;
	}

	$stat_blocks = [];
	$cmp_blocks = [];
	$roi_blocks = [];
}

//returns the length at which the sum of the sorted lengths reaches half of the target length
function ng50($lengths, $target)
{
	rsort($lengths);
	$sum = 0;
	foreach($lengths as $length)
	{
		$sum += $length;
		if ($sum >= 0.5 * $target) return $length;
	}
	return 0;
}

//process input VCF chromosome by chromosome
$snvs = []; //phase set > list of [position, same phase as truth] of phased SNVs in the truth
$indels = []; //list of [position, phase set, same phase as truth] of phased indels in the truth and target region
$chr_current = "";
$chrs_done = [];
$chr_lengths = []; //from the contig lines of the header
$stat_blocks = [];
$cmp_blocks = [];
$roi_blocks = [];
$prev_pos = -1;
$h = gzopen2($in, "r");
while(!gzeof($h))
{
	$line = nl_trim(gzgets($h));
	if (starts_with($line, "##contig=<") && preg_match("/[<,]ID=([^,>]+)/", $line, $m_id) && preg_match("/[<,]length=([0-9]+)/", $line, $m_len))
	{
		$chr_lengths[$m_id[1]] = (int)$m_len[1];
	}
	if ($line=="" || $line[0]=="#") continue;
	$parts = explode("\t", $line);
	if (count($parts)<10) continue;
	list($chr, $pos, , $ref, $alt, , $filter) = $parts;
	if ($chr!=$chr_current)
	{
		check_indels($snvs, $indels, $c);
		finish_chromosome($chr_current, $stat_blocks, $cmp_blocks, $roi_blocks, $w, $block_spans, $block_chrs, $correct_spans);
		$prev_pos = -1;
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

	//whatshap-compatible statistics
	$pos_int = (int)$pos;
	$in_roi = $roi=="" || (isset($regions[$chr]) && in_regions($regions[$chr], $pos_int));
	$gt_truth = "";
	$ps_truth = "0";
	if ($truth!="")
	{
		$gt_truth = $truth_gts[$chr]["{$pos}:{$ref}:{$alt}"] ?? "";
		if (strlen($gt_truth)>3) list($gt_truth, $ps_truth) = explode("\t", $gt_truth);
	}
	if ($phased && $in_roi) $roi_blocks[$ps][] = $pos_int;
	if ($pos_int!=$prev_pos)
	{
		++$w["hets"];
		if ($phased) $stat_blocks[$ps][] = $pos_int;
		if ($phased && $in_roi && $gt_truth!="")
		{
			$gt = explode(":", $parts[9])[array_search("GT", explode(":", $parts[8]))];
			$cmp_blocks["{$ps_truth}\t{$ps}"][] = [$pos_int, $gt_truth[0], $gt[0]];
		}
	}
	$prev_pos = $pos_int;

	//phase relative to the truth
	if ($truth=="") continue;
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
finish_chromosome($chr_current, $stat_blocks, $cmp_blocks, $roi_blocks, $w, $block_spans, $block_chrs, $correct_spans);

//target lengths of block NG50 (chromosomes with phase blocks) and correct NG50 (evaluated chromosomes)
$length_sum = function($chr_list) use ($chr_lengths)
{
	$sum = 0;
	foreach($chr_list as $chr)
	{
		if (!isset($chr_lengths[$chr])) return 0;
		$sum += $chr_lengths[$chr];
	}
	return $sum;
};
$block_target = $length_sum(array_keys($block_chrs));
$correct_target = $length_sum(count($chrs)>0 ? $chrs : array_keys($chrs_done));

//write output
$pct = function($a, $b) { return $b>0 ? number_format(100.0*$a/$b, 2, ".", "") : "NA"; };
$output = [];
$output[] = "phased_PASS_hets\t{$c["het_all_phased"]}/{$c["het_all"]}";
$output[] = "phased_PASS_hets_pct\t".$pct($c["het_all_phased"], $c["het_all"]);
$output[] = "phased_PASS_SNVs\t{$c["het_snvs_phased"]}/{$c["het_snvs"]}";
$output[] = "phased_PASS_SNVs_pct\t".$pct($c["het_snvs_phased"], $c["het_snvs"]);
$output[] = "phased_PASS_indels\t{$c["het_indels_phased"]}/{$c["het_indels"]}";
$output[] = "phased_PASS_indels_pct\t".$pct($c["het_indels_phased"], $c["het_indels"]);
$output[] = "phased_hets_in_blocks\t{$w["phased"]}/{$w["hets"]}";
$output[] = "phased_hets_in_blocks_pct\t".$pct($w["phased"], $w["hets"]);
$block_ng50 = $block_target>0 ? ng50($block_spans, $block_target) : "NA";
$output[] = "block_NG50\t{$block_ng50}";
$output[] = "block_NG50_kb\t".($block_target>0 ? number_format($block_ng50/1000.0, 0, ".", "") : "NA");
if ($truth!="")
{
	$pct4 = function($a, $b) { return $b>0 ? number_format(100.0*$a/$b, 4, ".", "") : "NA"; };
	$output[] = "assessed_pairs\t{$w["pairs"]}";
	$output[] = "switches\t{$w["switches"]}";
	$output[] = "switch_rate_pct\t".$pct4($w["switches"], $w["pairs"]);
	$output[] = "long_switches\t{$w["long_switches"]}";
	$output[] = "long_switch_rate_pct\t".$pct4($w["long_switches"], $w["pairs"]);
	$output[] = "flips\t{$w["flips"]}";
	$output[] = "flip_rate_pct\t".$pct4($w["flips"], $w["pairs"]);
	$output[] = "hamming\t{$w["hamming"]}/{$w["covered"]}";
	$output[] = "hamming_rate_pct\t".$pct($w["hamming"], $w["covered"]);
	$correct_ng50 = $correct_target>0 ? ng50($correct_spans, $correct_target) : "NA";
	$output[] = "correct_NG50\t{$correct_ng50}";
	$output[] = "correct_NG50_kb\t".($correct_target>0 ? number_format($correct_ng50/1000.0, 0, ".", "") : "NA");
	foreach(["het_indels_in_truth", "het_indels_not_het_in_truth", "phased_indels_correct", "phased_indels_wrong", "phased_indels_ambiguous", "phased_indels_no_snv_neighbour"] as $key)
	{
		$output[] = "{$key}\t{$c[$key]}";
	}
	$output[] = "indels_correct_vs_SNVs_pct\t".$pct($c["phased_indels_correct"], $c["phased_indels_correct"] + $c["phased_indels_wrong"]);
}
file_put_contents($out, implode("\n", $output)."\n");

?>
