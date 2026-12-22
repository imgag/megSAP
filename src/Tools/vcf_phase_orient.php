<?php
/**
	@page vcf_phase_orient
*/

require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

// parse command line arguments
$parser = new ToolBase("vcf_phase_orient", "Orients and joins read-based phase blocks using statistically phased haplotypes (e.g. SHAPEIT with a reference panel).");
$parser->addInfile("in", "Single-sample VCF/VCF.GZ phased by reads (GT and PS).", false);
$parser->addInfileArray("stat", "Single-sample VCF/VCF.GZ files with statistically phased genotypes of the same sample (PS not needed), e.g. one per chromosome. Typically contain only a subset of the variants of 'in'.", false);
$parser->addOutfile("out", "Output VCF file.", false);
//optional
$parser->addInfile("sv_in", "Single-sample SV VCF/VCF.GZ phased together with 'in' (same phase sets). The same orientation is applied to it.", true);
$parser->addOutfile("sv_out", "Output SV VCF file (required if 'sv_in' is given).", true);
$parser->addInt("min_sites", "Minimum number of heterozygous variants shared with 'stat' for a block to be oriented and joined.", true, 2);
$parser->addFloat("min_frac", "Minimum fraction of shared variants that has to support the block orientation.", true, 0.8);
$parser->addInt("split_gap", "If >0, phase blocks are split at gaps between heterozygous variants of at least this size before orientation.", true, 0);
$parser->addFloat("max_cm", "If >0, joined blocks are not combined into one phase set per chromosome: a new phase set is started where consecutive joined blocks are separated by at least this genetic distance (cM). Joins across large genetic distances are unreliable. Requires 'map'.", true, 0.0);
$parser->addString("map", "Genetic map per chromosome (columns: position, chromosome, cM; header line allowed; gzipped or plain) with placeholder '[chr]' for the chromosome, e.g. 'maps/[chr].b38.gmap.gz'. Used with 'max_cm'.", true, "");
extract($parser->parse($argv));

if ($sv_in!="" && $sv_out=="") trigger_error("Parameter 'sv_out' is required if 'sv_in' is given!", E_USER_ERROR);
if ($max_cm>0 && $map=="") trigger_error("Parameter 'map' is required if 'max_cm' is given!", E_USER_ERROR);

//loads a genetic map: returns [positions, cM], sorted by position (null if the file does not exist)
function load_genetic_map($filename)
{
	if (!file_exists($filename)) return null;
	$pos = [];
	$cm = [];
	$h = gzopen2($filename, "r");
	while(!gzeof($h))
	{
		$line = trim(gzgets($h));
		if ($line=="" || $line[0]=="#") continue;
		$parts = preg_split("/\s+/", $line);
		if (count($parts)<3 || !is_numeric($parts[0]) || !is_numeric($parts[2])) continue; //header
		$pos[] = (int)$parts[0];
		$cm[] = (float)$parts[2];
	}
	gzclose($h);
	array_multisort($pos, $cm);
	return count($pos)>0 ? [$pos, $cm] : null;
}

//returns the genetic position (cM) of a position by linear interpolation (constant beyond the ends of the map)
function genetic_position($map, $p)
{
	list($pos, $cm) = $map;
	$n = count($pos);
	if ($p<=$pos[0]) return $cm[0];
	if ($p>=$pos[$n-1]) return $cm[$n-1];
	$lo = 0;
	$hi = $n-1;
	while ($hi-$lo>1)
	{
		$mid = intdiv($lo+$hi, 2);
		if ($pos[$mid]<=$p) $lo = $mid; else $hi = $mid;
	}
	return $cm[$lo] + ($cm[$hi]-$cm[$lo]) * ($p-$pos[$lo]) / ($pos[$hi]-$pos[$lo]);
}

//returns array of GT and PS of the first sample column (or null if there is no sample)
function gt_and_ps($parts)
{
	if (count($parts)<10) return [null, null, -1, -1];
	$format = explode(":", $parts[8]);
	$values = explode(":", $parts[9]);
	$i_gt = array_search("GT", $format);
	$i_ps = array_search("PS", $format);
	$gt = ($i_gt!==false && isset($values[$i_gt])) ? $values[$i_gt] : null;
	$ps = ($i_ps!==false && isset($values[$i_ps])) ? $values[$i_ps] : null;
	return [$gt, $ps, $i_gt, $i_ps];
}

//returns if the genotype is a phased heterozygous genotype that can be flipped (also multi-allelic, e.g. '1|2')
function is_flippable($gt)
{
	$alleles = explode("|", $gt);
	return count($alleles)==2 && ctype_digit($alleles[0]) && ctype_digit($alleles[1]) && $alleles[0]!=$alleles[1];
}

//flips a phased genotype (e.g. '0|1' > '1|0')
function flip_gt($gt)
{
	return implode("|", array_reverse(explode("|", $gt)));
}

//iterates over the phased heterozygous variants of the read-based VCF and assigns sub-block identifiers (identical in both passes)
class SubBlockAssigner
{
	private $last = [];
	private $index = [];
	private $split_gap;

	function __construct($split_gap)
	{
		$this->split_gap = $split_gap;
	}

	function assign($chr, $pos, $ps)
	{
		$key = $chr."\t".$ps;
		if (!isset($this->last[$key]))
		{
			$this->index[$key] = 0;
		}
		else if ($this->split_gap>0 && $pos - $this->last[$key] >= $this->split_gap)
		{
			++$this->index[$key];
		}
		$this->last[$key] = $pos;
		return $key."\t".$this->index[$key];
	}
}

//(1) load heterozygous genotypes of statistical phasing
$stat_gt = [];
foreach($stat as $stat_file)
{
	$h = gzopen2($stat_file, "r");
	while(!gzeof($h))
	{
		$line = nl_trim(gzgets($h));
		if ($line=="" || $line[0]=="#") continue;
		$parts = explode("\t", $line);
		list($gt) = gt_and_ps($parts);
		if (is_flippable($gt)) $stat_gt[$parts[0]][$parts[1]."\t".$parts[3]."\t".$parts[4]] = $gt;
	}
	gzclose($h);
}

//(2) first pass over read-based VCF: count agreement/disagreement per sub-block
$votes = []; //sub-block => [agree, flip]
$sub_first = []; //sub-block => first position
$sub_last = []; //sub-block => last position
$chr_first = []; //chromosome => first position (PS of joined block)
$assigner = new SubBlockAssigner($split_gap);
$h = gzopen2($in, "r");
while(!gzeof($h))
{
	$line = nl_trim(gzgets($h));
	if ($line=="" || $line[0]=="#") continue;
	$parts = explode("\t", $line);
	list($chr, $pos) = $parts;
	if (!isset($chr_first[$chr])) $chr_first[$chr] = $pos;

	list($gt, $ps) = gt_and_ps($parts);
	if (!is_flippable($gt) || $ps===null || $ps==".") continue;

	$sub = $assigner->assign($chr, (int)$pos, $ps);
	if (!isset($votes[$sub]))
	{
		$votes[$sub] = [0, 0];
		$sub_first[$sub] = $pos;
	}
	$sub_last[$sub] = $pos;

	$key = $pos."\t".$parts[3]."\t".$parts[4];
	if (isset($stat_gt[$chr][$key]))
	{
		++$votes[$sub][$stat_gt[$chr][$key]==$gt ? 0 : 1];
	}
}
gzclose($h);
unset($stat_gt);

//(3) decide orientation of sub-blocks
$flip = []; //sub-block => true (flip) / false (keep). Sub-blocks without decision are not joined.
foreach($votes as $sub => list($agree, $disagree))
{
	$n = $agree + $disagree;
	if ($n>=$min_sites && max($agree, $disagree)/$n >= $min_frac)
	{
		$flip[$sub] = $disagree > $agree;
	}
}

//(4) phase set of joined sub-blocks: one per chromosome (first position of the chromosome), or with 'max_cm' a new one wherever
//    a joined sub-block starts at least 'max_cm' after the end of the previous joined sub-blocks (phase set = its first position)
$joined_ps = []; //sub-block => phase set
$subs_by_chr = [];
foreach($flip as $sub => $dummy)
{
	list($chr) = explode("\t", $sub);
	$subs_by_chr[$chr][] = $sub;
}
$c_segments = 0;
foreach($subs_by_chr as $chr => $subs)
{
	$genetic_map = null;
	if ($max_cm>0)
	{
		$map_file = str_replace("[chr]", $chr, $map);
		$genetic_map = load_genetic_map($map_file);
		if ($genetic_map===null) trigger_error("Genetic map '{$map_file}' not found or empty. Joined blocks of {$chr} are not split.", E_USER_WARNING);
	}
	usort($subs, function($a, $b) use ($sub_first) { return $sub_first[$a] - $sub_first[$b]; });
	$ps = $chr_first[$chr];
	++$c_segments;
	$end = -1;
	foreach($subs as $sub)
	{
		$start = (int)$sub_first[$sub];
		if ($genetic_map!==null && $end>=0 && $start>$end && genetic_position($genetic_map, $start)-genetic_position($genetic_map, $end)>=$max_cm)
		{
			$ps = $start;
			++$c_segments;
		}
		$joined_ps[$sub] = $ps;
		$end = max($end, (int)$sub_last[$sub]);
	}
}

//(5) second pass: write output
$c_joined_kept = 0;
$c_joined_flipped = 0;
$c_unjoined = 0;
$assigner = new SubBlockAssigner($split_gap);
$h = gzopen2($in, "r");
$h_out = fopen2($out, "w");
while(!gzeof($h))
{
	$line = nl_trim(gzgets($h));
	if ($line=="") continue;
	if ($line[0]!="#")
	{
		$parts = explode("\t", $line);
		list($gt, $ps, $i_gt, $i_ps) = gt_and_ps($parts);
		if (is_flippable($gt) && $ps!==null && $ps!=".")
		{
			$chr = $parts[0];
			$sub = $assigner->assign($chr, (int)$parts[1], $ps);
			$values = explode(":", $parts[9]);
			if (isset($flip[$sub]))
			{
				if ($flip[$sub])
				{
					$values[$i_gt] = flip_gt($gt);
					++$c_joined_flipped;
				}
				else
				{
					++$c_joined_kept;
				}
				$values[$i_ps] = $joined_ps[$sub];
			}
			else
			{
				$values[$i_ps] = $sub_first[$sub];
				++$c_unjoined;
			}
			$parts[9] = implode(":", $values);
			$line = implode("\t", $parts);
		}
	}
	fwrite($h_out, $line."\n");
}
gzclose($h);
fclose($h_out);

print "Sub-blocks: ".count($votes).", oriented and joined: ".count($flip)." (in {$c_segments} phase sets)\n";
print "Phased heterozygous variants: joined (kept) {$c_joined_kept}, joined (flipped) {$c_joined_flipped}, not joined {$c_unjoined}\n";

//(6) apply the same orientation to the SV VCF
if ($sv_in!="")
{
	//sub-blocks per chromosome/phase set, sorted by start position
	$subs_by_ps = [];
	foreach($sub_first as $sub => $start)
	{
		list($chr, $ps) = explode("\t", $sub);
		$subs_by_ps[$chr."\t".$ps][] = [(int)$start, $sub];
	}
	foreach($subs_by_ps as $key => $list)
	{
		usort($list, function($a, $b) { return $a[0] - $b[0]; });
		$subs_by_ps[$key] = $list;
	}

	$c_sv_flipped = 0;
	$c_sv_joined = 0;
	$c_sv_other = 0;
	$h = gzopen2($sv_in, "r");
	$h_out = fopen2($sv_out, "w");
	while(!gzeof($h))
	{
		$line = nl_trim(gzgets($h));
		if ($line=="") continue;
		if ($line[0]!="#")
		{
			$parts = explode("\t", $line);
			list($gt, $ps, $i_gt, $i_ps) = gt_and_ps($parts);
			$chr = $parts[0];
			$key = $chr."\t".$ps;
			if (is_flippable($gt) && $ps!==null && isset($subs_by_ps[$key]))
			{
				//sub-block: last one starting at or before the SV (first one if the SV is before all of them)
				$pos = (int)$parts[1];
				$sub = $subs_by_ps[$key][0][1];
				foreach($subs_by_ps[$key] as list($start, $s))
				{
					if ($start > $pos) break;
					$sub = $s;
				}

				$values = explode(":", $parts[9]);
				if (isset($flip[$sub]))
				{
					if ($flip[$sub])
					{
						$values[$i_gt] = flip_gt($gt);
						++$c_sv_flipped;
					}
					$values[$i_ps] = $joined_ps[$sub];
					++$c_sv_joined;
				}
				else
				{
					$values[$i_ps] = $sub_first[$sub];
					++$c_sv_other;
				}
				$parts[9] = implode(":", $values);
				$line = implode("\t", $parts);
			}
		}
		fwrite($h_out, $line."\n");
	}
	gzclose($h);
	fclose($h_out);

	print "Phased SVs: joined {$c_sv_joined} (flipped {$c_sv_flipped}), not joined {$c_sv_other}\n";
}

?>
