<?php 
/** 
	@page vcf_fix
	
	By default the script assumes that the input is short-read data called with freebayes.
	Additionally there are these modes:
	--mosaic_mode: Like default freebayes modes, but doesn't remove variants with genotype '0/0' instead changes them to het '0/1'
	--dragen_mode: short-read DRAGEN input; keeps AF instead of AO
	--clair3_mode: long-read Clair3 input; preserves phasing information; keeps AF instead of AO
	--deepvariant_mode: long-read DeepVariant input; keeps AF instead of AO
	
	Fixes VCF file problems produced by variant callers:
	- Merges duplicate heterozygous variants into one homozygous variant
	- Fixes 'AO' count for variants stemming from multi-allelic base variants when using freebayes (comma-separated list to single int)
	- Normalizes 'GT' to '0/1' or '1/1'
	- Removes variants with genotype '0/0'
	- Removed variants with invalid REF characters ('N', ...) 
	- Removes unused fields in INFO/FORMAT columns
*/

require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

//convert INFO data to associative array
function info_data($info)
{
	$info = explode(";", $info);
	$tmp = array();
	foreach($info as $entry)
	{
		if (!contains($entry, "="))
		{
			$tmp[$entry] = "";
		}
		else
		{
			list($key, $value) = explode("=", $entry, 2);
			$tmp[$key] = $value;
		}
	}
	
	return $tmp;
}

//convert FORMAT/SAMPLE data to associative array
function sample_data($format, $sample)
{
	global $clair3_mode;
	global $deepvariant_mode;
	
	//combine keys/values to dictionary
	$keys = explode(":", $format);
	if ($deepvariant_mode)
	{
		for($i=0; $i<count($keys); ++$i)
		{
			if ($keys[$i]=='VAF') $keys[$i] = 'AF';
		}
	}
	$tmp = array_combine($keys, explode(":", $sample));
	
	//normalize genotype string (except for long-read data)
	if(!$clair3_mode && !$deepvariant_mode)
	{
		$tmp['GT'] = strtr($tmp['GT'], array("."=>"0", "|"=>"/"));
		if ($tmp['GT']=="1/0") $tmp['GT']="0/1";
	}
	
	return $tmp;
}

//write variant
function write($h_out, $var)
{
	global $mosaic_mode;
	global $clair3_mode;
	global $dragen_mode;
	global $deepvariant_mode;
	global $format_header;
	
	$format_values = array();
	$all_wt = true;
	
	// Don't write variants with empty base info
	if ($var[0] == "" || $var[1] == "" || $var[2] == "" || $var[3] == "" || $var[4] == "")
	{
		return;
	}
	
	for ($i=9; $i < count($var); $i++) 
	{ 
		$sample = sample_data($var[8], $var[$i]);
		
		//non mosaic varaints: check that there is something else than '.' or '0'
		$gt_parts = explode("/", strtr($sample['GT'], "|", "/"));
		foreach($gt_parts as $gt_entry)
		{
			if ($gt_entry!="." && $gt_entry!="0") $all_wt = false;
		}
		//in mosaic mode keep wt variants, but change them into het variants.
		if ($all_wt && $mosaic_mode)
		{	
			$sample['GT'] = "0/1";
			$all_wt = false;
		}
		if ($all_wt) return;
		
		// create output string
		if($clair3_mode || $dragen_mode || $deepvariant_mode)
		{
			//set defaults: (some indels only contain GT column)
			if (!isset($sample['DP'])) $sample['DP'] = ".";
			if (isset($sample['AF']) && is_numeric($sample['AF']))
			{
				$sample['AF'] = number_format($sample['AF'], 3);
			}
			else if (isset($sample['AF']) && contains($sample['AF'], ",") && count(array_filter(explode(",", $sample['AF']), "is_numeric"))==count(explode(",", $sample['AF']))) //multi-allelic variants
			{
				$sample['AF'] = implode(",", array_map(function($af) { return number_format($af, 3); }, explode(",", $sample['AF'])));
			}
			else
			{
				$sample['AF'] = ".";
			}
			if (!isset($sample['GQ'])) $sample['GQ'] = ".";
			$format_values[] = $sample['GT'].":".$sample['DP'].":".$sample['AF'].":".(int)($sample['GQ']);
		}
		else
		{
			$format_values[] = $sample['GT'].":".$sample['DP'].":".(int)($sample['AO']).":".(int)($sample['GQ']);
		}
	}
	
	//skip variants with invalid reference characters
	if (!preg_match("/^[ACGT]+$/", $var[3]))
	{
		return;
	}
	
	//write base info
	fwrite($h_out, $var[0]."\t".$var[1]."\t".$var[2]."\t".$var[3]."\t".$var[4]."\t".number_format($var[5], 0, ".", "")."\t".$var[6]."\t");
	
	//write INFO
	$info = info_data($var[7]);

	if($clair3_mode || $dragen_mode || $deepvariant_mode)
	{
		$info_output = array();
		if(isset($info["F"])) $info_output[] = "F";
		if(isset($info["P"])) $info_output[] = "P";
		// write '.' if INFO column is empty
		if(count($info_output) == 0) $info_output[] = ".";
		fwrite($h_out, implode(";", $info_output)."\t");
	}
	else
	{
		fwrite($h_out, "MQM=".number_format($info['MQM'], 0, ".", "").";SAP=".number_format($info['SAP'], 0, ".", "").";SAR=".number_format($info['SAR'], 0, ".", "").";SAF=".number_format($info['SAF'], 0, ".", "").";ABP=".number_format($info['ABP'], 0, ".", "")."\t");
	}
	
	//write FORMAT/SAMPLE
	fwrite($h_out, $format_header."\t".implode("\t", $format_values)."\n");
}

//CLI handling:
$mosaic_mode = false;
$clair3_mode = false;
$dragen_mode = false;
$deepvariant_mode = false;
if ($argc==2)
{
	if ($argv[1] == "--mosaic_mode") $mosaic_mode = true;
	else if ($argv[1] == "--clair3_mode") $clair3_mode = true;	
	else if ($argv[1] == "--dragen_mode") $dragen_mode = true;
	else if ($argv[1] == "--deepvariant_mode") $deepvariant_mode = true;
	else trigger_error("Unknown command line option given: ".$argv[1], E_USER_ERROR);
}
else if ($argc>2)
{
	trigger_error("More than one command-line options given. This is not supported!", E_USER_ERROR);
}

//main loop
$format_header = "GT:DP:AO:GQ";
if ($clair3_mode || $dragen_mode || $deepvariant_mode) $format_header = "GT:DP:AF:GQ";	

$ids = array("RO","GTI","NS","SRF","NUMALT","DP","QR","SRR","SRP","PRO","EPPR","DPB","PQR","ROOR","MQMR","ODDS","AN","RPPR","PAIREDR");
$var_last = array("","","","","","","","",$format_header,"0/0:0:0:0");
$h_in = fopen2("php://stdin", "r");
$h_out = fopen2("php://stdout", "w");
while(!feof($h_in))
{
	$line = trim(fgets($h_in));
	if ($line=="") continue;
	
	//write headers
	if (starts_with($line, "#"))
	{
		//fix header numbers
		if (starts_with($line, "##INFO=<ID="))
		{
			foreach($ids as $id)
			{
				if (starts_with($line, "##INFO=<ID=$id,"))
				{
					$line = str_replace("##INFO=<ID=$id,Number=1,","##INFO=<ID=$id,Number=.,", $line);
				}
			}
		}
		
		fwrite($h_out, $line."\n");
		continue;
	}
	
	//write content
	$var = explode("\t", $line); //chr, pos, id, ref, alt, qual, filter, info, format, sample_1, ..., sample_n
	
	//same variant twice => merge
	if ($var[0]==$var_last[0] && $var[1]==$var_last[1] && $var[3]==$var_last[3] && $var[4]==$var_last[4])
	{
		for ($i=9; $i < count($var); $i++) 
		{
			$sample = sample_data($var[8], $var[$i]);
			$sample_last = sample_data($var_last[8], $var_last[$i]);
			// check if merging can be performed and determine resulting genotype
			if (count($var) <= 10)
			{
				// single sample (only merging of 0/1 and 0/1 is allowed)
				if ($sample['GT']!="0/1" || $sample_last['GT']!="0/1")
				{
					//this happens sometimes when a large variant block overlaps two target region blocks (see https://github.com/ekg/freebayes/issues/351)
					trigger_error("Error: merging same variant {$var[0]}:{$var[1]} {$var[3]}>{$var[4]} with genotypes '".$sample['GT']."' and '".$sample_last['GT']." in single sample VCF is not possible!", E_USER_WARNING);
				}
				$gt = "1/1";
			}
			else
			{
				// multisample (also allow merging of 0/0 and 1/1 of the same sample)
				if (($sample['GT']=="0/1" && $sample_last['GT']=="1/1") || 
					(!$sample['GT']=="1/1" && $sample_last['GT']=="0/1") || 
					(!$sample['GT']=="1/1" && $sample_last['GT']=="1/1"))
				{
					trigger_error("Warning: merging same variant {$var[0]}:{$var[1]} {$var[3]}>{$var[4]} with genotypes '".$sample['GT']."' and '".$sample_last['GT']." in multisample VCF is not possible!", E_USER_WARNING);
				}

				if ($sample['GT']=="0/0" && $sample_last['GT']=="0/0")
				{
					// wt
					$gt = "0/0";
				}
				else if ($sample['GT']=="0" && $sample_last['GT']=="0")
				{
					// wt
					$gt = "0/0";
				}
				else if (($sample['GT']=="0/1" && $sample_last['GT']=="0/1") || ($sample['GT']=="1/1" && $sample_last['GT']=="0/0") || ($sample['GT']=="0/0" && $sample_last['GT']=="1/1"))
				{
					// hom
					$gt = "1/1";
				}
				else
				{
					// het
					$gt = "0/1";
				}
			}
			
			$dp = $sample['DP'];
			if ($clair3_mode || $dragen_mode || $deepvariant_mode)
			{
				$af = $sample['AF'];
				if (contains($af, ",")) list($af) = explode(",", $af);
				if ($af==".") $af=0.0;
				$af_last = $sample_last['AF'];
				if (contains($af_last, ",")) list($af_last) = explode(",", $af_last);
				if ($af_last==".") $af_last=0.0;
				$af = min(1.0, floatval($af) + floatval($af_last));
			}
			else
			{
				$ao = $sample['AO'];
				if (contains($ao, ",")) list($ao) = explode(",", $ao);
				if ($ao==".") $ao=0;
				$ao_last = $sample_last['AO'];
				if (contains($ao_last, ",")) list($ao_last) = explode(",", $ao_last);
				if ($ao_last==".") $ao_last=0;
				$ao = min($dp, $ao + $ao_last);
			}
			$gq_last = $sample_last['GQ'];
			$gq = max($sample['GQ'], $gq_last);

			// determine genotype
			if ($clair3_mode || $dragen_mode || $deepvariant_mode)
			{
				$var_last[$i] = "$gt:$dp:$af:$gq";
			}
			else
			{
				$var_last[$i] = "$gt:$dp:$ao:$gq";
			}
			
		} 
		// change FORMAT column at last to prevent FORMAT/SAMPLE key<->value errors 
		$var_last[8] = $format_header;
	}
	else
	{
		write($h_out, $var_last);
		$var_last = $var;
	}
}
write($h_out, $var_last);
fclose($h_in);
fclose($h_out);

?>