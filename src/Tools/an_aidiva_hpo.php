<?php 
/** 
	@page an_aidiva_hpo
*/

require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");
require_once(__DIR__."/an_aidiva_common.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

$parser = new ToolBase("an_aidiva_hpo", "Ranks variants in a VCF using the phenotype-specific aiDIVA score. INFO tags in output: FINAL_AIDIVA_SCORE and AIDIVA_RANK");
$parser->addInfile("in",  "Input GSvar or GSvar.gz file annotated with aiDIVA score.", false);
$parser->addOutfile("out", "Output file in GSvar file.", false);
$parser->addString("hpo_list", "Comma-speparated list of HPO terms: HP:XXXXXX,HP:XXXXXX", false);
$parser->addInt("threads", "Number of threads to use.", true, 4);
extract($parser->parse($argv));
aidiva_check_output_path($in, $out);

//convert GSVar to input TSV
print "Creating input TSV\n";
$time_start = microtime(true);
$tsv_in = $parser->tempFile(".tsv");
$variant_keys = [];
$c_vars = aidiva_gsvar2tsv($in, $tsv_in, $variant_keys);

print "  variants count in aiDIVA input TSV: $c_vars\n";
print "  took ".time_readable(microtime(true)-$time_start)."\n";
$time_start = microtime(true);	

//run aiDIVA only if there are variants to score - no variants leads to missing aiDIVA output file
$infos = [];
if ($c_vars>0)
{
	print "Running aiDIVA\n";
	//create config file based on template
	$model = get_path("data_folder")."/dbs/aiDIVA/aiDIVA_megSAP_model.pkl.gz";
	$config = aidiva_config(repository_basedir()."/data/misc/aidiva/config_score_hpo.yaml", $model);
	
	//run aiDIVA
	$out_prefix = $parser->tempFolder()."/out";
	$hpo_arg = escapeshellarg($hpo_list);
	$parser->execApptainer("aidiva", "python3", "/opt/aidiva_local/aidiva/run_aidiva-rf.py --in_data $tsv_in --config $config --out_prefix $out_prefix --hpo_list $hpo_arg --threads $threads", [$model]);
	print "  took ".time_readable(microtime(true)-$time_start)."\n";
	$time_start = microtime(true);
	
	//get aiDIVA infos from output TSV
	print "Excracting aiDIVA scores from output TSV\n";
	$infos = aidiva_results("{$out_prefix}_result_filtered_aidiva-rf.tsv", ['FINAL_AIDIVA_SCORE', 'AIDIVA_RANK']);
	print "  took ".time_readable(microtime(true)-$time_start)."\n";
	$time_start = microtime(true);
}

//annotate AIDIVA infos to GSvar
print "Annotating input GSvar\n";
$ho = fopen($out, "w");
$h = gzopen2($in, "r");
while(!gzeof($h))
{
	$line = nl_trim(gzgets($h));
	if ($line=="") continue;
	
	$parts = explode("\t", $line);
	
	//header
	if($line[0]=="#")
	{
		if (!starts_with($line, "##"))
		{
			$index_score = array_search("aiDIVA_final", $parts);
			if ($index_score===false)
			{
				$line .= "\taiDIVA_final";
			}
			$index_rank = array_search("aiDIVA_rank", $parts);
			if ($index_rank===false)
			{
				$line .= "\taiDIVA_rank";
			}
		}
		fputs($ho, $line."\n");
		continue;
	}
	
	//get rank and score
	$score = "";
	$rank = "";
	list($chr, $start, $end, $ref, $obs) = $parts;
	$tag = "{$chr}_{$start}_{$ref}_{$obs}";
	if (isset($variant_keys[$tag])) $tag = $variant_keys[$tag];
	if (isset($infos[$tag]))
	{
		$score = number_format($infos[$tag]['FINAL_AIDIVA_SCORE'], 3);
		$rank = (int)$infos[$tag]['AIDIVA_RANK'];
	}
	
	//add rank and score
	if ($index_score===false)
	{
		$parts[] = $score;
	}
	else
	{
		$parts[$index_score] = $score;
	}
	if ($index_rank===false)
	{
		$parts[] = $rank;
	}
	else
	{
		$parts[$index_rank] = $rank;
	}
	fputs($ho, implode("\t", $parts)."\n");
}
gzclose($h);
fclose($ho);
print "  took ".time_readable(microtime(true)-$time_start)."\n";

?>
