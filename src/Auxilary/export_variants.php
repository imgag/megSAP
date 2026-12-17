<?php
/** 
	@page export_variants 
*/

require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

//parse command line arguments
$parser = new ToolBase("export_variants", "Exports variants for a set of samples and regions.");
$parser->addInfile("samples", "Processed sample names file (one name per line).", false);
$parser->addInfile("roi", "BED file with target region.", false);
$parser->addOutfile("out_base", "Output base name (sample name is appended).", false);
$parser->addFlag("vcf_mode",  "The 'samples' file contains VCF.GZ file names instead of sample names.");
extract($parser->parse($argv));

//determine output folder
$out_folder = dirname(realpath2($out_base."bla"))."/";
print "out_folder: $out_folder\n";

//determine input VCFs from processed samples
$vcfs = array();
if ($vcf_mode)
{
	$tmp = file($samples);
	for($i=0; $i<count($tmp); ++$i)
	{
		$vcf = trim($tmp[$i]);
		if ($vcf=="" || $vcf[0]=="") continue;
		
		if (!file_exists($vcf))
		{
			print "Notice: Skipping VCF file because it does not exist: {$vcf}\n";
			continue;
		}
		
		$vcfs[basename2($vcf)] = $vcf;
	}
}
else
{
	print "\n";
	print "determining input VCFs for processed samples...\n";
	$db = DB::getInstance("NGSD");
	$samples = file($samples);
	foreach($samples as $ps)
	{
		$ps = trim($ps);
		if ($ps=="" || $ps[0]=="#") continue;
		
		$ps = explode("\t", $ps)[0];
		$info = get_processed_sample_info($db, $ps, false);
		if (is_null($info))
		{
			print "Notice: Skipping processed sample {$ps} - not found in NGSD!\n";
			continue;
		}
		
		$vcf = $info['ps_folder']."/".$info['ps_name']."_var.vcf.gz";
		if (!file_exists($vcf))
		{
			print "Notice: Skipping processed sample {$ps} - VCF not found: {$vcf}\n";
			continue;
		}
		
		$vcfs[$ps] = $vcf;
	}
}

//merge variants from VCF files
print "\n";
$vcfs_extracted = [];
print "extracting variants from ".count($vcfs)." VCFs...\n";
foreach($vcfs as $ps => $vcf)
{
	$out = realpath2($out_base."_{$ps}.vcf");
	print "  $vcf > ".basename($out)."\n";
	$parser->execApptainer("ngs-bits", "VcfFilter", "-in $vcf -reg $roi -out $out", [$vcf, $roi], [$out_folder]);
	
	$vcfs_extracted[] = $out;
}

print "\n";
print "merging variants from ".count($vcfs)." VCFs...\n";
$out = realpath2($out_base."_merged.vcf");
print "  ".basename($out)."\n";
$parser->execApptainer("ngs-bits", "VcfMerge", "-in ".implode(" ", $vcfs_extracted)." -out $out", [$out_folder], [dirname($out)]);

?>