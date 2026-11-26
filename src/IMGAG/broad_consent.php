<?php
require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../Common/all.php");
require_once(__DIR__."/../MVH/mvh_functions.php");

error_reporting(E_ERROR | E_WARNING | E_PARSE | E_NOTICE);

//parse command line arguments
$parser = new ToolBase("broad_consent", "Gets research use information of broad consent for samples.");
$parser->addInfile("in", "Input TXT file with one processed sample per line.", false);
$parser->addOutfile("out", "Output TSV file.", false);
extract($parser->parse($argv));

//init
$db_mvh = DB::getInstance("MVH");

$ho = fopen2($out, "w");
fputs($ho, "#PS\tSAP PAT-ID from Genlab\tbroad consent type\tresearch consent given\n");
foreach(file($in) as $ps)
{
	$ps = trim($ps);
	if ($ps=="" || $ps[0]=="#") continue;
	
	//get SAP patient ID
	list($stdout, $stderr, $exit_code) = $parser->execApptainer("ngs-bits", "GenlabInfo", "-ps {$ps}");
	if ($exit_code!=0)
	{
		fputs($ho, "$ps\terror: GenlabInfo failed\t\t\n");
		continue;
	}
	$sap_id = trim(explode("\t", $stdout[1]."\t")[1]);
	
	//get BC type and research consent
	$bc_type = "";
	$rc_given = "";
	if ($sap_id!="")
	{
		list($bc_type, $rc_given) = get_bc_data($sap_id, $db_mvh);
	}
	
	fputs($ho, "$ps\t$sap_id\t$bc_type\t$rc_given\n");
	fflush($ho);
}
fclose($ho);

?>