<?php

//Make an isolated mapping/indexing test configuration using the installed containers.
//Do not copy database credentials into test output or modify the user's settings.ini.
function short_read_aligner_test_config($overrides)
{
	$options = getopt("dv", ["conf:"]);
	$previous_config = isset($GLOBALS["path_ini"]) ? $GLOBALS["path_ini"] : null;
	if (isset($options["conf"])) $GLOBALS["path_ini"] = $options["conf"];
	$settings = [];
	foreach (["container_folder", "local_data", "data_folder", "megSAP_container_used", "container_bwa-mem2", "container_minibwa", "container_samtools", "container_samblaster", "bwa_mem2_suffix", "genome_fasta_override"] as $key)
	{
		$settings[$key] = get_path($key, false);
	}
	if (is_null($previous_config)) unset($GLOBALS["path_ini"]);
	else $GLOBALS["path_ini"] = $previous_config;
	$settings["db_host"] = ""; //disable NGSD for synthetic/test sample names
	$contents = "";
	foreach (array_merge($settings, $overrides) as $key => $value)
	{
		$contents .= $key.' = "'.str_replace('"', '\\"', $value).'"'."\n";
	}
	$config = temp_file();
	file_put_contents($config, $contents);
	register_shutdown_function(function() use ($config) { if (file_exists($config)) unlink($config); });
	return $config;
}

?>
