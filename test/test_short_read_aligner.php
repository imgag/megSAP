<?php

require_once("framework.php");

start_test("short_read_aligner");

$config = temp_file();
$previous_config = isset($GLOBALS["path_ini"]) ? $GLOBALS["path_ini"] : null;
$GLOBALS["path_ini"] = $config;
register_shutdown_function(function() use ($config) { if (file_exists($config)) unlink($config); });

//No reference files, containers or database are needed for these checks.
foreach (["" => "bwa-mem2", "short_read_aligner =" => "bwa-mem2", "short_read_aligner = false" => "bwa-mem2", "short_read_aligner = bwa-mem2" => "bwa-mem2", "short_read_aligner = minibwa" => "minibwa", 'short_read_aligner = " minibwa "' => "minibwa"] as $contents => $expected)
{
	file_put_contents($config, $contents."\n");
	check(short_read_aligner(), $expected);
}

//Keep get_path's host-specific configuration behavior.
$host = strtoupper(trim(exec("hostname")));
file_put_contents($config, "short_read_aligner = bwa-mem2\nshort_read_aligner.{$host} = minibwa\n");
check(short_read_aligner(), "minibwa");

//Convert user errors to exceptions so invalid values can be checked in-process.
set_error_handler(function($level, $message) { throw new Exception($message); }, E_USER_ERROR);
foreach (["minibaw", "BWA-MEM2", "true", 'short_read_aligner[] = "minibwa"'] as $value)
{
	$line = starts_with($value, "short_read_aligner[") ? $value : "short_read_aligner = {$value}";
	file_put_contents($config, $line."\n");
	$failed_as_expected = false;
	try
	{
		short_read_aligner();
	}
	catch (Exception $e)
	{
		$failed_as_expected = contains($e->getMessage(), "Supported values: bwa-mem2, minibwa");
	}
	check($failed_as_expected, true);
}
restore_error_handler();

if (is_null($previous_config)) unset($GLOBALS["path_ini"]);
else $GLOBALS["path_ini"] = $previous_config;
unlink($config);
end_test();

?>
