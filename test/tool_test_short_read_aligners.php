<?php

require_once("framework.php");
require_once("short_read_aligner_test_config.php");

start_test("short_read_aligners");

//Small, deterministic synthetic reference: no human genome or patient data required.
$sequence = "";
for ($i=0; $i<400; ++$i)
{
	foreach (unpack("C*", hash("sha256", "megSAP-aligner-test-".$i, true)) as $byte)
	{
		$sequence .= "ACGT"[$byte % 4];
	}
}
$reference = output_folder()."GRCh38.fa";
file_put_contents($reference, ">chr1\n".chunk_split($sequence, 80, "\n"));
$reference_checksum = md5_file($reference);
$read1 = output_folder()."reads_1.fastq";
$read2 = output_folder()."reads_2.fastq";
$fastq1 = "";
$fastq2 = "";
$expected = [];
foreach ([1000, 1000, 5000] as $i => $start)
{
	$name = "pair{$i}";
	$forward = substr($sequence, $start, 150);
	$reverse = strrev(strtr(substr($sequence, $start+250, 150), "ACGT", "TGCA"));
	$fastq1 .= "@{$name}\n{$forward}\n+\n".str_repeat("I", 150)."\n";
	$fastq2 .= "@{$name}\n{$reverse}\n+\n".str_repeat("I", 150)."\n";
	$expected[$name."/1"] = ["chr1", $start+1, false];
	$expected[$name."/2"] = ["chr1", $start+251, true];
}
file_put_contents($read1, $fastq1);
file_put_contents($read2, $fastq2);
$mapping = "php ".escapeshellarg(src_folder()."Tools/mapping_bwa.php")." -in1 ".escapeshellarg($read1)." -in2 ".escapeshellarg($read2)." -sample aligner_test -threads 1";
$indexing = "php ".escapeshellarg(src_folder()."Install/index_genome.php")." -in ".escapeshellarg($reference)." -threads 1";

//Exercise the legacy (setting absent) and both explicit selections through real CLI tools.
foreach (["default" => null, "bwa-mem2" => "bwa-mem2", "minibwa" => "minibwa"] as $label => $selection)
{
	$overrides = ["genome_fasta_override" => $reference];
	if (!is_null($selection)) $overrides["short_read_aligner"] = $selection;
	$config = short_read_aligner_test_config($overrides);
	$GLOBALS["path_ini"] = $config;
	$config_arg = " --conf ".escapeshellarg($config);
	$aligner = is_null($selection) ? "bwa-mem2" : $selection;

	check_exec($indexing.$config_arg);
	check(md5_file($reference), $reference_checksum);
	foreach ($aligner=="minibwa" ? [".l2b", ".mbw", ".fai", ".md5"] : [".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac", ".fai", ".md5"] as $suffix)
	{
		check_file_exists($reference.$suffix);
	}

	foreach ([false, true] as $dedup)
	{
		$bam = output_folder().$label.($dedup ? "_dedup" : "").".bam";
		check_exec($mapping." -out ".escapeshellarg($bam).($dedup ? " -dedup" : "").$config_arg);
		check_file_exists($bam);
		check_file_exists($bam.".bai");
		if (!file_exists($bam)) continue;
		list($stdout, $stderr, $exit_code) = execApptainer("samtools", "samtools", "quickcheck -v ".escapeshellarg($bam), [$bam], [], false, false, false);
		check($exit_code, 0);
		list($header) = execApptainer("samtools", "samtools", "view -H ".escapeshellarg($bam), [$bam]);
		$header = implode("\n", $header);
		check(contains($header, "ID:{$aligner}"), true);
		check(contains($header, "SM:aligner_test"), true);
		check(contains($header, "SO:coordinate"), true);
		list($records) = execApptainer("samtools", "samtools", "view -F 2304 ".escapeshellarg($bam), [$bam]);
		$observed = [];
		$duplicates = 0;
		$with_md = 0;
		$with_rg = 0;
		foreach ($records as $record)
		{
			$fields = explode("\t", trim($record));
			$flag = intval($fields[1]);
			$observed[$fields[0].(($flag & 64) ? "/1" : "/2")] = [$fields[2], intval($fields[3]), ($flag & 16)!=0];
			if ($flag & 1024) ++$duplicates;
			if (in_array("MD:Z:150", $fields, true)) ++$with_md;
			if (in_array("RG:Z:aligner_test", $fields, true)) ++$with_rg;
		}
		check(count($records), 6);
		check($observed, $expected);
		check($duplicates, $dedup ? 2 : 0);
		check($with_md, 6);
		check($with_rg, 6);
	}
	if ($aligner=="minibwa") check_exec($indexing." -low_mem".$config_arg);
}

//Failure paths must not destroy an existing BAM or mask a reference before validation.
$sentinel = output_folder()."existing.bam";
file_put_contents($sentinel, "KEEP EXISTING OUTPUT\n");
foreach (["invalid_mapping", "invalid_indexing", "missing_index", "empty_index", "missing_container", "bwa_low_mem"] as $case)
{
	$selection = starts_with($case, "invalid") ? "invalid" : ($case=="bwa_low_mem" ? "bwa-mem2" : "minibwa");
	$overrides = ["short_read_aligner" => $selection, "genome_fasta_override" => $reference];
	if ($case=="missing_index") rename($reference.".mbw", $reference.".mbw.saved");
	if ($case=="empty_index") file_put_contents($reference.".mbw", "");
	if ($case=="missing_container")
	{
		rename($reference.".mbw.saved", $reference.".mbw");
		$overrides["container_minibwa"] = "missing-test-container";
	}
	$config = short_read_aligner_test_config($overrides);
	$command = $mapping." -out ".escapeshellarg($sentinel);
	if ($case=="invalid_indexing") $command = $indexing." -mask";
	if ($case=="bwa_low_mem") $command = $indexing." -low_mem -mask";
	list($stdout, $stderr, $exit_code) = exec2($command." --conf ".escapeshellarg($config), false);
	check($exit_code!=0, true);
	$message = implode("\n", array_merge($stdout, $stderr));
	$expected_error = starts_with($case, "invalid") ? "Invalid 'short_read_aligner'" : ($case=="bwa_low_mem" ? "-low_mem option requires" : ($case=="missing_container" ? "missing-test-container" : "minibwa index"));
	check(contains($message, $expected_error), true);
	check(file_get_contents($sentinel), "KEEP EXISTING OUTPUT\n");
	check(md5_file($reference), $reference_checksum);
}

end_test();

?>
