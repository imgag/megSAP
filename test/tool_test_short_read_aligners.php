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
//Two exact hits for the BLAT-like query, away from the paired reads.
$query = substr($sequence, 8000, 150);
$sequence = substr_replace($sequence, $query, 11000, 150);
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

//Exercise both indexing modes and duplicate marking.
$overrides = ["genome_fasta_override" => $reference];
$config = short_read_aligner_test_config($overrides);
$GLOBALS["path_ini"] = $config;
$config_arg = " --conf ".escapeshellarg($config);

check_exec($indexing.$config_arg);
check(md5_file($reference), $reference_checksum);
foreach ([".l2b", ".mbw", ".fai", ".md5"] as $suffix)
{
	check_file_exists($reference.$suffix);
}

foreach ([false, true] as $dedup)
{
	$bam = output_folder()."minibwa".($dedup ? "_dedup" : "").".bam";
	check_exec($mapping." -out ".escapeshellarg($bam).($dedup ? " -dedup" : "").$config_arg);
	check_file_exists($bam);
	check_file_exists($bam.".bai");
	if (!file_exists($bam)) continue;
	list($stdout, $stderr, $exit_code) = execApptainer("samtools", "samtools", "quickcheck -v ".escapeshellarg($bam), [$bam], [], false, false, false);
	check($exit_code, 0);
	list($header) = execApptainer("samtools", "samtools", "view -H ".escapeshellarg($bam), [$bam]);
	$header = implode("\n", $header);
	check(contains($header, "ID:minibwa"), true);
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
check_exec($indexing." -low_mem".$config_arg);

//Check single-hit and secondary-hit output on the same small reference.
foreach ([0, 1] as $limit)
{
	$hits_path = output_folder()."hits_".$limit.".tsv";
	check_exec("php ".escapeshellarg(src_folder()."Tools/mapping_blatlike.php")." -seq ".escapeshellarg($query)." -secondary $limit -out ".escapeshellarg($hits_path).$config_arg);
	check_file_exists($hits_path);
	if (!is_file($hits_path)) continue;
	$hits = array_slice(file($hits_path, FILE_IGNORE_NEW_LINES | FILE_SKIP_EMPTY_LINES), 1);
	check(count($hits), $limit+1);
	$starts = [];
	foreach ($hits as $hit)
	{
		$starts[] = explode("-", explode("\t", $hit)[0])[0];
	}
	sort($starts, SORT_NATURAL);
	if ($limit==1) check($starts, ["chr1:8001", "chr1:11001"]);
}

//Failure paths must not destroy an existing BAM or mask a reference before validation.
$sentinel = output_folder()."existing.bam";
file_put_contents($sentinel, "KEEP EXISTING OUTPUT\n");
foreach (["invalid_threads", "missing_index", "empty_index", "missing_container"] as $case)
{
	$overrides = ["genome_fasta_override" => $reference];
	if ($case=="missing_index") rename($reference.".mbw", $reference.".mbw.saved");
	if ($case=="empty_index") file_put_contents($reference.".mbw", "");
	if ($case=="missing_container")
	{
		rename($reference.".mbw.saved", $reference.".mbw");
		$overrides["container_minibwa"] = "missing-test-container";
	}
	$config = short_read_aligner_test_config($overrides);
	$command = $mapping." -out ".escapeshellarg($sentinel);
	if ($case=="invalid_threads") $command = str_replace("-threads 1", "-threads 0", $indexing)." -mask";
	list($stdout, $stderr, $exit_code) = exec2($command." --conf ".escapeshellarg($config), false);
	check($exit_code!=0, true);
	$message = implode("\n", array_merge($stdout, $stderr));
	$expected_error = $case=="invalid_threads" ? "-threads option must be at least 1" : ($case=="missing_container" ? "missing-test-container" : "minibwa index");
	check(contains($message, $expected_error), true);
	check(file_get_contents($sentinel), "KEEP EXISTING OUTPUT\n");
	check(md5_file($reference), $reference_checksum);
}

end_test();

?>
