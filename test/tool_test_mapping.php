<?php

require_once("framework.php");

$name = "mapping_no_trim";
start_test($name);

//input FASTQ files
$in1 = data_folder()."mapping_bwa_in1.fastq.gz";
$in2 = data_folder()."mapping_bwa_in2.fastq.gz";

//store checksums to verify that input files remain unchanged
$checksum1 = hash_file("sha256", $in1);
$checksum2 = hash_file("sha256", $in2);

//prepare processing system with absolute target file path
$system = output_folder()."system.ini";
$system_content = file_get_contents(repository_basedir()."/test/data_multi/system.ini");
$system_content = str_replace("../../data/", repository_basedir()."/data/", $system_content);
$system_content = str_replace("shotgun = true", "shotgun = false", $system_content);
file_put_contents($system, $system_content);

//test 1: single paired-end FASTQ input without trimming
$out_name = $name."_single";
$log_file = output_folder().$out_name.".log";

check_exec("php ".src_folder()."/Tools/mapping.php"
	." -in_for $in1 -in_rev $in2"
	." -out_folder ".output_folder()
	." -out_name $out_name"
	." -system $system"
	." -no_trim -bam_output -threads 2"
	." --log $log_file");

//check output files
check_file_exists(output_folder().$out_name.".bam");
check_file_exists(output_folder().$out_name.".bam.bai");
check_file_exists(output_folder().$out_name."_stats_fastq.qcML");
check_file_exists(output_folder().$out_name."_stats_map.qcML");

//check that the original input files were not modified
check(hash_file("sha256", $in1), $checksum1);
check(hash_file("sha256", $in2), $checksum2);

//check that adapter trimming was skipped
if (file_exists($log_file))
{
	$log = file_get_contents($log_file);
	check(contains($log, "FastqConcat"), true);
	check(contains($log, "SeqPurge"), false);
}


//test 2: multiple paired-end FASTQ inputs without trimming
$reads1 = gzfile($in1);
$reads2 = gzfile($in2);

//split FASTQs at a complete read-pair boundary
$split = intdiv(count($reads1), 8) * 4;

$lane1_r1 = output_folder()."lane1_R1.fastq.gz";
$lane1_r2 = output_folder()."lane1_R2.fastq.gz";
$lane2_r1 = output_folder()."lane2_R1.fastq.gz";
$lane2_r2 = output_folder()."lane2_R2.fastq.gz";

file_put_contents($lane1_r1, gzencode(implode("", array_slice($reads1, 0, $split))));
file_put_contents($lane1_r2, gzencode(implode("", array_slice($reads2, 0, $split))));
file_put_contents($lane2_r1, gzencode(implode("", array_slice($reads1, $split))));
file_put_contents($lane2_r2, gzencode(implode("", array_slice($reads2, $split))));

$out_name = $name."_multi";
$log_file = output_folder().$out_name.".log";

check_exec("php ".src_folder()."/Tools/mapping.php"
	." -in_for $lane1_r1 $lane2_r1"
	." -in_rev $lane1_r2 $lane2_r2"
	." -out_folder ".output_folder()
	." -out_name $out_name"
	." -system $system"
	." -no_trim -bam_output -threads 2"
	." --log $log_file");

//check output files
check_file_exists(output_folder().$out_name.".bam");
check_file_exists(output_folder().$out_name.".bam.bai");
check_file_exists(output_folder().$out_name."_stats_fastq.qcML");
check_file_exists(output_folder().$out_name."_stats_map.qcML");

//check that all input files are preserved
check_file_exists($lane1_r1);
check_file_exists($lane1_r2);
check_file_exists($lane2_r1);
check_file_exists($lane2_r2);

//compare primary alignment counts
$bam_single = output_folder().$name."_single.bam";
$bam_multi = output_folder().$name."_multi.bam";

list($count_single) = execApptainer("samtools", "samtools", "view -c -F 2304 $bam_single", [$bam_single]);
list($count_multi) = execApptainer("samtools", "samtools", "view -c -F 2304 $bam_multi", [$bam_multi]);

check($count_multi, $count_single);
check((int)$count_multi[0], intdiv(count($reads1), 4) * 2);

end_test();

?>
