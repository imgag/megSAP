<?php

require_once("framework.php");



$name = "vc_mrjd";
start_test($name);

//Support private masked references while preparing a new installation.
$mrjd_dir = getenv("MEGSAP_TEST_MRJD_DIR") ?: get_path("data_folder")."/mrjd/";


//base test, multi-threaded
$out_file1 = output_folder().$name."_out1.vcf.gz";
$out_file1_cram = output_folder().$name."_out1.cram";
$out_file1_cram_sorted = output_folder().$name."_out1.namesorted.cram";
$args = [];
$args[] = "-in ".data_folder().$name."_in1.cram";
$args[] = "-out $out_file1";
$args[] = "-source ".data_folder().$name."_in_source_region.bed";
$args[] = "-target ".data_folder().$name."_in_target_region.bed";
$args[] = "-masked_genome_folder ".escapeshellarg($mrjd_dir);
$args[] = "-threads 4";
$args[] = "-keep_bam";
$args[] = "-blacklist ".data_folder().$name."_in1_blacklist.vcf";
$args[] = "--log ".output_folder().$name."_out1.log";
check_exec("php ".src_folder()."/Tools/{$name}.php ".implode(" ", $args));
check_file($out_file1, data_folder().$name."_out1.vcf.gz");

//resort CRAM by name
execApptainer("samtools", "samtools sort", "-@ 4 -n -O CRAM -o {$out_file1_cram_sorted} {$out_file1_cram}", [$out_file1_cram], [dirname($out_file1_cram_sorted)]);
check_file($out_file1_cram_sorted, data_folder().$name."_out1.namesorted.cram");

//flag blacklist, single-threaded
$out_file2 = output_folder().$name."_out2.vcf.gz";
$out_file2_cram = output_folder().$name."_out2.cram";
$args = [];
$args[] = "-in ".data_folder().$name."_in1.cram";
$args[] = "-out $out_file2";
$args[] = "-source ".data_folder().$name."_in_source_region.bed";
$args[] = "-target ".data_folder().$name."_in_target_region.bed";
$args[] = "-masked_genome_folder ".escapeshellarg($mrjd_dir);
$args[] = "-threads 1";
$args[] = "-flag_blacklist";
$args[] = "-blacklist ".data_folder().$name."_in2_blacklist.vcf.gz";
$args[] = "--log ".output_folder().$name."_out2.log";
check_exec("php ".src_folder()."/Tools/{$name}.php ".implode(" ", $args));
check_file($out_file2, data_folder().$name."_out2.vcf.gz");

end_test();

?>


