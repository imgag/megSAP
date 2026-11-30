<?php

require_once("framework.php");
require_once(dirname($_SERVER['SCRIPT_FILENAME'])."/../src/Common/genomics.php");

$name = "mapping_minimap";
start_test($name);

$in1_file = data_folder().$name."_in1.fastq.gz";
$in2_file = data_folder().$name."_out1.bam";
$in1_system =  data_folder().$name."_in1_system.ini";

//test 1 (keep duplicates)
$out_file1 = output_folder().$name."_out1.bam";
check_exec("php ".src_folder()."/Tools/{$name}.php -in_fastq {$in1_file} -system {$in1_system} -out {$out_file1} --log ".output_folder().$name."_out1.log -threads 1 -bam_output");
check_file($out_file1, data_folder().$name."_out1.bam");

//bam input
$out_file2 = output_folder().$name."_out2.bam";
check_exec("php ".src_folder()."/Tools/{$name}.php -in_bam {$in2_file} -system {$in1_system} -out {$out_file2} --log ".output_folder().$name."_out2.log -threads 1 -bam_output");
check_file($out_file2, data_folder().$name."_out1.bam");

//cram output
$out_file3 = output_folder().$name."_out3.cram";
$out_file3_bam = output_folder().$name."_out3.bam";
check_exec("php ".src_folder()."/Tools/{$name}.php -in_bam {$in2_file} -system {$in1_system} -out {$out_file3} --log ".output_folder().$name."_out2.log -threads 1");
// // check_exec(get_path("samtools")." view -h -b {$out_file3} > {$out_file3_bam}");
check_exec(execApptainer("samtools", "samtools view", "-T ".genome_fasta("GRCh38")." -h -b {$out_file3} -o {$out_file3_bam}", [$out_file3, genome_fasta("GRCh38")], [dirname($out_file3_bam)], true));
check_file($out_file3_bam, data_folder().$name."_out3.bam");

//pre-aligned dorado BAM input
$in3_file = data_folder().$name."_in2.mod.dorado-aligned.bam";
$out_file4 = output_folder().$name."_out4.bam";
check_exec("php ".src_folder()."/Tools/{$name}.php -in_aligned_bam {$in3_file} -system {$in1_system} -out {$out_file4} --log ".output_folder().$name."_out4.log -threads 1 -bam_output -softclip_supplements");
check_file($out_file4, data_folder().$name."_out4.bam");
list($header) = execApptainer("samtools", "samtools view", "-H {$out_file4}", [$out_file4]);
check(count(preg_grep("/^@RG\t/", $header)), 1);
check(get_bam_sample_id($out_file4), $name."_out4");

//pre-aligned dorado BAM input with different minimap2 options (no -Y)
$out_file5 = output_folder().$name."_out5.bam";
exec("php ".src_folder()."/Tools/{$name}.php -in_aligned_bam {$in3_file} -system {$in1_system} -out {$out_file5} --log ".output_folder().$name."_out5.log -threads 1 -bam_output 2>&1", $output, $return);
check($return!=0, true);
check(str_contains(implode("\n", $output), "was not aligned by 'dorado basecaller' with megSAP minimap2 options"), true);

//dorado BAM re-mapped with minimap2 (analyze_longread -no_dorado_alignment)
$out_file6 = output_folder().$name."_out6.bam";
check_exec("php ".src_folder()."/Tools/{$name}.php -in_bam {$in3_file} -system {$in1_system} -out {$out_file6} --log ".output_folder().$name."_out6.log -threads 1 -bam_output -softclip_supplements");
list($header) = execApptainer("samtools", "samtools view", "-H {$out_file6}", [$out_file6]);
check(count(preg_grep("/^@PG\tID:minimap2\t/", $header)), 1);
check(count(preg_grep("/^@RG\t/", $header)), 1);
check(get_bam_sample_id($out_file6), $name."_out6");
check(get_read_count($out_file6, 1, ["-F", "2304"], "GRCh38"), get_read_count($in3_file, 1, ["-F", "2304"], "GRCh38"));


end_test();

?>
