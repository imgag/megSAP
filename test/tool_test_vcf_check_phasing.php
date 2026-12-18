<?php

require_once("framework.php");

$name = "vcf_check_phasing";
start_test($name);

//with truth: indel correct (150), ambiguous (250: neighbouring SNVs disagree), correct after a switch (350), without SNV neighbour (1000, chr2), wrong (2000), unphased (2200), not in truth (3000); non-PASS, multi-allelic, homozygous records are skipped; SNV phased without PS counts as unphased; MNV counts only for all variants
$out_file1 = output_folder().$name."_out1.tsv";
check_exec("php ".src_folder()."/Tools/{$name}.php -in ".data_folder().$name."_in1.vcf -truth ".data_folder().$name."_truth.vcf -out {$out_file1}");
check_file($out_file1, data_folder().$name."_out1.tsv");

//target region (overlapping regions are merged) and chromosome subset: indels 1000 and 2000 outside the target region, chr2 not evaluated
$out_file2 = output_folder().$name."_out2.tsv";
check_exec("php ".src_folder()."/Tools/{$name}.php -in ".data_folder().$name."_in1.vcf -truth ".data_folder().$name."_truth.vcf -roi ".data_folder().$name."_roi.bed -chrs chr1 -out {$out_file2}");
check_file($out_file2, data_folder().$name."_out2.tsv");

//without truth: only phased heterozygous PASS variants
$out_file3 = output_folder().$name."_out3.tsv";
check_exec("php ".src_folder()."/Tools/{$name}.php -in ".data_folder().$name."_in1.vcf -chrs chr2 -out {$out_file3}");
check_file($out_file3, data_folder().$name."_out3.tsv");

//whatshap-compatible metrics (expected values from whatshap stats/compare 2.3): switch after 300, flip at 600, block interleaved with another block (450, 550), duplicate position (700, second record skipped), singleton block (1500), comparison block interrupted by another block (3000-3400, switch between 3100 and 3300), outside the target region (6000, 6100), one block over two truth phase sets (chr2); small contig lengths for NG50 > 0
$out_file4 = output_folder().$name."_out4.tsv";
check_exec("php ".src_folder()."/Tools/{$name}.php -in ".data_folder().$name."_in2.vcf -truth ".data_folder().$name."_truth2.vcf -roi ".data_folder().$name."_roi2.bed -out {$out_file4}");
check_file($out_file4, data_folder().$name."_out4.tsv");

end_test();

?>
