<?php

require_once("framework.php");

$name = "vcf_phase_orient";
start_test($name);

//default: block 100 kept, block 1000 flipped (also the multi-allelic variant), block 2000 not joined (only one matching site), chr2 not joined (conflicting orientation); SVs oriented with their block
$out_file1 = output_folder().$name."_out1.vcf";
$out_file1_sv = output_folder().$name."_out1_sv.vcf";
check_exec("php ".src_folder()."/Tools/{$name}.php -in ".data_folder().$name."_in1.vcf -stat ".data_folder().$name."_in1_stat.vcf -out {$out_file1} -sv_in ".data_folder().$name."_in1_sv.vcf -sv_out {$out_file1_sv}");
check_file($out_file1, data_folder().$name."_out1.vcf", true);
check_file($out_file1_sv, data_folder().$name."_out1_sv.vcf", true);

//one matching site is enough: block 2000 is joined as well
$out_file2 = output_folder().$name."_out2.vcf";
check_exec("php ".src_folder()."/Tools/{$name}.php -in ".data_folder().$name."_in1.vcf -stat ".data_folder().$name."_in1_stat.vcf -out {$out_file2} -min_sites 1");
check_file($out_file2, data_folder().$name."_out2.vcf", true);

//split at genetic distance: block 2000 starts 0.44 cM after the end of block 1000 > own phase set (also for its SV); chr2 has no map
$out_file3 = output_folder().$name."_out3.vcf";
$out_file3_sv = output_folder().$name."_out3_sv.vcf";
check_exec("php ".src_folder()."/Tools/{$name}.php -in ".data_folder().$name."_in1.vcf -stat ".data_folder().$name."_in1_stat.vcf -out {$out_file3} -sv_in ".data_folder().$name."_in1_sv.vcf -sv_out {$out_file3_sv} -min_sites 1 -max_cm 0.1 -map '".data_folder().$name."_map_[chr].txt'");
check_file($out_file3, data_folder().$name."_out3.vcf", true);
check_file($out_file3_sv, data_folder().$name."_out3_sv.vcf", true);

//threshold above the gap: same as without splitting
$out_file4 = output_folder().$name."_out4.vcf";
check_exec("php ".src_folder()."/Tools/{$name}.php -in ".data_folder().$name."_in1.vcf -stat ".data_folder().$name."_in1_stat.vcf -out {$out_file4} -min_sites 1 -max_cm 0.5 -map '".data_folder().$name."_map_[chr].txt'");
check_file($out_file4, data_folder().$name."_out2.vcf", true);

end_test();

?>
