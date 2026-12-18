<?php

require_once("framework.php");

$name = "an_aidiva_hpo";
start_test($name);

//no HPO-specific aiDIVA score+rank in input GSvar
$out_file1 = output_folder().$name."_out1.GSvar";
check_exec("php ".src_folder()."/Tools/{$name}.php -in ".data_folder().$name."_in1.GSvar -out $out_file1 -hpo_list HP:0003002,HP:0025318 --log ".output_folder().$name."_out1.log ");
check_file($out_file1, data_folder().$name."_out1.GSvar", true);

//existing HPO-specific aiDIVA score+rank in input GSvar
$out_file2 = output_folder().$name."_out2.GSvar";
check_exec("php ".src_folder()."/Tools/{$name}.php -in ".data_folder().$name."_in2.GSvar -out $out_file2 -hpo_list HP:0003002,HP:0025318 --log ".output_folder().$name."_out2.log ");
check_file($out_file2, data_folder().$name."_out2.GSvar", true);

?>
