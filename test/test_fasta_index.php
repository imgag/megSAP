<?php

include("framework.php");

//##################################################################################
start_test("FastaIndex::chromosome");

$genome_fasta = genome_fasta("GRCh38");
$genome_index = new FastaIndex($genome_fasta);

$chrmt = $genome_index->chromosome("chrMT");
check(starts_with($chrmt, "GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGG"), true);
check(ends_with($chrmt, "ATAAAGCCTAAATAGCCCACACGTTCCCCTTAAATAAGACATCACGATG"), true);
check(strlen($chrmt), 16569);

end_test();


//##################################################################################
start_test("FastaIndex::base");

$genome_fasta = genome_fasta("GRCh38");
$genome_index = new FastaIndex($genome_fasta);

check($genome_index->base("chr14", 57349541), "A");
check($genome_index->base("chr14", 57349542), "T");
check($genome_index->base("chr14", 57349543), "G");
check($genome_index->base("chr14", 57349544), "C");

// test behavior at chr ends
check($genome_index->base("chr1", 1), "N");
check($genome_index->base("chr1", 21), "N");
check($genome_index->base("chr1", 248956422), "N");
check($genome_index->base("chr1", 248956000), "N");
check($genome_index->base("chrX", 156030895), "T");

end_test();


//##################################################################################
start_test("FastaIndex::range");

$genome_fasta = genome_fasta("GRCh38");
$genome_index = new FastaIndex($genome_fasta);

check($genome_index->range("chr14", 57349540, 57349542), "AAT");
check($genome_index->range("chr14", 57349543, 57349545), "GCC");
check($genome_index->range("chr12", 12310000, 12310200), "CACCATGCCCGGCTGGTGGAGTTTTTTTAACCTAAAAATTTTACTTCTGTATTAACTTTATAGCACAAATATTTTCTTCATAATACGGATAATCCAGAGGGAAGTTCAAAAGTGAAACAGATGGAGGAAGGGCAGGGGAAAAGATGGTCCCTTGAATTGGGGAGAGTAGAAGGTCTCAGGGTCCCCATGTCATGGCTTCCC");

// test behavior at chr ends
check($genome_index->range("chr1", 1, 10), "NNNNNNNNNN");
check($genome_index->range("chr1", 21, 30), "NNNNNNNNNN");
check($genome_index->range("chr1", 248956422, 248956422), "N");
check($genome_index->range("chr1", 248956000, 248956000), "N");
check($genome_index->range("chrX", 156030895, 156030895), "T");
check($genome_index->range("chrX", 156030895, 156030895), "T");
check($genome_index->range("chrX", 156030895, 156030895), "T");
check($genome_index->range("chrX", 156030895, 156030895), "T");

end_test();

?>
