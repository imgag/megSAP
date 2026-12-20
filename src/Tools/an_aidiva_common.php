<?php 

function aidiva_check_output_path($in, $out)
{
	$input_path = realpath($in);
	$output_path = realpath($out);
	if ($input_path===$output_path )
	{
		throw new InvalidArgumentException("Input and output must be different files: '$in' and '$out'.");
	}
}

// Creates the aiDIVA input TSV, records changed variant keys, and returns the variant count.
function aidiva_gsvar2tsv($in, $out, &$variant_keys = [])
{
	$c_vars = 0;
	$af_cutoff = 0.01;
	
	$genome_fa = genome_fasta("GRCh38", true);
	$genome_index = new FastaIndex($genome_fa);

	//write output header
	$ho = fopen($out, "w");
	fputs($ho, "#CHROM\tPOS\tREF\tALT\tFILTER\tIS_INDEL\tAllele\tConsequence\tIMPACT\tSYMBOL\tALPHA_MISSENSE_SCORE\tCADD_PHRED\tREVEL\tphyloP_vertebrate\toe_lof\tHIGH_IMPACT\tGT\tMAX_AF\tSpliceAI\tAIDIVA_SCORE\n");
	
	//process input lines;
	$h = gzopen2($in, "r");
	while(!gzeof($h))
	{
		$line = nl_trim(gzgets($h));
		if ($line=="" || starts_with($line, "##")) continue;
		
		$parts = explode("\t", $line);
		
		//header > determine indices
		if ($line[0]=="#")
		{
			foreach(["filter", "CADD", "gnomAD", "SpliceAI", "REVEL", "phyloP", "AlphaMissense", "aiDIVA", "coding_and_splicing", "gene_info"] as $col)
			{
				$index = array_search($col, $parts);
				if ($index===false) trigger_error("Column '$col' not found in input header: $line", E_USER_ERROR);
				$name = "i_".strtolower($col);
				$$name = $index;
			}
			continue;
		}

		list($chr, $start, $end, $ref, $obs, $gt) = $parts;

		//gnomAD
		$af = trim($parts[$i_gnomad]);
		if ($af!="" && $af>$af_cutoff) continue;
		
		//use only low_conf_region filter
		$filter = $parts[$i_filter];
		if (contains($filter, "low_conf_region")) $filter = "low_conf_region";
		else $filter = "PASS";
				
		//convert GT
		if ($gt=="hom") $gt = "1/1";
		else if ($gt=="het") $gt = "0/1";
		else trigger_error("Invalid genotype '$gt' in input line: $line", E_USER_ERROR);
		
		//SpliceAI: ASXL2_ENST00000435504|0.01|0.00|0.00|0.00|-16|166|109|-42,ASXL2_ENST00000435505|0.01|0.00|0.00|0.99|-16|166|109|-1
		$spliceai = "";
		foreach(explode(",", $parts[$i_spliceai]) as $entry)
		{
			$entry = trim($entry);
			if ($entry=="") continue;
			
			if ($spliceai=="") $spliceai = 0;
			$parts2 = explode("|", $entry);
			for ($i=1; $i<5; ++$i)
			{
				$spliceai = max($spliceai, $parts2[$i]);
			}
		}
		
		//gene_info: ATM (inh=AR+AD oe_syn=0.97 oe_mis=0.93 oe_lof=0.80 pli=0.00), C11ORF65 (inh=AR+AD oe_syn=0.92 oe_mis=1.01 oe_lof=1.08 pli=0.00)
		$oe_lof = "";
		foreach(explode(" ", strtr($parts[$i_gene_info], "(),", "   ")) as $token)
		{
			if(!starts_with($token, "oe_lof=")) continue;
			$value = trim(explode("=", $token, 2)[1]);
			
			if ($oe_lof=="") $oe_lof = $value;
			$oe_lof = max($oe_lof, $value);
		}
		
		//coding_and_splicing: CDH23:ENST00000224721.12:splice_donor_variant:HIGH:intron27/69:c.3220+1G>A:p.?:,CDH23:ENST00000398809.9:splice_donor_variant:HIGH:intron27/31:c.3220+1G>A:p.?:,CDH23:ENST00000616684.4:splice_donor_variant:HIGH:intron27/31:c.3220+1G>A:p.?:,CDH23:ENST00000442677.4:splice_donor_variant:HIGH:intron26/27:c.3220+1G>A:p.?:
		$high_impact = "0";
		$consequence = "";
		$impact = "";
		$symbol = "";
		$coding_and_splicing = trim($parts[$i_coding_and_splicing]);
		if($coding_and_splicing!="")
		{
			$max_im = "MODIFIER";
			$max = [];
			foreach(explode(",", $coding_and_splicing) as $entry)
			{
				$parts2 = explode(":", $entry);
				if ($parts2[3]=="HIGH")
				{
					$max = $parts2;
					$max_im = "HIGH";
				}
				if ($parts2[3]=="MODERATE" && $max_im!="HIGH")
				{
					$max = $parts2;
					$max_im = "MODERATE";
				}
				if ($parts2[3]=="LOW" && $max_im!="HIGH" && $max_im!="MODERATE")
				{
					$max = $parts2;
					$max_im = "MODERATE";
				}
				if ($parts2[3]=="MODIFIER" && $max_im=="MODIFIER")
				{
					$max = $parts2;
					$max_im = "MODERATE";
				}
			}
			list($symbol, $transcript, $consequence, $impact) = $max;
			if ($impact=="HIGH") $high_impact = "1";
		}
		
		//misc
		$cadd = $parts[$i_cadd];
		$revel = $parts[$i_revel];
		$phylop = $parts[$i_phylop];
		$alphamissense = $parts[$i_alphamissense];
		$aidiva = $parts[$i_aidiva];
		
		//Record key changes so results can be matched against the original GSvar rows.
		$gsvar_key = "{$chr}_{$start}_{$ref}_{$obs}";
		list($chr, $pos, $ref, $alt) = gsvar_to_vcf($genome_index, $chr, $start, $ref, $obs);
		$result_key = "{$chr}_{$pos}_{$ref}_{$alt}";
		if ($gsvar_key!==$result_key) $variant_keys[$gsvar_key] = $result_key;
		
		//is indel?
		$is_indel = strlen($ref)>1 || strlen($alt)>1 ? "1" : "0";
		
		$fields = [$chr, $pos, $ref, $alt, $filter, $is_indel, $alt, $consequence, $impact, $symbol, $alphamissense, $cadd, $revel, $phylop, $oe_lof, $high_impact, $gt, $af, $spliceai, $aidiva];
		fputs($ho, implode("\t", $fields)."\n");
		++$c_vars;
	}
	gzclose($h);
	fclose($ho);
		
	return $c_vars;
}

//creates input TSV for aiDIVA from annotated VCF file. Returns the number of variants in the TSV.
function aidiva_vcf2tsv($in, $out)
{
	$c_vars = 0;
	$af_cutoff = 0.01;
	
	//write output header
	$ho = fopen($out, "w");
	fputs($ho, "#CHROM\tPOS\tREF\tALT\tFILTER\tIS_INDEL\tAllele\tConsequence\tIMPACT\tSYMBOL\tALPHA_MISSENSE_SCORE\tCADD_PHRED\tREVEL\tphyloP_vertebrate\toe_lof\tHIGH_IMPACT\tGT\tMAX_AF\tSpliceAI\n");
	
	$aidiva_header_in_input = false;
	
	//process input lines;
	$h = gzopen2($in, "r");
	while(!gzeof($h))
	{
		$line = nl_trim(gzgets($h));
		if ($line=="") continue;
		
		if ($line[0]=="#")
		{
			if (starts_with($line, "##INFO=<ID=AIDIVA,")) $aidiva_header_in_input = true;
			continue;
		}
		
		list($chr, $pos, $id, $ref, $alt, $qual, $filter, $info, $format, $sample) = explode("\t", $line);
		$info = explode(";", $info);
		
		//use only low_conf_region filter
		if (contains($filter, "low_conf_region")) $filter = "low_conf_region";
		else $filter = "PASS";
		
		//get GT
		$format = explode(":", $format);
		if ($format[0]!="GT") continue;
		$gt = explode(":", $sample)[0];
		
		//normalize GT
		$gt = strtr($gt, ["."=>"0", "|"=>"/"]);
		if ($gt=="0/0") continue;
		
		//parse INFO
		$allele = "";
		$consequence = "";
		$impact = "";
		$symbol = "";
		$high_impact = "0";
		$alphamissense = "";
		$cadd = "";
		$revel = "";
		$phylop = "";
		$oe_lof = "";
		$maxaf = 0;
		$spliceai = "";
		$aidiva = "";
		foreach($info as $key)
		{
			if (contains($key, "=")) list($key, $value) = explode("=", $key, 2);
			
			if ($key=="CADD_SNV") $cadd = $value;
			if ($key=="CADD_INDEL") $cadd = $value;
			
			if ($key=="gnomADg_AFR_AF" || $key=="gnomADg_AMR_AF" || $key=="gnomADg_EAS_AF" || $key=="gnomADg_NFE_AF" || $key=="gnomADg_SAS_AF")
			{
				if (contains($value, '&')) $value = max(explode('&', $value));
				$maxaf = max($maxaf, $value);
				
				if ($maxaf>$af_cutoff) break; //runtime optimization
			}
			
			if ($key=="REVEL") $revel = $value;
			
			if ($key=="PHYLOP") $phylop = $value;
			
			//SpliceAI=G|PTCH1_ENST00000331920|0.01|0.00|0.00|0.00|-72|-14|255|-128,G|PTCH1_ENST00000437951|0.01|0.00|0.00|0.00|-72|-14|255|-128
			if ($key=="SpliceAI" && $value!=".")
			{
				$spliceai = 0;
				foreach(explode(",", $value) as $entry)
				{
					$parts = explode("|", $entry);
					if (count($parts)<6) trigger_error("Invalid SpliceAI annotation: '$entry' of '$value'", E_USER_ERROR);
					for ($i=2; $i<6; ++$i)
					{
						$spliceai = max($spliceai, $parts[$i]);
					}
				}
				
			}
			
			//NGSD_GENE_INFO=USHBP1%20(oe_syn%3D0.89%20oe_mis%3D1.02%20oe_lof%3D0.88%20pli%3D0.00)&BABAM1%20(oe_syn%3D1.02%20oe_mis%3D0.91%20oe_lof%3D0.41%20pli%3D0.34)
			if ($key=="NGSD_GENE_INFO")
			{
				$oe_lof = 0;
				foreach(explode("&", $value) as $entry)
				{
					$parts = explode(" ", strtr($entry, ["%20"=>" ", "%3D"=>"="]));
					foreach($parts as $part)
					{
						if (starts_with($part, "oe_lof="))
						{
							$oe_lof = max($oe_lof, explode("=", $part)[1]);
						}
					}
				}
			}
			
			if ($key=="AM_MAIN")
			{
				$alphamissense = $value;
			}
			
			//CSQ=A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928683.1|Transcript||1/14|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928687.1|Transcript||1/10|c.-6-99dup|,A|upstream_gene_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000402731.6|Transcript||||,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928694.1|Transcript||3/16|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928693.1|Transcript||1/14|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000425190.7|Transcript||1/13|c.-345+6943dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928690.1|Transcript||2/15|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928688.1|Transcript||1/12|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928689.1|Transcript||1/9|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000404276.6|Transcript||1/14|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928686.1|Transcript||1/8|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000348295.7|Transcript||1/13|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928684.1|Transcript||1/13|c.-6-99dup|,A|5_prime_UTR_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000899937.1|Transcript|1/14||c.-105dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928691.1|Transcript||2/15|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000954618.1|Transcript||2/15|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928695.1|Transcript||1/13|c.-6-99dup|,A|5_prime_UTR_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928692.1|Transcript|2/14||c.-105dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928685.1|Transcript||1/14|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000928696.1|Transcript||1/12|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000649563.1|Transcript||1/11|c.-72+6943dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000405598.5|Transcript||2/15|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000382580.6|Transcript||1/15|c.-6-99dup|,A|intron_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000650281.1|Transcript||2/15|c.-6-99dup|,A|upstream_gene_variant|MODIFIER|CHEK2|HGNC:16627|ENST00000403642.5|Transcript||||
			if ($key=="CSQ")
			{
				$max_im = "MODIFIER";
				$max = [];
				foreach(explode(",", $value) as $entry)
				{
					$parts = explode("|", $entry);
					if ($parts[2]=="HIGH")
					{
						$max = $parts;
						$max_im = "HIGH";
					}
					if ($parts[2]=="MODERATE" && $max_im!="HIGH")
					{
						$max = $parts;
						$max_im = "MODERATE";
					}
					if ($parts[2]=="LOW" && $max_im!="HIGH" && $max_im!="MODERATE")
					{
						$max = $parts;
						$max_im = "MODERATE";
					}
					if ($parts[2]=="MODIFIER" && $max_im=="MODIFIER")
					{
						$max = $parts;
						$max_im = "MODERATE";
					}
				}
				list($allele, $consequence, $impact, $symbol) = $max;
				if ($impact=="HIGH") $high_impact = "1";
			}
			
			if ($key=="AIDIVA")
			{
				$aidiva = $value;
			}
		}
	
		//is indel?
		$is_indel = strlen($ref)>1 || strlen($alt)>1 ? "1" : "0";
		
		//score only AF<=1%
		if ($maxaf>$af_cutoff) continue;
		
		$fields = [$chr, $pos, $ref, $alt, $filter, $is_indel, $allele, $consequence, $impact, $symbol, $alphamissense, $cadd, $revel, $phylop, $oe_lof, $high_impact, $gt, $maxaf, $spliceai];
		fputs($ho, implode("\t", $fields)."\n");
		++$c_vars;
	}
	gzclose($h);
	fclose($ho);
		
	return $c_vars;
}

//Create aiDIVA config file based on template
function aidiva_config($template, $model)
{
	$content = file_get_contents($template);
	$content = str_replace("[MODEL]", $model, $content);
	$content = str_replace("[GENOME]", genome_fasta("GRCh38"), $content);
	$content = str_replace("[CACHE]", get_path("data_folder")."/dbs/aiDIVA/hpo_cache_files/", $content);
	
	$config = temp_file("aidiva_config.yaml");
	file_put_contents($config, $content);
	
	return $config;
}

//get aiDIVA retults from output TSV file
function aidiva_results($filename, $cols)
{
	$output = [];
	
	if (!file_exists($filename)) trigger_error("Input TSV file not found: $filename", E_USER_ERROR);
	
	$indices = [];
	foreach(file($filename) as $line)
	{
		$line = nl_trim($line);
		if ($line=="") continue;
		
		if ($line[0]=="#")
		{
			if (!starts_with($line, "##"))
			{
				$parts = explode("\t", $line);
				foreach($cols as $col)
				{
					$index = array_search($col, $parts);
					if ($index===false) trigger_error("Column '$col' not found in $filename", E_USER_ERROR);
					$indices[] = $index;
				}
			}
			continue;
		}
				
		$parts = explode("\t", $line);
		list($chr, $pos, $ref, $alt) = $parts;
		$tag = "{$chr}_{$pos}_{$ref}_{$alt}";
		
		for ($i=0; $i<count($cols); ++$i)
		{
			$value = trim($parts[$indices[$i]]);
			if (is_numeric($value)) $output[$tag][$cols[$i]] = $value;
		}
	}
	
	return $output;
}

?>
