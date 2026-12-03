# illumina NovaSeq X Plus

## create custom genome

This can only be done via [BaseSpace](https://basespace.illumina.com)
(see https://knowledge.illumina.com/software/on-instrument-analysis-software/software-on-instrument-analysis-software-troubleshooting-list/000007055)

- create new project on BaseSpace
- upload GRCh38.fasta file use full suffix ".fasta" so the software finds the file
- open `Reference Builder v4.4.6002` in Apps 
- select the created project as output
- enter output filename prefix `GRCh38IMGAG` (using `GRCh38` will lead to a crash of the app).
- enter organization and species (no spaces or umlauts in the text)
- give a link/description for the source of the *.fa file
- set `Mask BED File` to `hg38`
- check the boxes for RNA, CNV and HLA
(- GTF Annotation and Methylation can be left empty/unchecked)
- run application

### Rename custom genome
If you want to use `GRCh38` as the name for your genome you cannot use it in the BaseSpace app (the job will crash without a useful error message), but you can replace it in the created `.tar.gz` file:
- download created from BaseSpace
- extract `tar.gz` file:
```
tar -xvf GRCh38IMGAG.tar.gz
```
- change the entries `Name` and `DisplayName` in the `genome.json` file to `GRCh38`.
- create new `tar.gz` file:
```
tar -czf GRCh38.tar.gz DRAGEN genome.fa genome.json
```
(- upload this file to the sequencer)


## Uploading enrichment files (BED) to the sequencer

- In the upload dialog set the file type to `BedFile`(not `bed`), otherwise it will not be found in the sample sheet
- If you want to use padding during analysis you have to add it to this file since you cannot define it in the Dragen analysis on the device

## Re-analyse samples

- go to completed runs
- select the run and click on requeue secondary analysis
- upload SampleSheet
 
## Errors in the documentation from Illumina (SampleSheet_v2)
[illumnia documentation](https://support-docs.illumina.com/SHARE/SampleSheetv2/Content/SHARE/SampleSheetv2/Settings_fNV_mX.htm)

### BCLConvert
- `BarcodeMismatchesIndex1` and `BarcodeMismatchesIndex2` have to be columns in the data section
- Of Index2 the first n bases has to be cut: 
	e.g. ff you want to use only 8 of 10 sequenced index base pairs you have to provide the following OverrideCycles: `Y151;I8N2;N2I8;Y151`

### DRAGEN Enrichment/Germline
- Parameter `Bedfile` has to be named `BedFile`
- Parameter `KeepFastQ` has to be named `KeepFastq`

### Changes in 1.2.1:
- Parameter `Sample_Project` was dropped
