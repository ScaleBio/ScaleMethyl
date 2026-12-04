# Version 1.4
## 1.4.0
* Results differ from 1.3.x: bwa-meth methylation calls, R2 trimming and output coordinates/columns change (details below). Do not mix 1.4.0 outputs with those of earlier versions.
* Fix bwa-meth methylation calls: conversion strand now comes from the YD tag instead of read orientation (previously read 2 of paired-end fragments was called on the wrong strand and mostly discarded by the CH filter). Results change for `--aligner bwa-meth`.
* Trimming: remove the fixed 10 bp clip of the 3' end of R2 (`-U -10`); only adapter sequences are trimmed. Results change.
* Amethyst h5 coverage files now use 1-based positions (previously off by one base), matching Premethyst-generated Amethyst input and the ALLC/Bismark outputs.
* Amethyst h5 coverage files: `pct` is now a percentage (0-100) as in Premethyst-generated Amethyst input (previously a 0-1 fraction).
* ALLC and Bismark coverage outputs now use 1-based positions (previously off by one base); Bismark coverage files now include the `end` column and percent methylation (0-100). Outputs from all earlier versions are off by one base.
* CH high-methylation read filter: counts are summed across chromosomes and the bwa-meth path evaluates the finished read
* Reporting fixes: UMAP shows all clusters, combined library stats have one row per metric and sorted sample columns, mitochondrial percentage no longer multiplied by 100 twice, samples with no passing cells no longer fail, `calculateCH=false` cell metrics and reports (CH metrics and plots are omitted), knee plot range, complexity plot hover labels, "Total Reads in Cells" renamed "Total Reads"
* genome.json is validated for the selected aligner: a missing index (`bsbolt_index`, `bwa_index`, `parabricks_index`) or `ref_fasta` now gives a clear error instead of a null-pointer crash.
* Merged mode: fix weighted percentages and the dropped first fragment-length bin
* CG score matrix no longer contains NaN for cells with 0% methylation in all bins
* Windows BED generation excludes blacklisted regions correctly; `genomeWindowBlackList` is resolved relative to genome.json
* samples.csv: barcode overlap check now works and barcode defaults come from the library whitelist; `libName` is optional again
* bcl-convert sample sheet fixes for named/UDI indexes and library jsons without `split_on` or `library_barcodes`
* Process scripts run with `pipefail`; ALLC/Bismark writers fail instead of hanging on query errors
# Version 1.3
## 1.3.1
* Fix to using custom windows for CH contexts
## 1.3.0
* Provides updated Amethyst output for v1.0.0, update your Amethyst to 1.0.0 to use final output.
* Adds support for BWA-meth/parabricks aligner and sets BWA-meth as new default, providing improved runtime performance and filtering spurious low-coverage methylation sites. 
* Numerous reporting improvements, including UMAP generation
# Version 1.2
## 1.2.3 
* Fix to Amethyst output (CG and CH context was being output switched) 
    - Introduced in v1.2.0 and affecting runs with --amethystOut True
    - Can use --startPostExtraction  True and --previousOutDir options to fix without re-running the entire workflow
## 1.2.2
* Fix to sample merging (especially when calculating CH contexts)
* Using local tempdir to avoid permission errors in reporting
## 1.2.1
* Fix remote URL in sample and library QC reports (HTML)
## 1.2.0
* Analysis workflow support for individual plates & subsequent plate merging (docs/mergeMultipleAlignments.md)
* Window-size input for matrix gen, rather than file-format upload (including blacklist)
* Post-alignment checkpoint - allows for quick re-run of matrix gen
* Optional CH context calculations
* allcools files are tabix indexed automatically
* Reporting updates

# Version 1.1.0
* Added Amethyst compatible .h5 cell-methylation outputs
* Changed [matrix format](docs/outputs.md#matrix-detailed-descriptions).
* Filter reads/fragments with artifically high CH methylation signal 
* Updated QC metrics and sample QC (HTML) [report](docs/qcReport.md)
* Updated [output directory structure](docs/outputs.md)
* Updated per-cell methylation signal extraction to handle indel errors in reads as well as improve runtime performance
* Combined all depenencies in a single conda environment / docker container
* Use cutadapt directly for adapter trimming

# Version 1.0.4
* Added optional [single-cell output formats](docs/analysisParameters.md#optional-intermediate-file-outputs): ALLC and Bismark coverage files

# Version 1.0.3
* Upgraded datapane version and downgraded urllib version in containers

# Version 1.0.2
* Updated the testing dataset including examples for runParams.yml, samples.csv and samplesheet.csv's
* Option for TSS enrichment `--runTssEnrich`
* Add option to pass a different bin size to CG and CH matrix generation
    - See `tssWin` and `backgroundWin` [genomes.md ](docs/genomes.md)

# Version 1.0.1
* Add TSS enrichment to sample QC reports
    - See `genomeTiles` and `genomeTilesCH` [genomes.md ](docs/genomes.md)
* Add options for filtering passing cells by a percent uniquely mapped reads
    - See `--minUniqTotal` and `--maxUniqTotal`
* Add options to turn off CG or CH matrix generation 
    - See `--matrixGenerationCG` and `--matrixGenerationCH`
* Add library structure for splitting by i7 rather than i5 during bcl-convert. See [lib_split_on_i7.json](references/lib_split_on_i7.json)
* Add multiqc for trimmed fastqs
* README updates

# Version 1.0
Initial Release
