# Bhendarkar et al. Advancing ecological assessment: towards the integration of eDNA metabarcoding into an estuarine fish index

Brief description of files in the folder:

- 1.script_Demultiplex.sh: script for demultiplexing mixes into samples based on specific barcodes
- Mxx_barcodes.txt (M05, M06, M11, M12): Correlation of simples and barcodes in the different mixes
- Mix_path_to_R1_R2_files.txt: Example of the 3-column file with the mix and R1 and R2 paths to the mix fastq files for running the demultiplexing script

- 2.script_Prepare_Reads.sh: script for processing raw reads
- Estuaries_samples.txt: Example of the 3-column file with the sample name and both R1 and R2 paths to the sample fastq files for running the prepare_reads script

- 3.script_Tax_Assignment.sh: script for dereplicate, chimera removal, and taxonomy assignment
- rRNA_12S_teleo_worms_clean_20241106.align: Reference DB sequences
- rRNA_12S_teleo_worms_clean_20241106.tax: Reference DB taxonomy
- teleo.align: Reference alignment of the teleo región

- Otutable_c70.txt: Resulting otutable (with no filtering steps applied)
- Metadata.txt: Sample metadata
