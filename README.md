# A two-component signal transduction system regulates the expression of adhesins and bacteriocins in _Apilactobacillus kunkeei_

[![DOI](https://zenodo.org/badge/github/1361615513.svg)](https://doi.org/10.5281/zenodo.25341912)

Repository containing all the code for the paper "A two-component signal transduction system regulates the expression of adhesins and bacteriocins in _Apilactobacillus kunkeei_".

The code is organized into different folders, each corresponding to a series of analysis in the project. All the pipelines (except the  ```adhesins``` pipeline) include a ```Snakefile``` where the inputs and outputs for each step are defined, and a ```build_DAG.sh``` script to generate a directed acyclic graph (DAG) displaying how the different steps are connected. All the pipelines include Pixi and Anaconda environments, located in folders called ```pixi_<analysis name>```. The packages installed in the Pixi environments can be checked in the ```pixi.toml``` files, and the contents of the Anaconda environments can be checked in the corresponding ```.yml``` files. Note that the environments were created for Linux 64, and may not work properly in other operating systems.

For instructions on the usage of [Pixi](https://pixi.prefix.dev/latest/), [Anaconda](https://www.anaconda.com) and [Snakemake](https://snakemake.readthedocs.io/en/stable/), please check the corresponding guides.

## Genome re-sequencing

Pipeline to process the sequencing reads and assemblies of colonies 01-02 (mucoid) and 09-10 (aggregating) of strain H3B1-04J.

### Input data

| Name	| UGC_ID	| Barcode	| Comments |
|-------|---------|---------|----------|
| H3B1-04J-01	| ps_405_001	| bc1002	| Isolate 01 (Mucoid) |
| H3B1-04J-02	| ps_405_002	| bc1003	| Isolate 02 (Mucoid) |
| H3B1-04J-03	| ps_405_003	| bc1008	| Isolate 09 (Inhibitor) |
| H3B1-04J-04	| ps_405_004	| bc1010	| Isolate 10 (Inhibitor) |

### Pipeline information

The pipeline is summarized by a [rulegraph](genome_resequencing/rulegraph.pdf), and consists of the following scripts:

<details>
  <summary><h3>Pipeline: genome_resequencing</h3></summary>

  The pipeline provides different genome assemblies: first, assemblies produced after computing circular consensus (CCS) on the raw subreads; then, assemblies produced simply by running Flye on the subreads, and last, the combination of the Flye subread assemblies and the assemblies provided directly from the National Genomics Infrastructure (NGI).

<details>
  <summary><h4>Align the reads back to the reference genome</h4></summary>
  
  - 01d-reads2bam.sh:
     - Function: Align the reads back to the reference genome of H3B1-04J.
     - Depends on: Availability of subreads and of the reference genome.
     - Pixi workspace: pixi_genome
     - Pixi environment: genome-analysis
     - Conda environment: pixi_genome/genome_analysis.yml
     - Snakemake rule: align2ref
   
  - 02d-samtools_depth.py:
     - Function: Plot the sequencing depth along the reference genome.
     - Depends on: Script 01d.
     - Pixi workspace: pixi_genome
     - Pixi environment: genome-analysis
     - Conda environment: pixi_genome/genome_analysis.yml
     - Snakemake rule: plot_depth

</details>

<details>
  <summary><h4>CCS assemblies</h4></summary>
  
  - 01c-run_CCS.sh:
     - Function: Run a circular consensus (CCS) on the raw sequencing subreads (BAM format).
     - Depends on: Availability of subreads.
     - Pixi workspace: pixi_genome
     - Pixi environment: genome-analysis
     - Conda environment: pixi_genome/genome_analysis.yml
     - Snakemake rule: run_CCS
   
  - 02c-run_Lima.sh:
     - Function: Demultiplex the CCS reads.
     - Depends on: Script 01c.
     - Pixi workspace: pixi_genome
     - Pixi environment: genome-analysis
     - Conda environment: pixi_genome/genome_analysis.yml
     - Snakemake rule: demux
   
  - 03c-read_QC.py:
     - Function: Run Fastplong on the PacBio reads.
     - Depends on: Scripts 01c-02c.
     - Pixi workspace: pixi_genome
     - Pixi environment: genome-analysis
     - Conda environment: pixi_genome/genome_analysis.yml
     - Snakemake rule: DNA_QC_CCS
   
  - 01a04c-Flye_assembly.sh:
     - Function: Perform a Flye assembly on the CCS reads.
     - Depends on: Scripts 01c-03c<sup>*</sup> (though 03c is only a QC step, not required for any other step to run).
     - Pixi workspace: pixi_assembly
     - Pixi environment: default
     - Conda environment: pixi_assembly/default.yml
     - Snakemake rule: Flye_CCS
   
  - 02a05c-filter_contigs.py:
     - Function: Filter out contigs with low coverage, which are unlikely to be true genomic elements.
     - Depends on: Scripts 01c-03c<sup>*</sup>, 01a04c.
     - Pixi workspace: pixi_genome
     - Pixi environment: default
     - Conda environment: pixi_genome/default.yml
     - Snakemake rule: filter_CCS_contigs
   
  <sup>*</sup>Note that script 03c is a quality control step, which means that all the other steps can run without it.
</details>

<details>
  <summary><h4>Flye subread assemblies</h4></summary>

  - 01a04c-Flye_assembly.sh:
     - Function: Perform a Flye assembly directly on the subreads.
     - Depends on: Availability of the subreads.
     - Pixi workspace: pixi_genome
     - Pixi environment: default
     - Conda environment: pixi_genome/default.yml
     - Snakemake rule: run_Flye_subread
   
  - 02a05c-filter_contigs.py:
     - Function: Filter out contigs with low coverage, which are unlikely to be true genomic elements.
     - Depends on: Script 01a04c.
     - Pixi workspace: pixi_genome
     - Pixi environment: default
     - Conda environment: pixi_genome/default.yml
     - Snakemake rule: filter_subread_contigs
   
  - 03ab-circularize.sh:
    - Function: Set the origin of replication to the dnaA gene, according to previous studies (Tamarit et al., [2015](https://doi.org/10.1093/gbe/evv079))
    - Depends on: Scripts 01a04c, 02a05c.
    - Pixi workspace: pixi_genome
    - Pixi environment: genome-analysis
    - Conda environment: pixi_genome/genome_analysis.yml
    - Snakemake rule: fix_ori

- 04ab-pgvmauve.py:
    - Function: Comparison of the genomes between isolates and with a reference.
    - Depends on: Scripts 01a04c, 02a05c, 03ab.
    - Pixi workspace: pixi_genome
    - Pixi environment: genome-analysis
    - Conda environment: pixi_genome/genome_analysis.yml
    - Snakemake rule: pgv_mauve

</details>

<details>
  <summary><h4>NGI assemblies</h4></summary>
  
  - 02b-reverse_complement.py:
     - Function: Reverse the strand of the genome of isolate 10.
     - Depends on: Snakemake rule 01b.
     - Pixi workspace: pixi_genome
     - Pixi environment: default
     - Conda environment: pixi_genome/default.yml
     - Snakemake rule: reverse_file
   
  - 03ab-circularize.sh:
    - Function: Set the origin of replication to the dnaA gene, according to previous studies (Tamarit et al., [2015](https://doi.org/10.1093/gbe/evv079))
    - Depends on: Script 02b.
    - Pixi workspace: pixi_genome
    - Pixi environment: genome-analysis
    - Conda environment: pixi_genome/genome_analysis.yml
    - Snakemake rule: fix_ori_seq
   
  - 04ab-pgvmauve.py:
    - Function: Comparison of the genomes between isolates and with a reference.
    - Depends on: Scripts 01a04c, 02a05c, 03ab.
    - Pixi workspace: pixi_genome
    - Pixi environment: genome-analysis
    - Conda environment: pixi_genome/genome_analysis.yml
    - Snakemake rule: pgv_mauve_seq

</details>

<details>
  <summary><h4>Combined assemblies</h4></summary>

  Pipeline using the combined assemblies. After the first script, the pipeline branches again into several analyses.
  
  - 05ab-combine_assemblies.py:
    - Function: Use the chromosome assemblies from HGAP (NGI) and the plasmid assemblies from Flye.
    - Depends on: Scripts 01a04c, 02a05c, 02b, 03ab (both the NGI and the Flye pipelines).
    - Pixi workspace: pixi_genome
    - Pixi environment: genome-analysis
    - Conda environment: pixi_genome/genome_analysis.yml
    - Snakemake rule: combine_assemblies
   
  <details>
  <summary><h5>Blast comparison</h5></summary>

  The aim of this pipeline is to compare the assemblies to each other through BLASTN to identify mutations at the sequence level.

  - 06ab01h-compare_assemblies.py:
    - Function: Run BLASTN to compare the combined assemblies to each other.
    - Depends on: Scripts 01a04c, 02a05c, 02b, 03ab (both the NGI and the Flye pipelines), 05ab.
    - Pixi workspace: pixi_genome
    - Pixi environment: genome-analysis
    - Conda environment: pixi_genome/genome_analysis.yml
    - Snakemake rule: blast_comparison

  </details>

  <details>
  <summary><h5>Annotations</h5></summary>

  The aim of this pipeline is to annotate the new assemblies and enhance the annotations with eggNOG-mapper.

  - 01e-modify_gff.py:
    - Function: Modify the NCBI IDs of the CDS in the GFF file so that it can be used with emapper2gbk.
    - Depends on: Availability of the GFF file.
    - Pixi workspace: pixi_genome
    - Pixi environment: default
    - Conda environment: pixi_genome/default.yml
    - Snakemake rule: modify_gﬀ

  - 06ab01ef-prokka.sh:
    - Function: Annotate the genome assemblies with Prokka.
    - Depends on: Scripts 01a04c, 02a05c, 02b, 03ab (both the NGI and the Flye pipelines), 05ab.
    - Pixi workspace: pixi_genome
    - Pixi environment: genome-analysis
    - Conda environment: pixi_genome/genome_analysis.yml
    - Snakemake rule: prokka_annot
 
  - 07ab02e-emapper2gbk.sh:
    - Function: Use emapper2gbk to incorporate eggNOG-mapper annotations into the GenBank file.
    - Depends on: Scripts 01a04c, 02a05c, 02b, 03ab (both the NGI and the Flye pipelines), 05ab, 01e, 06ab01ef, eggNOG-mapper annotations.
    - Pixi workspace: pixi_genome
    - Pixi environment: annotations
    - Conda environment: pixi_genome/annotations.yml
    - Snakemake rule: emapper2gbk

  - 08ab03e-add_loctags_gbk.py:
    - Function: Add the locus tags to the new GenBank file.
    - Depends on: Scripts 01a04c, 02a05c, 02b, 03ab (both the NGI and the Flye pipelines), 05ab, 01e, 06ab01ef, eggNOG-mapper annotations, 07ab02e.
    - Pixi workspace: pixi_genome
    - Pixi environment: default
    - Conda environment: pixi_genome/default.yml
    - Snakemake rule: update_ref_gbk

  </details>

  <details>
  <summary><h5>Annotation BLAST</h5></summary>

  The aim of this pipeline is to use BLASTN to compare all the annotated CDS in the new assemblies to the reference assembly.

  - 06ab01ef-prokka.sh:
    - Function: Annotate the genome assemblies with Prokka.
    - Depends on: Scripts 01a04c, 02a05c, 02b, 03ab (both the NGI and the Flye pipelines), 05ab.
    - Pixi workspace: pixi_genome
    - Pixi environment: genome-analysis
    - Conda environment: pixi_genome/genome_analysis.yml
    - Snakemake rule: prokka_annot
   
  - 07ab02f-blast_prokka.py:
    - Function: Use BLASTN to compare the Prokka annotations to the reference genome.
    - Depends on: Scripts 01a04c, 02a05c, 02b, 03ab (both the NGI and the Flye pipelines), 05ab, 06ab01ef.
    - Pixi workspace: pixi_genome
    - Pixi environment: genome-analysis
    - Conda environment: pixi_genome/genome_analysis.yml
    - Snakemake rule: all_blast
   
  - 08ab03f-parse_blast.py:
    - Function: Based on the BLASTN results, identify the mutated genes between assemblies.
    - Depends on: Scripts 01a04c, 02a05c, 02b, 03ab (both the NGI and the Flye pipelines), 05ab, 06ab01ef, 07ab02f.
    - Pixi workspace: pixi_genome
    - Pixi environment: genome-analysis
    - Conda environment: pixi_genome/genome_analysis.yml
    - Snakemake rule: get_diﬀerences

  </details>
   
</details>
</details>

## Transcriptomics

Pipeline to carry out the differential gene expression analysis, excluding genes for ribosomal RNAs. Gene expression was assessed between mucoid and aggregating clones and with and without sucrose, always in the stationary phase.

### Input data

| Isolate	| Medium	| Replicates	|
|-------|---------|---------|
| H3B1-04J-01	| fMRS	| 5	|
| H3B1-04J-01	| fMRS-S	| 5	|
| H3B1-04J-02	| fMRS	| 5	|
| H3B1-04J-02	| fMRS-S	| 5	|
| H3B1-04J-09	| fMRS	| 5	|
| H3B1-04J-09	| fMRS-S	| 5	|
| H3B1-04J-10	| fMRS	| 5	|
| H3B1-04J-10	| fMRS-S	| 5	|

>fMRS = MRS medium with 0.5% fructose

>fMRS-S = MRS medium with 0.5% and 5% sucrose

Detailed sample metadata is available [here](transcriptomics/meta/metadata.VF-3336.csv).

### Pipeline information

The pipeline is summarized by a [rulegraph](transcriptomics/rulegraph.pdf), and consists of the following scripts:

<details>
  <summary><h3>Pipeline: transcriptomics</h3></summary>

  - 01-index_genome.sh:
    - Function: Indexing the reference genome of strain H3B1-04J with BWA.
    - Depends on: Availability of reference genome.
    - Pixi workspace: pixi_transcript
    - Pixi environment: rnaseq
    - Conda environment: pixi_transcript/rnaseq.yml
    - Snakemake rule: index_genome
   
  - 02-read_QC.sh:
    - Function: Read quality control pre-trimming with FastQC and MultiQC.
    - Depends on: Availability of RNA-seq reads.
    - Pixi workspace: pixi_transcript
    - Pixi environment: rnaseq
    - Conda environment: pixi_transcript/rnaseq.yml
    - Snakemake rule: RNA_read_QC_pre_trimming
   
  - 02-read_trimming.sh:
    - Function: Trim the reads based on the results from the quality control. The file with adapter sequences can be found [here](transcriptomics/adapters/adapters.fasta).
    - Depends on: Script 02-read_QC.sh (only to decide which parameters to use), availability of RNA-seq reads.
    - Pixi workspace: pixi_transcript
    - Pixi environment: rnaseq
    - Conda environment: pixi_transcript/rnaseq.yml
    - Snakemake rule: trim_reads

  - 02-read_QC.sh:
    - Function: Read quality control post-trimming with FastQC and MultiQC.
    - Depends on: Script 02-read_trimming.py
    - Pixi workspace: pixi_transcript
    - Pixi environment: rnaseq
    - Conda environment: pixi_transcript/rnaseq.yml
    - Snakemake rule: RNA_read_QC_post_trimming

  - 03-read_alignment.sh:
    - Function: Align the reads to the reference genome with BWA.
    - Depends on: Scripts 01-02.
    - Pixi workspace: pixi_transcript
    - Pixi environment: rnaseq
    - Conda environment: pixi_transcript/rnaseq.yml
    - Snakemake rule: align2fna

  <details>
  <summary><h4>Coverage checks</h4></summary>
    
  - 04-coverage.py:
    - Function: Calculate and plot coverage per position using the read alignment (BAM) from the previous step.
    - Depends on: Scripts 01-03.
    - Pixi workspace: pixi_transcript
    - Pixi environment: rnaseq
    - Conda environment: pixi_transcript/rnaseq.yml
    - Snakemake rule: plot_coverage
   
  - 05-picard.sh:
    - Function: Run Picard Tools on the BAM files to get statistics.
    - Depends on: Scripts 01-03.
    - Pixi workspace: pixi_transcript
    - Pixi environment: rnaseq
    - Conda environment: pixi_transcript/rnaseq.yml
    - Snakemake rule: picard_tools

  </details>

  - 06-read_counts.sh:
    - Function: Count the reads that map to every gene.
    - Depends on: Scripts 01-03.
    - Pixi workspace: pixi_transcript
    - Pixi environment: rnaseq
    - Conda environment: pixi_transcript/rnaseq.yml
    - Snakemake rule: count_genes
   
  - 06.1-read_count_stats.py:
    - Function: Retrieve the read count statistics.
    - Depends on: Scripts 01-03, 06.
    - Pixi workspace: pixi_transcript
    - Pixi environment: default
    - Conda environment: pixi_transcript/default.yml
    - Snakemake rule: count_stats
   
  - 07-calculate_TPM.py:
    - Function: Calculate the transcripts per million (TPM) mapping to each gene.
    - Depends on: Scripts 01-03, 06.
    - Pixi workspace: pixi_transcript
    - Pixi environment: default
    - Conda environment: pixi_transcript/default.yml
    - Snakemake rule: get_TPM_formula
   
  - 08-prefilter_counts.py:
    - Function: Filter out the counts of non-coding RNAs.
    - Depends on: Scripts 01-03, 06.
    - Pixi workspace: pixi_transcript
    - Pixi environment: default
    - Conda environment: pixi_transcript/default.yml
    - Snakemake rule: filter_counts
   
  - 09-filter_counts.py:
    - Function: Parse counts and remove genes with low counts based on TPM.
    - Depends on: Scripts 01-03, 06-08.
    - Pixi workspace: pixi_transcript
    - Pixi environment: default
    - Conda environment: pixi_transcript/default.yml
    - Snakemake rule: parse_counts
   
  - 10-saturation_analysis.R:
    - Function: Run a saturation analysis to check that the sequencing depth is sufficient to detect all the expressed genes.
    - Depends on: Scripts 01-03, 06-09.
    - Pixi workspace: pixi_transcript
    - Pixi environment: renv
    - Conda environment: pixi_transcript/renv.yml
    - Snakemake rule: saturation
   
  - 11-dif_expression.R:
    - Function: Run a differential expression analysis with DESeq2.
    - Depends on: Scripts 01-03, 06-09.
    - Pixi workspace: pixi_transcript
    - Pixi environment: renv
    - Conda environment: pixi_transcript/renv.yml
    - Snakemake rule: differential_expression
   
  - 12-modify_annot.py:
    - Function: Add the refined annotations from the ```genome_resequencing``` pipeline.
    - Depends on: Scripts 01-03, 06-09, 11.
    - Pixi workspace: pixi_transcript
    - Pixi environment: default
    - Conda environment: pixi_transcript/default.yml
    - Snakemake rule: add_improved_annotations

  - 13-volcano_plots.R:
    - Function: Generate Volcano plots from the differential expression results.
    - Depends on: Scripts 01-03, 06-09, 11-12.
    - Pixi workspace: pixi_transcript
    - Pixi environment: renv
    - Conda environment: pixi_transcript/renv.yml
    - Snakemake rule: volcano_plots

</details>

## Proteomics

Pipeline to perform a proteomics differential expression analysis of the extracellular proteins in mucoid (isolate 01) and aggregating (isolate 02) colonies, with and without sucrose and both in the exponential and stationary phases.

### Input data

| Isolate	| Medium	| Growth phase | Dextranase | Replicates	|
|-------|---------|---------|--------|--------|
| H3B1-04J-01	| fMRS	| Log	| N | 3 |
| H3B1-04J-01	| fMRS	| Stat	| N | 3 |
| H3B1-04J-01	| fMRS	| Stat	| Y | 3 |
| H3B1-04J-01	| fMRS-S	| Log	| N | 1<sup>*</sup> |
| H3B1-04J-01	| fMRS-S	| Stat	| Y | 3 |
| H3B1-04J-09	| fMRS	| Log	| N | 3 |
| H3B1-04J-09	| fMRS	| Stat	| N | 3 |
| H3B1-04J-09	| fMRS-S	| Log	| N | 3 |
| H3B1-04J-09	| fMRS-S	| Stat	| N | 3 |

<sup>*</sup>Two replicates failed due to the slime in the samples.

### Pipeline information
Only the steps before running Perseus are included in the Snakemake pipeline, since Perseus must be installed and run through its graphical interface. Scripts ```04a-parse_Perseus.py``` and ```05a-volcano_proteomics.R``` must be run after performing the differential expression analysis in Perseus.

<details>
  <summary><h3>Pipeline: proteomics</h3></summary>

  The pipeline consists of the following scripts:

  <details>
  <summary><h4>Before running Perseus</h4></summary>

  This pipeline is summarized by a [rulegraph](proteomics/rulegraph.pdf).

  - 01-parse_proteomics.py:
    - Function: Convert Excel proteomics results to tabular files.
    - Depends on: Excel file with all the proteomic results, including peptide LFQs.
    - Pixi workspace: pixi_proteome
    - Pixi environment: default
    - Conda environment: pixi_proteome/default.yml
    - Snakemake rule: parse_MS
   
  - 02-add_SP.py:
    - Function: Add signal peptides predicted by SP (run online) to the parsed proteomics results.
    - Depends on: Script 01.
    - Pixi workspace: pixi_proteome
    - Pixi environment: default
    - Conda environment: pixi_proteome/default.yml
    - Snakemake rule: add_SignalP
   
  - 03-run_DeepTMHMM.py:
    - Function: Run DeepTMHMM to predict transmembrane helices.
    - Depends on: FASTA file with all the proteins in the reference genome of strain H3B1-04J.
    - Pixi workspace: pixi_proteome
    - Pixi environment: default
    - Conda environment: pixi_proteome/default.yml
    - Snakemake rule: DeepTMHMM
   
  - 03-run_Phobius.sh:
    - Function: Run Phobius to predict transmembrane helices.
    - Depends on: FASTA file with all the proteins in the reference genome of strain H3B1-04J.
    - Pixi workspace: pixi_proteome
    - Pixi environment: default
    - Conda environment: pixi_proteome/default.yml
    - Snakemake rule: Phobius
   
  - 04-combine_TMH_predictions.py:
    - Function: Add the transmembrane predictions supported by both methods to the parse file with signal peptide information.
    - Depends on: Scripts 01-03.
    - Pixi workspace: pixi_proteome
    - Pixi environment: default
    - Conda environment: pixi_proteome/default.yml
    - Snakemake rule: Phobius

  </details>

  <details>
  <summary><h4>After running Perseus</h4></summary>

  Running Perseus can be considered as step ```03a``` of this part of the pipeline. Note that these scripts are not included in the Snakemake pipeline.

   - 04a-parse_Perseus.py:
     - Function: Parse the differential expression proteomics results from Perseus.
     - Depends on: Scripts 01-02, step 03a (Perseus).
     - Pixi workspace: pixi_proteome
     - Pixi environment: default
     - Conda environment: pixi_proteome/default.yml
   
  - 05a-volcano_proteomics.R:
    - Function: Create Volcano plots of the Perseus results
    - Depends on: Scripts 01-02, step 03a, script 04a.
    - Pixi workspace: pixi_proteome
    - Pixi environment: DEP
    - Conda environment: pixi_proteome/dep.yml

  </details>

</details>

## Analysis of adhesins and of the two component system (TCS)

This pipeline recovers the sequences of the two-component system (response regulator and histidine kinase) and of the most differentially expressed secreted proteins from a representative set of _A. kunkeei_ genomes and builds phylogenetics trees and plots the regions of the genome where the genes are located. Intergenic regions are also retrieved and aligned to search for a possible promoter.

### Pipeline information

In this pipeline, all the scripts are run in the same environment:

- Pixi workspace: pixi_adhesins
- Pixi environment: default
- Conda environment: pixi_adhesins/default.yml

<details>
  <summary><h3>Pipeline: adhesins</h3></summary>
  
  The main pipeline consists of the retrieval of protein sequences, sequence alignment and building of phylogenetic trees:

  - 01-run_interpro.sh and 01-run_interpro_extra.sh:
     - Function: Run InterProScan domain predictions on the proteins from the reference genomes.
     - Depends on: FASTA file with all the proteins in the reference _A. kunkeei_ genomes. If all the files are located in the same folder, only one of the scripts is needed.
   
  - 02-modify_interpro_ids.py:
    - Function: Add locus tags to the InterProScan outputs.
    - Depends on: Scripts 01.

  - 03-retrieve_all_adhesins.py:
     - Function: Retrieve the locus tags and protein sequences of the proteins of interest in the reference genomes.
     - Depends on: Scripts 01-02.
   
  - 04-align_sequences.sh:
    - Function: Align the sequences of each protein type separately and create phylogenetic trees.
    - Depends on: Scripts 01-03.

  - 05-plot_tree.py:
     - Function: Plot the phylogenetic trees created in the previous step.
     - Depends on: Scripts 01-04.
   
  <details>
  <summary><h4>TCS pipeline</h4></summary>
   
  - 03a-get_RR_HK.py:
    - Function: Retrieve the protein sequences of the proteins from the TCS from all the reference genomes.
    - Depends on: Scripts 01-02.
   
  - 04a-plot_RR_HK_trees.py:
    - Function: Plot the phylogenetic trees of the proteins from the TCS
    - Depends on: Scripts 01-02, 03a.

  </details>

  <details>
  <summary><h4>Genomic and intergenic regions</h4></summary>
   
  - 04b-plot_all_adhesin_regions.py:
    - Function: Run BLASTN to compare the genomes of all the reference strains, and plot the regions of the genome with the genes of interest, including differentially expressed genes and the TCS genes.
    - Depends on: Genome FASTA files and GenBank files, selection of a conserved gene close to the location of the genes of interest to establish the position of the segment to be plotted (recommended to run after scripts 01-03, 03a).
   
  - 04c-get_intergenic.py:
    - Function: Retrieve intergenic regions to search for shared promoters.
    - Depends on: Availability of GenBank files, list of locus tags (recommended to run after scripts 01-03, 03a).

  </details>
  
</details>



## Homolog searches

Pipeline to search for homologs of the response regulator that is mutated in mucoid phenotypes, and of the histidine kinase that is likely part of the same two-component system. The pipeline is summarized in a [rulegraph](blast_searches/rulegraph.pdf).

### Pipeline information

In this pipeline, all the scripts are run in the same environment:

- Pixi workspace: pixi_phylo
- Pixi environment: default
- Conda environment: pixi_phylo/default.yml

<details>
  <summary><h3>Pipeline: blast_searches</h3></summary>

  - 01-merge_blastp_info.py:
    - Function: Merge BLASTp outputs (hits and descriptions) into a single file.
    - Depends on: Two files from BLAST, one with alignment hits and another from hit descriptions.
    - Snakemake rule: parse_blastp

  - 02-get_faa.py:
    - Function: Save protein homologs to a FASTA file.
    - Depends on: Script 01 (to select the accessions).
    - Snakemake rule: get_faa

  - 03-align_seqs.py:
    - Function: Align all the homolog sequences with MAFFT L-INS-i.
    - Depends on: Scripts 01-02
    - Snakemake rule: align_seqs

  - 04-run_iqtree.py:
    - Function: Run IQtree of the alignments to create phylogenetic trees.
    - Depends on: Scripts 01-03
    - Snakemake rule: run_IQtree

  - 05-ete4_plot.py:
    - Function: Plot the phylogenetic trees with ete4, adding information on the percentage of identity between genes.
    - Depends on: Two files from BLAST, one with alignment hits and another from hit descriptions.
    - Snakemake rule: gparse_blastp

  - aln_ident.py:
    - Function: Script to calculate the percentages of identity between the response regulator and its homologs and the transcription factor and its homologs.
    - Depends on: Selection of reference homologs.
    - Snakemake rule: None, the script is independent from the pipeline.


</details>
