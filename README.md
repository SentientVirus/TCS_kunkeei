# A two-component signal transduction system regulates the expression of adhesins and bacteriocins in _Apilactobacillus kunkeei_


Repository containing all the code for the paper "A two-component signal transduction system regulates the expression of adhesins and bacteriocins in _Apilactobacillus kunkeei_".

The code is organized into different folders, each corresponding to a series of analysis in the project:

## Genome re-sequencing

Pipeline to process the sequencing reads and assemblies of colonies 01-02 (mucoid) and 09-10 (aggregating) of strain H3B1-04J.
The pipeline consists of the following scripts:

<details>
  <summary><h3>genome_resequencing</h3></summary>

  - 01c-run_CCS.sh:
     - Function: Run a circular consensus (CCS) on the raw sequencing subreads (BAM format).
     - Depends on: Availability of subreads.
     - Workspace: pixi_genome
     - Environment: genome_analysis
   
  - 02c-run_Lima.sh:
     - Function: Demultiplex the CCS reads.
     - Depends on: Script 01c.
     - Workspace: pixi_genome
     - Environment: genome_analysis

</details>

## Transcriptomics

## Proteomics

## Analysis of adhesins and of the two component system (TCS)

## Homolog searches
