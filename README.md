# GitHub repository for the manuscript entitled: "Characterization of DNA methylation profiles obtained from long-read sequencing of 12,983 All of Us participants"

## Description

`master_aou_DNAm.Rmd` is a master file that details all of the steps performed in this project to build quality-controlled CpG methylation and coverage matrices from PacBio and Oxford Nanopore (ONT) long-read whole-genome sequencing (lrWGS) in the All of Us Research Program (v9), and to conduct downstream analyses. Within this master file, the commands and workflows used to call scripts are detailed. These scripts are located in folders named `./pacbio`, `./ont`, `./downstream_analysis` and `./sensitivity_analysis`. Within each folder, scripts are organized by file type: `./wdl`, `./python`, `./R`, `./bash` and `./scripts` (awk).

## Data access

All analyses were performed within the All of Us Researcher Workbench 2.0 (Controlled Tier). This repository contains code only, and no participant-level data or derived outputs are included. The long-read sequencing data are available to registered researchers with Controlled Tier access through the [All of Us Researcher Workbench](https://www.researchallofus.org/). Following the All of Us Data and Statistics Dissemination Policy, no participant counts between 1 and 20 are reported. Bucket paths in the scripts are placeholders (`gs://<your-bucket>/...`), and `YOUR_GOOGLE_PROJECT` refers to the user's Google billing project. 
The quality-controlled CpG methylation and coverage matrices for PacBio and ONT lrWGS, together with the associated QC files, will be made available to registered All of Us researchers with Controlled Tier access through the All of Us Researcher Workbench 2.0, upon request.
