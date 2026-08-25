# README: data/raw/salehi/

**Last Updated:** May 7, 2025

## Overview

This directory stores the raw input data required for the Salehi dataset lineage analysis pipeline. The R analysis scripts rely on the precise structure and file contents described herein.

## Directory Contents

1.  **`metadata.csv`**
    * **Description:** Contains essential metadata for all samples and their hierarchical relationships.
    * **Required Columns:**
        * `uid`: Unique identifier for each sample/entry.
        * `parent`: The `uid` of the parent sample, defining lineage connections.
        * `datasetname`: Identifier for the dataset or patient group.
        * `timepoint`: Specifies the collection timepoint for the sample.
        * `PDX_id`: Patient-Derived Xenograft identifier. This influences time delta (`dt`) calculations for specific IDs (e.g., "SA039", "SA906").
        * `library_ids`: Semicolon-separated string of library identifiers. These map metadata entries to copy number data.

2.  **`arm_loci.Rds`**
    * **Description:** An R Data Serialization (RDS) file defining chromosome arm locations. It is used to aggregate binned copy number data.
    * **Required Data Structure:** An R object (e.g., data frame) with at least the following columns:
        * `chrom`: Chromosome identifier (e.g., "1", "X").
        * `arm`: Chromosome arm identifier ("p" or "q").
        * `start`: Genomic start coordinate of the arm.

3.  **Processed lineage inputs**
    * The current simulation pipeline reads `../processed/alfak_inputs/` and does not require the binned `raw_post_jump/` matrices.
    * Those raw matrices are intentionally excluded from this repository; retrieve them from the source dataset if the preprocessing analysis needs to be reproduced.

## Usage Notes

The current pipeline requires `metadata.csv`, `arm_loci.Rds`, and the bundled processed lineage inputs.
