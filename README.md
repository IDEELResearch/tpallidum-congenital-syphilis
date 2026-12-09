# tpallidum-congenital-syphilis
Workflows for variant calling of *Treponema pallidum* subsp. *pallidum* whole-genome Illumina data, developed for the manuscript "**The missed opportunity of a case of congenital syphilis provides a genomic and structural roadmap for deconvoluting placental invasion by *Treponema pallidum***."

## Repository overview

This repository contains pipelines for:

- Calling variants from whole-genome Illumina reads mapped to the SS14 reference genome (CP004011.1) (`variant calling` folder).
- Population genomic analysis (`analysis` folder).

### Illumina variant calling

The `tpa_VariantCalling_SS14.smk` workflow performs read QC, host removal, alignment, post-alignment filtering, and GATK4-based variant calling for the SS14 sublineages.

#### Main processing steps

- **Pre-alignment QC:** Adapter trimming with Trimmomatic; host read removal and broken read repair with BBMap; and contamination estimation with seqtk and StrainSeeker.
- **Alignment:** BWA-MEM mapping to the Nichols and SS14 references, sorting, flagstat, flag-based filtering, duplicate marking, and mate fixing with Picard and samtools.
- **Post-alignment QC:** Removal of high-mismatch, short, soft- or hard-clipped, chimeric, low-quality (MAPQ < 40), and singleton reads using bamutils, samtools, and Picard.
- **Variant calling:** GATK4 HaplotypeCaller variant calling and variant filtration.

### Dependencies

The workflow assumes a Linux/HPC environment with module and conda support.
