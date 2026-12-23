---
title: 'beav: Bacterial Element Annotation reVamped'
tags:
  - Nextflow
  - nf-core
  - genome annotation
  - bacteria
authors:
  - name: Ammon Larsen
    orcid: 0009-0001-1583-664X
    affiliation: 1
  - name: Alexandra Weisberg
    orcid: 0000-0002-0045-1368
    affiliation: 1
  - name: Arafat Rahman
    orcid: 0000-0003-4222-9615
    affiliation: 1
  - name: Jewell Jung
    orcid: 0009-0009-3925-5178
    affiliation: 1
affiliations:
  - name: Department of Botany and Plant Pathology, Oregon State University, United States
    index: 1
    ror: 00ysfqy60
date: 6 December 2026
bibliography: paper.bib

---

# Summary

beav (Bacterial Element Annotation reVamped) is a bioinformatics pipeline that takes bacterial genome assemblies in either raw fasta format or pre-existing genbank-format annotations, and annotates various genes, mobile genetic elements (plasmids, ICEs, and prophages), biosynthetic gene clusters, and many other elements. beav can generate gene annotations for raw assemblies, or add additional features to pre-existing annotations. beav then combines all annotations into a single output in common formats (fna, faa, gbk, gff3) and visualizes them in a `Circos` plot. An optional pipeline also provides Agrobacterium-specific annotations. This is an nf-core style repackaged version of a pre-existing shell pipeline (https://journals.asm.org/doi/10.1128/msphere.00209-24) with many functional and QOL updates.


# Statement of need

Genome sequencing is increasingly becoming more available and accurate, and provides a significant amount of useful data for any biologically relevant field. Interpreting this data, however, is the main challenge for researchers mainly due to the computationally intense problems that arise with the sheer volume of data contained in sequenced genomes. The vast array of both interspecies and intraspecies variation adds to these difficulties. After creating a model of the organisms sequence from raw sequence reads (assembly), researchers still need to assign functions to many of the genes. Thankfully, motifs and patterns observed over decades of sequencing allows creation of automatic gene annotation pipelines that are tailored to various subsets of organisms such as bacteria.

`nf-core/beav` was created to provide an easy and intuitive way for researchers to submit bacterial assemblies for automatic annotation of bacterial genes and genetic motifs. Many tools that had previously been difficult to install, run, and organize, are packaged as features of `nf-core/beav`.

# State of the field

`Nextflow` was created in 2013 as an open source bioinformatics pipeline designer. `nf-core` is the dedicated community for standardized Nextflow pipelines and has existed for 8 years. `nf-core` allows submission of pipelines that provide wide-purpose usage in bioinformatics research. Some generalized annotation pipelines exist (`nf-core/genomeannotation`, `nf-core/phageannotator`, `nf-core/proteinannotator`) but they are surface level and not specific to bacteria. `nf-core/funcscan` provides some annotation for bacterial assemblies, namely using the programs `Bakta` and `antiSMASH` in common with `nf-core/beav`, but it focuses heavily on screening for antibiotic resistance. `nf-core/bacmodel` also exists as an annotation pipeline that runs the programs `Bakta` and `MacSyFinder` in common with `nf-core/beav`, but its focus is on modeling metabolic pathways and phenotype prediction. 

`nf-core/beav` goes into more depth than other bacterial annotation pipelines and annotates a broad range of bacterial elements using many tools and automatically aggregates the outputs into common file formats (fasta, genbank), visualizes the outputs with a `Circos` plot, and includes an html with all annotations in a list as well as a summary tsv.

`nf-core/bacass` is a bacterial sequence assembler that may work directly upstream of `nf-core/beav`, which automatically skips the shared `Bakta` step for files that have already been `Bakta` annotated.

`beav` was originally built as a standalone bash shell pipeline, but faced many issues. The main problem was that `beav` had to solve a single environment for all the programs it used, which lead to a lot of dependency mismatches. `nf-core/beav` solves this problem by keeping each tool in a separate environment using `Nextflow` and following the guidelies of nf-core.

# Software design

`nf-core/beav` is a pipeline that runs on `Nextflow`, which is built with DSL and designed to run on a variety of filesystems and executors. `Nextflow` allows automated handoff of one modules output to the next, with parameters for tweaking the tools it uses. `Nextflow` isolates its processes, preventing environment clashes and enabling a wide range of tools to be used in tandem and in sequence. This also makes it possible for many different programming languages to be involved in the workflow. `nf-core/beav` utilizes shell scripting, `Python`, `Perl`, and previously created processes from `nf-core/modules` that package annotation tools. Each process may use either docker containers, singularity/apptainer containers, or conda environments. Users can input any type of file as long as it contains the nucleotide sequence, and can also input a comma-delimited list of files, a directory of files, or a list of directories. `nf-core/beav` automatically filters files that are not in the correct format and warns the user without interrupting the pipeline.

`nf-core` standardizes the layout of `Nextflow` pipelines, and provides a remote repository for completed and reviewed pipelines to be stored. These published pipelines can be called using the `nf-core` software without directly installing them. Individual users can call the pipeline using a parameters file, allowing intuitive user personalization. `nf-core` also encourages the publishing of standalone process modules developed for a workflow, and `nf-core/beav` presents many tools that are not yet part of `nf-core/modules`.

# Research impact statement

`beav` has already established itself as a powerful pipeline for genomic researchers working with bacteria, especially in agricultural fields. The program has been cared for since early 2023 by several members of a dedicated plant pathology laboratory at Oregon State University.

The `nf-core/beav` pipeline has been submitted to `nf-core` for reviewal, and the overall feedback has been positive. The program is poised to establish itself as the main bacterial element annotation pipeline, especially for researchers working with agrobacterium/rhizobium and other plant bacterial pathogens. The program is non-destructive, and can be used as a downstream visualizer for presentations, or an upstream tool to make genetic element comparison between many assmeblies simple and parallelized.

# Figures

![nf-core/beav workflow schematic.](docs/images/nf-core-beav_workflow.png)

![nf-core/beav logo.](docs/images/nf-core-beav_logo_dark.png)

# AI usage disclosure

The following generative AI tools were used for assistance in the bug fixing stages of developing this pipeline: ChatGPT, Gemini via Google search, GitHub Copilot via Visual Studio Code, and Claude. All generated code was reviewed and tested by a human before inclusion in the pipeline. No AI was used for writing of supporting documentation, writing of this manuscript, or creation of figures.

# Acknowledgements

We acknowledge contributions from the department of Botany and Plant Pathology at Oregon State University, as well as guidance by the nf-core team for pipeline development.

# References