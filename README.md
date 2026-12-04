# erinyoung/hoodoos

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/erinyoung/hoodoos)
[![GitHub Actions CI Status](https://github.com/erinyoung/hoodoos/actions/workflows/nf-test.yml/badge.svg)](https://github.com/erinyoung/hoodoos/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/erinyoung/hoodoos/actions/workflows/linting.yml/badge.svg)](https://github.com/erinyoung/hoodoos/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/erinyoung/hoodoos)



## THIS WORKFLOW IS UNDER CONSTRUCTION

Seriously, nothing is connected.












## Introduction

**erinyoung/hoodoos** is a bioinformatics pipeline that complements [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) clusters with local phylogenetics, SNP matrices, and dashboard-ready antimicrobial resistance (AMR) tables for local public health surveillance and epidemiological investigation.

### Why Use `hoodoos`?

Standard sequence typing often leaves gaps when investigating potential transmission:
* Clusters can span multiple MLST types, so grouping strictly by sequence type can miss related cases.
* Some pathogens have low MLST diversity (for example, *Acinetobacter baumannii* is predominantly MLST type 2), making MLST too coarse to separate distinct transmission events.

Because jurisdiction isolates are already submitted to the SRA, `hoodoos` leverages Pathogen Detection clusters to identify candidate transmission groups and pairs external Pathogen Detection outputs with local sequence analysis:
* Dual Newick trees per cluster: Combines the Pathogen Detection tree (`.nwk`) with a local SKA2 / IQ-TREE phylogenetic tree.
* Dual SNP outputs per cluster: Pairs Pathogen Detection SNP matrix data with local SKA2 / IQ-TREE SNP cluster results so epidemiologists can compare cluster structure and prioritize follow-up.
* Tidy AMR tables: Formats AMR findings into clean tabular outputs suited for local dashboards.

```mermaid
flowchart TD
    subgraph Inputs["Inputs & Config"]
        TSV["Sample Sheet TSV\n(BioSample Accession, Genome Accession, file moves)"]
        FASTA["Local Assemblies\n(fasta_dir / *.fasta.gz)"]
        PARAMS["Parameters\n(bioproject, filter_amr, filter_organisms,\nmin_size, max_size, min_date, max_date, recent_months)"]
    end

    subgraph PD["NCBI Pathogen Detection"]
        QUERY["PATHOGEN_DETECTION_QUERY\n(Match BioSamples, filter clusters,\ndate window, size, and AMR)"]
        PD_DL["Download PD Cluster Files\n(SNP matrix & .nwk tree\nper recent cluster)"]
        AMR_TIDY["Tidy AMR Table\n(Dashboard-ready AMR format)"]
    end

    subgraph LOCAL["Per-Cluster Local Phylogenetics"]
        MATCH["Match Cluster Isolates\nto Local .fasta.gz Assemblies"]
        SKA2["SKA2\n(Sketches & alignment)"]
        IQTREE["IQ-TREE\n(Phylogenetic tree & SNP outputs)"]
    end

    subgraph OUT["Epidemiology & Dashboard Outputs"]
        OUT_NWK["2 Newick Trees per Cluster\n(PD .nwk + SKA2/IQ-TREE .nwk)"]
        OUT_SNP["2 SNP Outputs per Cluster\n(PD SNP matrix + local SNP cluster)"]
        OUT_AMR["Tidy AMR Output\n(For local epi dashboard)"]
    end

    TSV --> QUERY
    PARAMS --> QUERY
    QUERY --> AMR_TIDY
    QUERY --> PD_DL
    QUERY --> MATCH
    FASTA --> MATCH

    MATCH --> SKA2
    SKA2 --> IQTREE

    PD_DL --> OUT_NWK
    PD_DL --> OUT_SNP
    IQTREE --> OUT_NWK
    IQTREE --> OUT_SNP
    AMR_TIDY --> OUT_AMR
```

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

### Input Sample Sheet and Assemblies

Prepare a tab-separated (`.tsv`) sample sheet containing your isolate identifiers—at minimum columns matching `--biosample_column` (default: `BioSample Accession`) and `--name_column` (default: `Lab Accession` or `Genome Accession`), plus any metadata or file-movement columns you track locally:

`samples.tsv`:

```tsv
BioSample Accession	Genome Accession	Previous Path	Current Path
SAMN12345678	GCA_028635255.3	/old/path/GCA_028635255.3.fasta.gz	/Volumes/NGS_2/pulsenet_and_arln/fastas/GCA_028635255.3.fasta.gz
```

Each row represents an isolate assembly (<Genome Accession>.fasta.gz) located in `--fasta_dir` (default: /Volumes/NGS_2/pulsenet_and_arln/fastas).

### Running the Pipeline

Now, run the pipeline using:
```bash
nextflow run erinyoung/hoodoos \
   -profile <docker/singularity/apptainer/conda/.../institute> \
   --input samples.tsv \
   --fasta_dir /Volumes/NGS_2/pulsenet_and_arln/fastas \
   --outdir <OUTDIR>
```

Filter clusters and AMR results by BioProject, organism, cluster size, collection date window, or recency:
```bash
nextflow run erinyoung/hoodoos \
   -profile <docker/singularity/apptainer/conda/.../institute> \
   --input samples.tsv \
   --fasta_dir /Volumes/NGS_2/pulsenet_and_arln/fastas \
   --bioproject PRJNA812595,PRJNA288601 \
   --filter_amr bla \
   --recent_months 3 \
   --outdir <OUTDIR>
```
> [!WARNING]

> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files). 


### Details Matched to Your Setup

* TSV format & columns: Matches `test_samples.tsv`, `BioSample Accession`, and `Genome Accession` / `Lab Accession` rather than FASTQ pairs.
* Assembly lookup: Points to `--fasta_dir` (`<Genome Accession>.fasta.gz`) and preserves the `nf-core` parameter-passing warning at the bottom.


## Credits

erinyoung/hoodoos was originally written by Erin Young.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use erinyoung/hoodoos for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
