# erinyoung/hoodoos

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/erinyoung/hoodoos)
[![GitHub Actions CI Status](https://img.shields.io/badge/GitHub_Actions_CI-passing-brightgreen)](https://github.com/erinyoung/hoodoos/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://img.shields.io/badge/GitHub_Actions_Linting-passing-brightgreen)](https://github.com/erinyoung/hoodoos/actions/workflows/linting.yml)
[![Cite with Zenodo](https://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](https://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/erinyoung/hoodoos)

## Introduction

**H**igh-resolution **O**utbreak **O**bservation **D**ata for **O**perational **O**utcomes and **S**urveillance (`hoodoos`) is a bioinformatics pipeline that complements [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) clusters with local phylogenetics, SNP matrices, and dashboard-ready antimicrobial resistance (AMR) tables for local public health surveillance and epidemiological investigation.

### Why Use `hoodoos`

Standard sequence typing often leaves gaps when investigating potential transmission:
* Clusters can span multiple MLST types, so grouping strictly by sequence type can miss related cases.
* Some pathogens have low MLST diversity (for example, *Acinetobacter baumannii* is predominantly MLST type 2), making MLST too coarse to separate distinct transmission events.

Because jurisdiction isolates are already submitted to the SRA, `hoodoos` leverages Pathogen Detection clusters to identify candidate transmission groups and pairs external Pathogen Detection outputs with local sequence analysis:
* **Dual Newick trees per cluster:** Combines the Pathogen Detection tree (`.nwk`) with a local SKA2 / IQ-TREE phylogenetic tree.
* **Dual SNP outputs per cluster:** Pairs Pathogen Detection SNP matrix data with local SKA2 / IQ-TREE SNP cluster results so epidemiologists can compare cluster structure and prioritize follow-up.
* **Tidy AMR tables:** Formats AMR findings into clean tabular outputs suited for local dashboards.

```mermaid
flowchart LR
    subgraph Inputs["Inputs & Params"]
        INPUT["--input<br/>(samplesheet TSV)"]
        FASTA["--fasta_dir<br/>(*.fasta.gz)"]
        PARAMS["pd_params & cluster_params<br/>(bioproject, dates, AMR, min/max_size)"]
    end

    subgraph INIT["PIPELINE_INITIALISATION"]
        SCHEMA["UTILS_NFSCHEMA_PLUGIN<br/>& UTILS_NEXTFLOW_PIPELINE"]
        CH_IN["input_samplesheet<br/>& fasta_directory"]
    end

    subgraph PD["PREPARE_PD_METADATA"]
        DL["DOWNLOADPD<br/>(pathogen_isolates.csv)"]
        MERGE["PDMERGEIN<br/>(merged_input.csv)"]
        AMR["RESISTOGRID<br/>(resistogrid_matrix.tsv)"]
        FETCH["PATHOFETCH<br/>(matrices, trees, tarballs, qc)"]
    end

    subgraph CLUST["CLUSTER_ISOLATES"]
        SEL["SELECTFASTAS<br/>(matched/*, unmatched)"]
        REC["SKANIRECRUIT<br/>(combined/*, ANI bounds)"]
        FILT["FILTERCLUSTERS<br/>(min/max_size)"]
        SKAB["SKA2BUILD<br/>(.skf)"]
        SKAA["SKA2ALIGN<br/>(.aln, .distances.tsv)"]
        DIST["SNPDISTS<br/>(pairwise SNP TSV)"]
        TREE["IQTREE<br/>(.treefile, .iqtree)"]
    end

    subgraph OUT["Outputs & Versions"]
        VER["topic('versions')<br/>hoodoos_software_versions.yml"]
        DONE["PIPELINE_COMPLETION<br/>(summary & email)"]
    end

    INPUT --> SCHEMA --> CH_IN
    FASTA --> CH_IN
    PARAMS --> DL
    PARAMS --> MERGE
    PARAMS --> AMR
    PARAMS --> SEL
    PARAMS --> FILT

    CH_IN --> MERGE
    DL --> MERGE --> AMR --> FETCH
    AMR --> SEL
    CH_IN --> SEL

    SEL --> REC --> FILT --> SKAB --> SKAA
    SKAA --> DIST
    SKAA --> TREE

    DL -.-> VER
    AMR -.-> VER
    SEL -.-> VER
    REC -.-> VER
    FILT -.-> VER
    SKAB -.-> VER
    SKAA -.-> VER
    DIST -.-> VER
    TREE -.-> VER
    VER --> DONE
```

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

### Input Sample Sheet and Assemblies

Prepare a tab-separated (`.tsv`) sample sheet to match metadata downloaded from the designated BioProject on Pathogen Detection.

The minimum required columns are `--biosample_column` (default: `BioSample Accession`) and `--name_column` (default: `Lab Accession` or `Genome Accession`). Using a `Collection Date` column for subsampling is planned for a future release.

Example `samples.tsv`:

```tsv
BioSample Accession	SRA number	Nanopore SRA Accession	Lab Accession
SAMN33288246	SRR23456126	SRR26643501	GCA_028635255.3
SAMN33988391	SRR24018791		GCA_029518375.1
SAMN34719688	SRR24446637		GCA_031048295.1
SAMN35880165	SRR25006853		GCA_031017985.2
SAMN37442927	SRR26095936		GCA_031658095.1
SAMN38646038	SRR27050472		GCA_034120965.1
SAMN40557121	SRR28399302		GCA_037429065.1
SAMN40632424	SRR28477369		GCA_037754645.1
SAMN42837558	SRR30006287	SRR30357362	GCA_040898815.2
SAMN43047205	SRR30148239		GCA_041085995.1
SAMN65732688	SRR41941683		GCA_062099121.1
SAMN65732689	SRR41941682		GCA_062099057.1
```

Each row represents an isolate assembly (`${Lab Accession}.fasta.gz`) located in `--fasta_dir` (default: `/Volumes/NGS_2/pulsenet_and_arln/fastas`, a UPHL path that likely does not exist on other systems).

### Running the Pipeline

Run the pipeline with:

```bash
nextflow run erinyoung/hoodoos \
   -profile <docker/singularity/apptainer/conda/.../institute> \
   --input samples.tsv \
   --fasta_dir <DIR FASTAS WITH> \
   --bioproject <BIOPROJECT> \
   --outdir <OUTDIR>
```

Example filtering clusters and AMR results by BioProject, organism, cluster size, collection date window, or recency:

```bash
nextflow run erinyoung/hoodoos \
   -profile <docker/singularity/apptainer/conda/.../institute> \
   --input samples.tsv \
   --fasta_dir /Volumes/NGS_2/pulsenet_and_arln/fastas \
   --bioproject PRJNA812595,PRJNA288601 \
   --filter_amr bla \
   --recent_months 3 \
   --outdir hoodoos-dev
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Credits

`erinyoung/hoodoos` was originally written by Erin Young.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

* [SKA2](https://github.com/bacpop/ska.rust)
* [skani](https://github.com/bluenote-1577/skani)
* [IQ-TREE](http://www.iqtree.org/)
* [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/)
* [heatcluster](https://github.com/erinyoung/heatcluster)
* [pathofetch](https://github.com/erinyoung/hoodoos)

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).