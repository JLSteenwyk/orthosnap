# OrthoSNAP — Single-copy orthologs from gene family trees

OrthoSNAP splits and prunes gene family trees to identify single-copy orthologous subgroups (SNAP-OGs) for phylogenomics.

<p align="center">
  <a href="https://github.com/jlsteenwyk/orthosnap">
    <img src="https://raw.githubusercontent.com/JLSteenwyk/orthosnap/master/docs/_static/img/logo.jpg" alt="OrthoSNAP logo" width="400">
  </a>
  <p align="center">
    <a href="https://jlsteenwyk.com/orthosnap/">Docs</a>
    ·
    <a href="https://github.com/jlsteenwyk/orthosnap/issues">Report Bug</a>
    ·
    <a href="https://github.com/jlsteenwyk/orthosnap/issues">Request Feature</a>
  </p>
    <p align="center">
        <a href="https://github.com/JLSteenwyk/orthosnap/actions" alt="Build">
            <img src="https://img.shields.io/github/actions/workflow/status/JLSteenwyk/orthosnap/ci.yml?branch=master">
        </a>
        <a href="https://codecov.io/gh/JLSteenwyk/orthosnap">
          <img src="https://codecov.io/gh/JLSteenwyk/orthosnap/branch/master/graph/badge.svg?token=FX66FUET0L"/>
        </a>
        <a href="https://github.com/JLSteenwyk/orthosnap/graphs/contributors" alt="Contributors">
            <img src="https://img.shields.io/github/contributors/JLSteenwyk/orthosnap">
        </a>
        <a href="https://bsky.app/profile/jlsteenwyk.bsky.social" target="_blank" rel="noopener noreferrer">
          <img src="https://img.shields.io/badge/Bluesky-0285FF?logo=bluesky&logoColor=fff">
        </a>
        <a href="https://x.com/jlsteenwyk" target="_blank" rel="noopener noreferrer">
          <img src="https://img.shields.io/badge/%40jlsteenwyk-000?logo=x&amp;logoColor=fff" alt="@jlsteenwyk on X">
        </a>
        <br />
        <a href="https://pepy.tech/badge/orthosnap">
          <img src="https://static.pepy.tech/personalized-badge/orthosnap?period=total&units=international_system&left_color=grey&right_color=blue&left_text=PyPi%20Downloads">
        </a>
        <a href="https://lbesson.mit-license.org/" alt="License">
            <img src="https://img.shields.io/badge/License-MIT-blue.svg">
        </a>
        <a href="https://github.com/JLSteenwyk/orthosnap/actions/workflows/ci.yml">
            <img src="https://img.shields.io/badge/Python-3.12%20%7C%203.13%20%7C%203.14%20%7C%203.15-blue" alt="Supported Python versions: 3.12, 3.13, 3.14, and 3.15">
        </a>
        <a href="https://jlsteenwyk.com/publication_pdfs/2022_Steenwyk_etal_PLoS_Biology.pdf">
          <img src="https://zenodo.org/badge/DOI/10.1371/journal.pbio.3001827.svg">
        </a>
    </p>
</p>

[Documentation](https://jlsteenwyk.com/orthosnap/) · [Usage](https://jlsteenwyk.com/orthosnap/usage/) · [Tutorial](https://jlsteenwyk.com/orthosnap/tutorial/) · [FAQ](https://jlsteenwyk.com/orthosnap/faq/) · [Release notes](https://jlsteenwyk.com/orthosnap/change_log/)

## Resources for agents

[Agent guide](https://github.com/JLSteenwyk/orthosnap/blob/master/AGENTS.md) · [Documentation index](https://github.com/JLSteenwyk/orthosnap/blob/master/docs/llms.txt) · [Software metadata](https://jlsteenwyk.com/orthosnap/software.jsonld)

## How to cite OrthoSNAP

Steenwyk et al. (2022). [OrthoSNAP: A tree splitting and pruning algorithm for retrieving single-copy orthologs from gene family trees](https://doi.org/10.1371/journal.pbio.3001827). *PLOS Biology*.

[Download citation](https://jlsteenwyk.com/orthosnap/CITATION.cff) · [Compare related tools and papers](https://jlsteenwyk.com/orthosnap/other_software/)

## Changes in v1.6.0

Compared to v1.5.0 (plotting + performance improvements), v1.6.0 adds workflow-scale and reproducibility features:

- `--manifest`: batch execution from TSV/CSV manifests.
- `--validate-only`: preflight input concordance checks without extraction.
- `--structured-output`: machine-readable run metadata (`.run.json`) and subgroup summaries (`.subgroups.tsv`).
- `--occupancy-count` / `--occupancy-fraction`: explicit occupancy semantics.
- `--resume`: skip rerunning completed analyses.
- `--bootstrap-trees` + `--consensus-min-frequency` + `--consensus-trees`: consensus subgrouping across bootstrap tree uncertainty.

Compared to older releases:

- v1.5.0 focused on plotting and runtime optimization.
- v1.3.2 introduced configurable delimiters.
- v1.2.0 added inparalog handling reports.
- v1.0.0 and earlier focused on core pruning behavior.

## Installation

### Install with pip (recommended)

```shell
python -m venv .venv
source .venv/bin/activate
pip install orthosnap
```

### Install from source

```shell
git clone https://github.com/JLSteenwyk/orthosnap.git
cd orthosnap
python -m venv .venv
source .venv/bin/activate
make install
```

### Install in a conda environment

Create an environment with Python 3.12 or newer and install orthosnap with pip:

```shell
conda create -n orthosnap python=3.12
conda activate orthosnap
pip install orthosnap
```

## Quick start

```shell
orthosnap -f orthogroup_of_genes.faa -t phylogeny_of_orthogroup_of_genes.tre
```

Generate a color-coded SNAP-OG assignment plot for the full tree:

```shell
orthosnap -f orthogroup_of_genes.faa -t phylogeny_of_orthogroup_of_genes.tre -ps
```

Choose plot format (`png` default, `pdf` or `svg`):

```shell
orthosnap -f orthogroup_of_genes.faa -t phylogeny_of_orthogroup_of_genes.tre -ps -pf svg
```

Show all CLI options:

```shell
orthosnap -h
```

## Performance development

The repository includes a deterministic benchmark for balanced and highly
unbalanced multi-copy orthogroups, bootstrap processing, consensus-tree output,
and CLI startup. See [benchmarks/README.md](benchmarks/README.md) for reproducible
commands and current before/after runtime and memory results.

Run validation checks only (no subgroup extraction):

```shell
orthosnap -f orthogroup_of_genes.faa -t phylogeny_of_orthogroup_of_genes.tre --validate-only
```

Write structured provenance outputs (`.run.json` and `.subgroups.tsv`):

```shell
orthosnap -f orthogroup_of_genes.faa -t phylogeny_of_orthogroup_of_genes.tre --structured-output
```

Resume an interrupted or previously completed run:

```shell
orthosnap -f orthogroup_of_genes.faa -t phylogeny_of_orthogroup_of_genes.tre --resume
```

Use explicit occupancy semantics:

```shell
orthosnap -f orthogroup_of_genes.faa -t phylogeny_of_orthogroup_of_genes.tre --occupancy-count 5
orthosnap -f orthogroup_of_genes.faa -t phylogeny_of_orthogroup_of_genes.tre --occupancy-fraction 0.5
```

Run many orthogroups from a manifest (TSV/CSV with `tree` and `fasta` columns):

```shell
orthosnap --manifest runs.tsv --structured-output -op results/
```

Run bootstrap consensus mode using a file of tree paths (one per line):

```shell
orthosnap -f orthogroup_of_genes.faa -t reference.treefile --bootstrap-trees bootstrap_paths.txt --consensus-min-frequency 0.5
```

Also write consensus Newick trees:

```shell
orthosnap -f orthogroup_of_genes.faa -t reference.treefile --bootstrap-trees bootstrap_paths.txt --consensus-trees
```

## Support

If installation fails in a clean virtual environment, contact Jacob L. Steenwyk via:
- Email: https://jlsteenwyk.com/contact.html
- Twitter/X: https://twitter.com/jlsteenwyk
