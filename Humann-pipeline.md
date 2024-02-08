# Microbial profiling with HUMAnN

## Table of contents

- [Microbial profiling with HUMAnN](#microbial-profiling-with-humann)
  - [Table of contents](#table-of-contents)
  - [Overview](#overview)
  - [Installation](#installation)
    - [Environment creation](#environment-creation)

## Overview

The primary purpose of this document is to outline the process for performing microbial functional profiling using HUMAnN on the M3 MASSIVE cluster system using a Snakemake pipeline.

HUMAnN is a pipeline for efficiently and accurately profiling the presence/absence and abundance of microbial pathways in a community from metagenomic or metatranscriptomic sequencing data (typically millions of short DNA/RNA reads). This process, referred to as functional profiling, aims to describe the metabolic potential of a microbial community and its members. More generally, functional profiling answers the question "What are the microbes in my community-of-interest doing (or capable of doing)?"

For more details, you can visit the [HUMAnN GitHub page](https://github.com/biobakery/humann) or the [HUMAnN 3.0 tutorial](https://github.com/biobakery/biobakery/wiki/humann3).

## Installation

### Environment creation

To run HUMAnN, we will first create a new environment using mamba. We will use mamba over conda for its improved dependency solving speed and parallel package downloading capabilities.

You can either follow the installation instructions provided in the [HUMAnN 3.0 tutorial](https://github.com/biobakery/biobakery/wiki/humann3), or you can use the provided [`yaml` file](./code/humann/humann.yaml) to create your new environment.

```bash
mamba env create --file humann.yaml
```