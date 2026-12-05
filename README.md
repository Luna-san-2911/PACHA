# PACHA

**Pangenome-Aware Chromosome-level Haplotype Assembler**

![Version](https://img.shields.io/badge/version-0.4.0-2563eb) ![Platform](https://img.shields.io/badge/platform-Linux-lightgrey) ![Ploidy](https://img.shields.io/badge/target-diploid-16803c)

PACHA infers two reference-guided, chromosome-length haplotype consensus sequences from paired-end short reads and a pangenome. Build a graph from phased assemblies or supply an existing GFA to avoid rebuilding it.

## Installation

```bash
git clone https://github.com/Luna-san-2911/PACHA.git
cd PACHA
conda env create -f environment.yml
conda activate pacha
export PATH="$PWD:$PATH"
PACHA --help
```

Add the absolute repository path to your shell startup file to make PACHA permanently available on PATH. The environment includes PGGB, ODGI, VG, SAMtools, BCFtools, HTSlib and WhatsHap.

## Quick start

**1. Build a pangenome from assemblies**

```bash
PACHA --sample Sample01 \
  --r1 Sample01_R1.fastq.gz \
  --r2 Sample01_R2.fastq.gz \
  --genomes genomes/ \
  --reference reference.fa \
  --threads 32 \
  --output results/Sample01
```

**2. Use an existing pangenome**

```bash
PACHA --sample Sample01 \
  --r1 Sample01_R1.fastq.gz \
  --r2 Sample01_R2.fastq.gz \
  --gfa pangenome.gfa \
  --reference reference.fa \
  --threads 32 \
  --output results/Sample01
```

If reference paths are named `Ref#1#chr1`, `Ref#1#chr2`, etc., add `--reference-prefix 'Ref#1#'`. Otherwise PACHA expects paths named exactly like the FASTA chromosomes. Each invocation processes exactly one individual; use a distinct output directory for each sample. Add `--dry-run` to preview the execution plan.

## Workflow

```mermaid
flowchart TD
    A[Haplotype FASTAs] --> B[PGGB per chromosome]
    B --> C[ODGI graph merge]
    D[Existing GFA] --> E[Reference path validation]
    C --> F[VG deconstruct + Giraffe indexing]
    E --> F
    G[Paired-end FASTQ] --> H[VG Giraffe alignment]
    F --> H
    H --> I[Diploid variant calling + filtering]
    I --> J[WhatsHap phasing]
    J --> K[BCFtools consensus]
    K --> L[Haplotype 1 FASTA]
    K --> M[Haplotype 2 FASTA]
```

## Arguments

### Required

| Flag | Description |
| :--- | :--- |
| `--sample` | Unique sample ID; letters, digits, dots, underscores or hyphens |
| `--r1`, `-1` | Forward FASTQ |
| `--r2`, `-2` | Reverse FASTQ |
| `--reference`, `-ref` | Reference haploid FASTA |
| `--output`, `-o` | Sample-specific output directory |
| `--genomes`, `-g` | Source haplotype FASTA directory (**choose one**) |
| `--gfa` | Existing GFA or GFA.gz (**choose one**) |

### Optional

| Flag | Default | Description |
| :--- | :--- | :--- |
| `--threads`, `-t` | 16¹ | CPUs per graph/index and sample task |
| `--sample-threads`, `-at` | Same as threads | Override sample-stage CPUs |
| `--reference-prefix` | Empty | Exact prefix for GFA reference paths |
| `--executor` | auto | auto, local or slurm |
| `--dry-run` | Off | Validate input layout and print plan |
| `--validate-genomes` | Off | Validate all source FASTA chromosome names |
| `--prepare-parallel` | 8 | Concurrent FASTA preparation tasks |
| `--graph-parallel` | 1 | Concurrent chromosome graph tasks |
| `--local-cpus`, `--local-memory` | Automatic / unset | Local resource budgets |
| `--mem`, `--time` | Stage-specific | Resource requests |
| `--stage-mem`, `--stage-time` | Unset | Override resources using STAGE=VALUE |
| `--mode`, `-m` | graph | Graph workflow (VCF mode reserved) |

¹ Capped by available CPUs for local execution. Run `PACHA --help` for all advanced options, including scheduler resource options.

### Scientific parameters

| Flag | Default |
| :--- | :--- |
| `--segment-length` | 20000 |
| `--mapping-identity` | 90 |
| `--poa-preset` | asm20 |
| `--min-match` | 47 |
| `--poa-length` | 10000,15000 |
| `--poa-padding` | 0.03 |
| `--min-aln-identity` | 0.90 |
| `--min-mapq` | 20 |
| `--min-qual` | 20 |
| `--min-gq` | 20 |
| `--min-depth` | 5 |

The first six parameters apply only to PGGB construction.

## Input requirements

- Paired-end reads from one diploid individual. Filenames need not follow a naming convention; merge sequencing lanes beforehand.
- Source assemblies: one FASTA per haplotype, with matching chromosome identifiers and orientations. The selected reference is included exactly once by file identity.
- Existing GFA: a VG-compatible graph with embedded sequences and full-length reference P paths or W walks. For W walks use the PanSN sample#haplotype# prefix. Reference path sequences must match the supplied FASTA exactly, and reference path overlaps must be zero or unspecified. Fragmented reference walks are not supported.
- The original GFA is never modified. PACHA still deconstructs the supplied graph and builds Giraffe indexes from the graph-derived VCF and reference; this indexing runs separately for each output directory.
- Keep inputs unchanged during execution. Use sufficient disk space and memory.

## Results

```text
results/Sample01/
├── 00_inputs/
├── 01_graph/               # build mode only
├── 02_index/
├── 03_alignment/Sample01/
├── 04_variants/Sample01/
├── 05_phasing/Sample01/
├── 06_consensus/Sample01/
├── logs/
└── results/
    ├── Sample01_hap1.fa.gz
    ├── Sample01_hap2.fa.gz
    ├── summary.tsv
    └── _SUCCESS
```

The final FASTAs include FASTA indexes. Phased VCF, BAM and phase-block statistics are retained. Repeating the same command after previous tasks have stopped resumes completed stages. Use a new output directory when inputs, scientific settings or executable version change.

**Interpretation:** PACHA produces reference-filled consensus sequences, not validated chromosome-wide biological haplotypes. Short reads generally resolve local phase blocks only; their orientation may switch. Uncalled and unphased heterozygous sites retain reference bases. Graph-to-VCF reconstruction may lose complex variation, and novel alleles absent from the graph may be missed.

## Tests

```bash
python -m unittest discover -s tests -v
```

Real scientific integration requires the installed bioinformatics tools.
