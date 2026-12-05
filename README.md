# PACHA

**Pangenome-Aware Chromosome-level Haplotype Assembler**

![Version](https://img.shields.io/badge/version-0.5.0-2563eb) ![Platform](https://img.shields.io/badge/platform-Linux-lightgrey) ![Ploidy](https://img.shields.io/badge/target-diploid-16803c)

PACHA infers two reference-guided, chromosome-length haplotype consensus sequences from paired-end short reads and a pangenome. Build a pangenome from phased assemblies or supply an existing GFA. Each invocation processes one diploid individual.

## Installation

```bash
git clone https://github.com/Luna-san-2911/PACHA.git
cd PACHA
conda env create -f environment.yml
conda activate pacha
export PATH="$PWD:$PATH"
PACHA --help
```

Add the absolute repository path to your shell startup file for permanent access. The environment includes PGGB, ODGI, VG, SAMtools, BCFtools, HTSlib and WhatsHap.

## Usage

**Build a pangenome from assemblies**

```bash
PACHA --sample Sample01 \
  --r1 Sample01_R1.fastq.gz \
  --r2 Sample01_R2.fastq.gz \
  --genomes genomes/ \
  --reference reference.fa \
  --threads 32 \
  --output results/Sample01
```

**Reuse an existing pangenome**

```bash
PACHA --sample Sample01 \
  --r1 Sample01_R1.fastq.gz \
  --r2 Sample01_R2.fastq.gz \
  --gfa pangenome.gfa \
  --reference reference.fa \
  --threads 32 \
  --output results/Sample01
```

PACHA runs stages sequentially, using the requested threads where supported. Use a different output directory for each sample.

## Workflow

```mermaid
flowchart TD
    A[Haplotype FASTAs] --> B[PGGB per chromosome]
    B --> C[ODGI graph merge]
    D[Existing GFA] --> E[Automatic reference matching]
    C --> F[VG deconstruct and Giraffe indexing]
    E --> F
    G[Paired-end FASTQ] --> H[VG Giraffe alignment]
    F --> H
    H --> I[Diploid variant calling and filtering]
    I --> J[WhatsHap phasing]
    J --> K[BCFtools consensus]
    K --> L[Haplotype 1 FASTA]
    K --> M[Haplotype 2 FASTA]
```

## Arguments

### Inputs

| Flag | Requirement | Description |
| :--- | :--- | :--- |
| `--sample` | Required | Unique sample ID |
| `--r1`, `-1` | Required | Forward FASTQ |
| `--r2`, `-2` | Required | Reverse FASTQ |
| `--reference`, `-ref` | Required | Haploid reference FASTA |
| `--output`, `-o` | Required | Sample-specific output directory |
| `--genomes`, `-g` | Choose one | Haplotype FASTA directory |
| `--gfa` | Choose one | Existing GFA or GFA.gz |
| `--threads`, `-t` | Optional | CPUs for multithreaded tools; default 16 or fewer if necessary |

### Scientific parameters (optional)

All scientific parameters have defaults matching the original PACHA workflow. Override only those you wish to change.

**Pangenome construction** (only with `--genomes`)

| Flag | Default | Description |
| :--- | :--- | :--- |
| `--segment-length` | 20000 | PGGB segment length (bp) |
| `--mapping-identity` | 90 | PGGB mapping identity (%) |
| `--poa-preset` | asm20 | Partial-order alignment preset |
| `--min-match` | 47 | Minimum exact match length |
| `--poa-length` | 10000,15000 | POA block lengths |
| `--poa-padding` | 0.03 | POA padding fraction |

**Read alignment and variant filtering**

| Flag | Default | Description |
| :--- | :--- | :--- |
| `--min-aln-identity` | 0.90 | Minimum normalized substitution-based alignment score |
| `--min-mapq` | 20 | Minimum mapping quality |
| `--min-qual` | 20 | Minimum variant QUAL |
| `--min-gq` | 20 | Minimum genotype quality |
| `--min-depth` | 5 | Minimum genotype read depth |

For example, append `--min-mapq 30 --min-gq 30 --min-depth 10` to either command to apply stricter filtering.

## Inputs and reference matching

- **Reads:** one diploid individual; arbitrary FASTQ filenames are accepted. Merge sequencing lanes beforehand.
- **Assemblies:** one FASTA per haplotype, with matching chromosome identifiers and orientations. PACHA includes the selected reference exactly once by file identity.
- **GFA:** VG-compatible, sequence-resolved graph with full-length P paths or W walks. PACHA automatically matches reference chromosome names and exact sequences, first trying plain chromosome names, then complete PanSN (`sample#haplotype#chromosome`) groups. Fragmented or nonzero-overlap reference paths are unsupported. If multiple matching groups follow different graph walks, PACHA fails rather than choosing arbitrarily; name the intended paths exactly as the reference FASTA chromosomes.
- The input GFA is never modified. PACHA still deconstructs the supplied graph and builds Giraffe indexes from the graph-derived VCF and reference in each output directory.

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
└── results/
    ├── Sample01_hap1.fa.gz
    ├── Sample01_hap2.fa.gz
    ├── summary.tsv
    └── _SUCCESS
```

The final FASTAs include indexes; the phased VCF, BAM and phase-block statistics are retained. In GFA mode, `02_index/reference_paths.json` records the selected graph paths. Rerun the same command after previous processes have stopped to resume completed stages. Use a new output directory if inputs, scientific parameters or PACHA version change.

**Scientific interpretation:** PACHA produces reference-filled consensus sequences, not validated chromosome-wide biological haplotypes. Short reads generally resolve local phase blocks whose orientation may switch. Uncalled and unphased heterozygous sites retain reference bases. Graph-to-VCF reconstruction may lose complex variation, and novel alleles absent from the graph may be missed.

## Tests

```bash
python -m unittest discover -s tests -v
```

Scientific integration requires installed bioinformatics tools.
