# Bundled VCF-merging

Adapted from [PanGenie v4.2.2, prepare-vcf-from-assemblies](https://github.com/eblerjana/pangenie/tree/v4.2.2/pipelines/prepare-vcf-from-assemblies), originally distributed as vcf-merging. Copyright (c) 2020 Jana Ebler; MIT license in LICENSE.md.

The five Python scripts are unmodified. The Snakefile retains the assembly alignment, callable-region masking, variant calling, multisample assembly and overlapping-allele bubble construction algorithms and their defaults. PACHA supplies the assembly preset, uses the already activated environment, and runs only graph construction. Trio analysis (no trios provided), plots and unused statistics were omitted. Panel missing-allele threshold remains 0.2; minimum assembly alignment length remains 50 kb. These panel construction filters are upstream defaults, not target-sample filtering.

PanGenie inference itself is pinned to v4.2.1, because later releases removed native Viterbi phasing.
