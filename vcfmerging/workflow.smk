# Adapted from PanGenie v4.2.2, pipelines/prepare-vcf-from-assemblies/Snakefile.
# Copyright (c) 2020 Jana Ebler; see LICENSE.md for MIT terms.
# No trio analysis, plotting or nested Conda environments in PACHA.
################################ Call variants from haplotype-resolved assemblies ################################
#
# steps:
#
#  1.) align contigs to reference using minimap2
#  2.) determine regions (uniquely) covered contigs haplotypes
#  3.) call variants from assemblies using paftools
#  4.) generate bi-allelic vcf file
#  5.) check mendelian consistency in trios and construct graph (multi-allelic vcf)
#  6.) compute some statistics
#
# output:
#
# variant callset produced from the assemblies (represented as bi-allelic VCF: callset-filtered.vcf)
# pangenome graph produced from the variant calls (represented as multi-allelic VCF: graph-filtered.vcf)
#
##################################################################################################################


configfile: "config.json"
samples = config['assemblies'].keys()
scripts = config['scripts']
outdir = config['outdir']
frac_missing = 0.2 # skip positions with more than this fraction of missing alleles

# paftools skips contig-alignments shorter than this threshold
min_alignment_len = 50000

rule all:
	input:
		outdir + "multisample-vcfs/graph-filtered.vcf",
		outdir + "multisample-vcfs/callset-filtered.vcf"



###########################################
#		1) Alignment
###########################################

# align assemblies to reference genome
rule align_assemblies_paf:
	input:
		contigs = lambda wildcards: config['assemblies'][wildcards.sample][int(wildcards.haplotype)],
		reference = config['reference']['filename']
	output:
		 temp(outdir + "paf/{sample}-hap{haplotype}.paf")
	threads: 20
	params:
		preset=config["asm_preset"]
	shell:
		"minimap2 -cx {params.preset} -m 10000 -z 10000,50 -r 50000 --end-bonus=100 -O 5,56 -E 4,1 -B 5  --cs -t {threads} {input.reference} {input.contigs} | sort -k6,6 -k8,8n > {output}"


###########################################
#		2) Callable regions
###########################################

# align assemblies to reference and produce BAM output
rule align_assemblies_bam:
	input:
		contigs = lambda wildcards: config['assemblies'][wildcards.sample][int(wildcards.haplotype)],
		reference = config['reference']['filename']
	output:
		outdir + "bam/{sample}-hap{haplotype}.bam"
	log:
		outdir + "bam/{sample}-hap{haplotype}.log"
	threads: 20
	params:
		preset=config["asm_preset"]
	shell:
		"""
		minimap2 -ax {params.preset} -m 10000 -z 10000,50 -r 50000 --end-bonus=100 -O 5,56 -E 4,1 -B 5 -t {threads} {input.reference} {input.contigs} | samtools view -bS | samtools sort -o {output} - &> {log}
		samtools index {output}
		"""


# compute regions covered by at least one contig
rule compute_covered_regions:
	input:
		outdir + "bam/{sample}-hap{haplotype}.bam"
	output:
		outdir + "bed/{sample}-hap{haplotype}_covered.bed"
	shell:
		"bedtools bamtobed -i {input} | awk '($3-$2) >= {min_alignment_len}' | bedtools merge > {output}"


# compute regions with per-base coverage < 2 
# NOTE: this will NOT remove cases in which there are more than one contig, but all except one contain a deletion)
# 	CCCCCCCCCCCC
# 	C----------C
rule compute_coverage:
	input:
		outdir + "bam/{sample}-hap{haplotype}.bam"
	output:
		outdir + "bed/{sample}-hap{haplotype}_unique.bed"
	shell:
		"bedtools genomecov -bga -ibam {input} | awk '$4 < 2' | bedtools merge > {output}"


rule intersect_beds:
	input:
		covered= outdir + "bed/{sample}-hap{haplotype}_covered.bed",
		unique= outdir + "bed/{sample}-hap{haplotype}_unique.bed"
	output:
		outdir + "bed/{sample}-hap{haplotype}_callable.bed"
	shell:
		"bedtools intersect -a {input.covered} -b {input.unique} > {output}"

rule sort_bed:
	input:
		"{filename}.bed"
	output:
		"{filename}-sorted.bed"
	shell:
		"bedtools sort -i {input} > {output}"


rule paftools:
	input:
		paf= outdir + "paf/{sample}-hap{haplotype}.paf",
		reference = config['reference']['filename']
	output:
		temp(outdir + "calls/{sample}-hap{haplotype, [0,1]}.vcf")
	shell:
		"paftools.js call -L {min_alignment_len} -s {wildcards.sample}_{wildcards.haplotype} -f {input.reference} {input.paf} | sed 's|1/1|1|g' > {output}"


####################################################
#  4) Create bi-allelic VCF and filter it
####################################################


rule compress_vcf:
	input:
		"{filename}.vcf"
	output:
		gz="{filename}.vcf.gz",
		tbi="{filename}.vcf.gz.tbi"
	shell:
		"""
		bgzip -c {input} > {output.gz}
		tabix -p vcf {output.gz}
		"""

# create a multisample VCF containing all haplotypes
rule collect_all_haplotypes:
	input:
		vcfs=expand("{outdir}calls/{sample}-hap{haplotype}.vcf.gz", outdir=outdir, sample=samples, haplotype=[0,1]),
		tbi=expand("{outdir}calls/{sample}-hap{haplotype}.vcf.gz.tbi", outdir=outdir, sample=samples, haplotype=[0,1])
	output:
		outdir + "calls/all-haplotypes.vcf"
	shell:
		"bcftools merge -m none --missing-to-ref {input.vcfs} | python3 {scripts}/assign-variant-ids.py > {output}"


# extract variant ids of callable regions
rule extract_covered_ids:
	input:
		bed = outdir + "bed/{sample}-hap{haplotype}_callable.bed",
		vcf = outdir + "calls/all-haplotypes.vcf"
	output:
		outdir + "bed/{sample}_{haplotype}.txt"
	shell:
		"bedtools intersect -a {input.vcf} -b {input.bed} -wa -f 1.0 | cut -f3 > {output}"


# set alleles outside of callable regions to missing
rule set_to_missing:
	input:
		vcf = outdir + "calls/all-haplotypes.vcf",
		bed = expand("{outdir}bed/{sample}_{haplotype}.txt", outdir=outdir, sample=samples, haplotype=[0,1])
	output:
		outdir + "calls/all-haplotypes-callable.vcf"
	log:
		outdir + "calls/all-haplotypes-callable.log"
	shell:
		"python3 {scripts}/set-to-missing.py -v {input.vcf} -m {frac_missing} -f {input.bed} 2> {log} 1> {output}"


# convert haploid VCF into a diploid one by combining haplotypes of each sample
rule write_input:
	output:
		outdir + "samples.txt"
	run:
		with open(output[0], 'w') as txt_output:
			for sample in samples:
				txt_output.write('\t'.join([sample, sample + '_0', sample + '_1']) + '\n')


rule combine_haplotypes:
	input:
		haps = outdir + "calls/all-haplotypes-callable.vcf",
		samples = outdir + "samples.txt"
	output:
		outdir + "multisample-vcfs/callset-filtered.vcf"
	shell:
		'python3 {scripts}/merge_vcfs.py combine_columns -samples {input.samples} -vcf {input.haps} > {output}'


#################################################################
#  5) Check mendelian consistency for trios and construct graph
#################################################################


# No trio data: upstream Mendelian consistency filter is a no-op.
rule merge_haplotypes:
	input:
		vcf = outdir + "multisample-vcfs/callset-filtered.vcf",
		reference = config['reference']['filename']
	output:
		tmp = temp(outdir + "multisample-vcfs/graph-filtered-tmp.vcf")
#	params:
#		chrom = ','.join([c for c in chromosomes])
	log:
		outdir + "multisample-vcfs/assemblies-all-samples-filtered.log"
	shell:
		"""
		python3 {scripts}/merge_vcfs.py merge -vcf {input.vcf} -r {input.reference} -ploidy 2 2> {log} 1> {output.tmp}
		"""

#############################################
#  6) Generate statistics and create plots 
#############################################

rule normalize_vcf:
	input:
		vcf = outdir + "multisample-vcfs/graph-filtered-tmp.vcf.gz",
		reference = config['reference']['filename']
	output:
		outdir + "multisample-vcfs/graph-filtered.vcf"
	shell:
		"bcftools norm -d all -f {input.reference} {input.vcf} | python3 {scripts}/filter-overlapping.py > {output}"

