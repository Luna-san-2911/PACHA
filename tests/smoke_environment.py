"""Installation smoke check: run only in the complete PACHA environment.

No real genome data, large indexes or network downloads are needed.
"""
import importlib.machinery
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def run(*args, cwd=None, stdout=None):
    print("+", *map(str, args), flush=True)
    subprocess.run([str(a) for a in args], check=True, cwd=cwd, stdout=stdout)


def main():
    loader = importlib.machinery.SourceFileLoader("pacha", str(ROOT / "PACHA"))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    p = importlib.util.module_from_spec(spec)
    loader.exec_module(p)
    # Union of all four workflow variants, including both graph builders.
    tools = set(p.required_tools({"mode": "graph", "gfa": None}))
    tools.update(p.required_tools({"mode": "vcf-graph", "vcf": None}))
    prefix = Path(sys.prefix).resolve()
    for name in sorted(tools):
        executable = shutil.which(name)
        assert executable, f"Missing required executable: {name}"
        # The resolved executable must be supplied by this environment, not
        # the runner's OS or a second Conda installation.
        assert Path(executable).resolve().is_relative_to(prefix), (name, executable, prefix)
        print(name, executable)
    p.pangenie_version()
    help_result = subprocess.run(["PanGenie", "-h"], capture_output=True, text=True)
    assert "Viterbi" in help_result.stdout + help_result.stderr, "Native phasing is unavailable"
    run("vg", "version")
    run("samtools", "--version")
    run("bcftools", "--version")
    run("whatshap", "--version")
    run("minimap2", "--version")
    run("paftools.js", "version")
    run("bedtools", "--version")
    run("snakemake", "--version")
    import pyfaidx
    print("pyfaidx", pyfaidx.__version__)

    with tempfile.TemporaryDirectory(prefix="pacha-install-") as directory:
        work = Path(directory)
        reference = work / "reference.fa"
        reference.write_text(">chr1\nACGTACGTACGT\n")
        run("samtools", "faidx", reference)
        vcf = work / "bubbles.vcf"
        vcf.write_text('##fileformat=VCFv4.2\n'
                       '##contig=<ID=chr1,length=12>\n'
                       '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                       '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
                       'chr1\t3\t.\tG\tA,T\t.\tPASS\t.\tGT\t1|2\n')
        compressed = work / "bubbles.vcf.gz"
        with compressed.open("wb") as out:
            run("bgzip", "-c", vcf, stdout=out)
        run("tabix", "-p", "vcf", compressed)
        # Exercise phased multiallelic consensus with the installed htslib,
        # BCFtools and the same allele-selection flags used in PACHA.
        for hap, expected in ((1, "ACATACGTACGT"), (2, "ACTTACGTACGT")):
            fasta = work / f"hap{hap}.fa"
            with fasta.open("wb") as out:
                run("bcftools", "consensus", "-f", reference, "-s", "S", "-H", hap, compressed, stdout=out)
            observed = "".join(fasta.read_text().splitlines()[1:])
            assert observed == expected, (hap, observed, expected)

        # Compile the real bundled VCF-merging DAG without running expensive
        # assembly alignments or creating nested environments.
        for hap in (1, 2):
            (work / f"hap{hap}.fa").write_text(reference.read_text())
        (work / "config.json").write_text(json.dumps({
            "reference": {"filename": "reference.fa", "haploid_chromosomes": []},
            "assemblies": {"P0001": ["hap1.fa", "hap2.fa"]},
            "scripts": str(ROOT / "vcfmerging" / "scripts"),
            "outdir": "vcfmerging/",
            "asm_preset": "asm20",
        }))
        run("snakemake", "vcfmerging/multisample-vcfs/graph-filtered.vcf",
            "--snakefile", ROOT / "vcfmerging" / "workflow.smk",
            "--cores", "1", "--dry-run", cwd=work)
    print("Combined PACHA environment smoke check passed.")


if __name__ == "__main__":
    main()
