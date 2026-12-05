import argparse
import gzip
import hashlib
import importlib.machinery
import importlib.util
import os
import multiprocessing
import pathlib
import shutil
import tempfile
import unittest
from unittest.mock import patch

ROOT = pathlib.Path(__file__).resolve().parents[1]
loader = importlib.machinery.SourceFileLoader("pacha", str(ROOT / "PACHA"))
spec = importlib.util.spec_from_loader(loader.name, loader)
p = importlib.util.module_from_spec(spec)
loader.exec_module(p)


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = pathlib.Path(self.tmp.name)
        self.reads = self.root / "reads"
        self.genomes = self.root / "genomes"
        self.reads.mkdir()
        self.genomes.mkdir()
        for name in ("A", "B"):
            for mate in (1, 2):
                (self.reads / f"{name}_R{mate}.fastq").write_text("@r\nACGT\n+\nIIII\n")
        for name in ("a.fa", "b.fa"):
            (self.genomes / name).write_text(">chr1\nAAGC\n>chr2\nTGCA\n")
        self.ref = self.genomes / "a.fa"
        pathlib.Path(str(self.ref) + ".fai").write_text("chr1\t4\t6\t4\t5\nchr2\t4\t17\t4\t5\n")
        self.argv = ["--sample", "A", "--r1", str(self.reads / "A_R1.fastq"),
                     "--r2", str(self.reads / "A_R2.fastq"), "--genomes", str(self.genomes),
                     "--reference", str(self.ref), "--threads", "1", "--output", str(self.root / "out")]

    def config(self, argv=None):
        return p.configuration(p.parser().parse_args(self.argv if argv is None else argv))

    def test_cli_surface(self):
        actual = {flag for action in p.parser()._actions for flag in action.option_strings
                  if flag.startswith("--")}
        all_flags = {flag for action in p.parser()._actions for flag in action.option_strings}
        self.assertTrue({"-1", "-2"}.isdisjoint(all_flags))
        self.assertEqual(actual, {"--help", "--version", "--sample", "--r1", "--r2",
            "--mode", "--genomes", "--gfa", "--vcf", "--reference", "--threads", "--output",
            "--segment-length", "--mapping-identity", "--poa-preset", "--min-match",
            "--poa-length", "--poa-padding", "--min-aln-identity", "--min-mapq",
            "--min-qual", "--min-gq", "--min-depth", "--asm-preset", "--kmer-size"})

    def test_scientific_help_groups(self):
        parser = p.parser()
        groups = {group.title: {flag for action in group._group_actions
                               for flag in action.option_strings}
                  for group in parser._action_groups}
        expected = {
            "Graph pangenome construction": {
                "--segment-length", "--mapping-identity", "--poa-preset",
                "--min-match", "--poa-length", "--poa-padding"},
            "Graph variant calling": {
                "--min-aln-identity", "--min-mapq", "--min-qual", "--min-gq", "--min-depth"},
            "VCF-graph pangenome construction": {"--asm-preset", "--kmer-size"},
        }
        help_text = parser.format_help()
        readme = (ROOT / "README.md").read_text()
        for title, flags in expected.items():
            with self.subTest(group=title):
                self.assertEqual(groups[title], flags)
                self.assertIn(title + ":", help_text)
                self.assertIn("**" + title + "**", readme)

    def test_scientific_defaults_and_overrides(self):
        defaults = dict(segment_length=20000, mapping_identity=90, poa_preset="asm20",
                        min_match=47, poa_length="10000,15000", poa_padding=0.03,
                        min_aln_identity=0.90, min_mapq=20, min_qual=20, min_gq=20, min_depth=5)
        self.assertEqual(self.config()["options"], defaults)
        changed = dict(segment_length=10000, mapping_identity=95, poa_preset="asm10",
                       min_match=31, poa_length="5000,10000", poa_padding=0.05,
                       min_aln_identity=0.95, min_mapq=30, min_qual=35, min_gq=40, min_depth=10)
        argv = self.argv.copy()
        for name, value in changed.items():
            argv += ["--" + name.replace("_", "-"), str(value)]
        self.assertEqual(self.config(argv)["options"], changed)

    def test_invalid_scientific_options(self):
        for option, value in [("--mapping-identity", "101"), ("--min-aln-identity", "1.1"),
                              ("--poa-padding", "-1"), ("--min-gq", "-1"), ("--poa-length", "0")]:
            with self.subTest(option=option), self.assertRaises(ValueError):
                self.config(self.argv + [option, value])

    def test_negative_thresholds_reach_scientific_validation(self):
        for option, value in (("--poa-padding", "-0.1"), ("--min-gq", "-1"),
                              ("--min-mapq", "-2"), ("--min-depth", "-5")):
            for flag in ([option, value], [f"{option}={value}"]):
                with self.subTest(flag=flag):
                    args = p.parser().parse_args(self.argv + flag)
                    self.assertLess(getattr(args, option[2:].replace("-", "_")), 0)
                    with self.assertRaises(ValueError):
                        p.configuration(args)

    def test_required_inputs(self):
        for flag in ("--sample", "--r1", "--genomes", "--reference", "--output"):
            argv = self.argv.copy()
            idx = argv.index(flag)
            del argv[idx:idx+2]
            with self.subTest(flag=flag), self.assertRaises(SystemExit):
                p.parser().parse_args(argv)

    def test_explicit_sample_ignores_other_reads(self):
        cfg = self.config()
        self.assertEqual(cfg["sample"]["name"], "A")
        self.assertEqual(cfg["sample"]["r1"]["path"], str(self.reads / "A_R1.fastq"))
        self.assertEqual(p.stage_dir(cfg, "align").name, "A")
        self.assertEqual([stage for stage, _ in p.tasks(cfg)],
                         ["prepare", "prepare", "graph", "graph", *p.STAGES[2:]])

    def test_arbitrary_read_names(self):
        forward, reverse = self.reads / "forward file.fq", self.reads / "other.fq"
        for f in (forward, reverse):
            f.write_text("@r\nACGT\n+\nIIII\n")
        cfg = self.config(self.argv + ["--sample", "Plant-X.7", "--r1", str(forward), "--r2", str(reverse)])
        self.assertEqual(cfg["sample"]["name"], "Plant-X.7")
        self.assertEqual(cfg["sample"]["r1"]["path"], str(forward))

    def test_missing_mate(self):
        (self.reads / "A_R2.fastq").unlink()
        with self.assertRaises(OSError):
            self.config()

    def test_duplicate_mate_and_unsafe_id(self):
        first = self.reads / "A_R1.fastq"
        alias = self.reads / "alias.fq"
        os.link(first, alias)
        for second in (first, alias):
            with self.assertRaisesRegex(ValueError, "different files"):
                self.config(self.argv + ["--r2", str(second)])
        with self.assertRaisesRegex(ValueError, "Invalid sample ID"):
            self.config(self.argv + ["--sample", "../A"])

    def test_reference_selection(self):
        cfg = self.config(self.argv + ["--reference", str(self.genomes / "b.fa")])
        self.assertEqual(cfg["reference_index"], 1)
        self.assertEqual(len(cfg["genomes"]), 2)

    def test_external_reference(self):
        ref = self.root / "reference.fa"
        ref.write_text(">chr2\nAAAA\n>chr1\nCCCC\n")
        cfg = self.config(self.argv + ["--reference", str(ref)])
        self.assertEqual(len(cfg["genomes"]), 3)
        self.assertEqual(cfg["genomes"][cfg["reference_index"]]["path"], str(ref))
        self.assertEqual(cfg["chromosomes"], ["chr2", "chr1"])

    def test_external_reference_alias_not_duplicated(self):
        ref = self.root / "reference.fa"
        os.link(self.ref, ref)
        records, index, _ = p.discover_genomes(self.genomes, ref)
        self.assertEqual(len(records), 2)
        self.assertEqual(records[index]["path"], str(ref))

    def test_large_panel(self):
        for i in range(1001):
            (self.genomes / f"genome{i:04d}.fa").write_text(">chr1\nAAGC\n>chr2\nTGCA\n")
        cfg = self.config()
        self.assertEqual(len(cfg["genomes"]), 1003)
        self.assertEqual(len({g["id"] for g in cfg["genomes"]}), 1003)

    def test_prepare_and_chromosome_validation(self):
        cfg = self.config()
        def fake_index(cmd, **kwargs):
            self.assertEqual(cmd[:2], ["samtools", "faidx"])
            names = p.headers(cmd[2])
            pathlib.Path(str(cmd[2]) + ".fai").write_text(
                "".join(f"{name}\t4\t6\t4\t5\n" for name in names))
        with patch.object(p, "run", side_effect=fake_index):
            p.execute_task(cfg, "prepare", cfg["reference_index"], 1)
            reference = p.reference_inputs(cfg)
            self.assertEqual((reference / "reference.fa").read_text(), self.ref.read_text())
        (self.genomes / "b.fa").write_text(">chr3\nAAGC\n")
        cfg = self.config()
        with patch.object(p, "run", side_effect=fake_index):
            with self.assertRaisesRegex(ValueError, "chromosome mismatch"):
                p.execute_task(cfg, "prepare", 1, 1)

    def test_finish_two_haplotypes(self):
        cfg = self.config()
        source = p.stage_dir(cfg, "consensus")
        source.mkdir(parents=True)
        p.atomic_json(source / "summary.json", {
            "sample": "A", "records": 1, "phased_heterozygous": 1,
            "homozygous": 0, "unphased_heterozygous": 0,
            "missing_or_nondiploid": 0, "selected_fraction": 1.0})
        for h in (1, 2):
            for suffix in ("", ".fai", ".gzi"):
                (source / f"A_hap{h}.fa.gz{suffix}").write_text("test")
        p.atomic_json(source / ".complete.json", {"files": {
            f.name: f.stat().st_size for f in source.iterdir() if f.is_file()}})
        p.execute_task(cfg, "finish", 0, 1)
        final = p.stage_dir(cfg, "finish")
        self.assertEqual(sorted(f.name for f in final.glob("*.fa.gz")), ["A_hap1.fa.gz", "A_hap2.fa.gz"])
        self.assertTrue((final / "_SUCCESS").is_file())

    def test_consensus_genotypes(self):
        source = self.root / "in.vcf.gz"
        dest = self.root / "out.vcf"
        with gzip.open(source, "wt") as f:
            f.write("##fileformat=VCFv4.2\n")
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
            for i, gt in enumerate(("0|1", "1/1", "0/0", "0/1", "./.", "1"), 1):
                f.write(f"chr1\t{i}\t.\tA\tC\t30\tPASS\t.\tGT\t{gt}\n")
        counts = p.select_consensus_variants(source, dest)
        self.assertEqual(counts, dict(records=6, phased_heterozygous=1, homozygous=2,
                                     unphased_heterozygous=1, missing_or_nondiploid=2))
        self.assertEqual(len([l for l in dest.read_text().splitlines() if not l.startswith("#")]), 3)

    def fake_workers(self, calls, fail_stage=None):
        def make_worker(stage):
            def worker(cfg, work, index, threads):
                calls.append((stage, index, threads))
                if stage == fail_stage:
                    raise ValueError("synthetic failure")
                (work / "data").write_text("ok")
                return ["data"]
            return worker
        return {stage: make_worker(stage) for stage in p.WORKERS}

    def test_launch_sequence_resume_and_manifest_guard(self):
        args = p.parser().parse_args(self.argv)
        cfg = self.config()
        calls = []
        with patch.object(p.shutil, "which", return_value="/bin/tool"), \
             patch.dict(p.WORKERS, self.fake_workers(calls)), patch.dict(os.environ):
            p.launch(args)
            self.assertEqual(calls, [(stage, i, 1) for stage, i in p.tasks(cfg)])
            calls.clear()
            p.launch(args)
            self.assertEqual(calls, [])
            with self.assertRaisesRegex(ValueError, "scientific settings"):
                p.launch(p.parser().parse_args(self.argv + ["--min-gq", "30"]))
            (p.stage_dir(cfg, "align") / "data").write_text("damaged")
            with self.assertRaisesRegex(ValueError, "Invalid existing stage output"):
                p.launch(args)

    def test_failure_stops_pipeline_and_resume(self):
        args = p.parser().parse_args(self.argv)
        cfg = self.config()
        calls = []
        with patch.object(p.shutil, "which", return_value="/bin/tool"), patch.dict(os.environ):
            with patch.dict(p.WORKERS, self.fake_workers(calls, "align")):
                with self.assertRaisesRegex(ValueError, "synthetic failure"):
                    p.launch(args)
            self.assertFalse(p.stage_dir(cfg, "align").exists())
            self.assertFalse(p.stage_dir(cfg, "call").exists())
            calls.clear()
            with patch.dict(p.WORKERS, self.fake_workers(calls)):
                p.launch(args)
            self.assertEqual([stage for stage, _, _ in calls], list(p.STAGES[3:]))

    def test_gfa_tasks_and_tool_requirements(self):
        graph = self.write_gfa("P\tchr1\t1+\t*\nP\tchr2\t2+\t*\n")
        argv = self.gfa_args(graph)
        cfg = self.config(argv)
        self.assertEqual(len(cfg["genomes"]), 1)
        self.assertEqual([s for s, _ in p.tasks(cfg)], ["prepare", *p.STAGES[2:]])
        self.assertEqual(cfg["gfa"], p.fingerprint(graph))
        def which(name):
            return None if name in ("pggb", "odgi") else "/bin/tool"
        calls = []
        with patch.object(p.shutil, "which", side_effect=which), \
             patch.dict(p.WORKERS, self.fake_workers(calls)), patch.dict(os.environ):
            p.launch(p.parser().parse_args(argv))
        self.assertEqual([stage for stage, _, _ in calls], ["prepare", *p.STAGES[2:]])
        with self.assertRaises(SystemExit):
            p.parser().parse_args(self.argv + ["--gfa", str(graph)])

    def vcf_args(self, graph):
        argv = self.argv.copy()
        idx = argv.index("--r2")
        del argv[idx:idx+2]
        idx = argv.index("--genomes")
        argv[idx:idx+2] = ["--vcf", str(graph)]
        return argv + ["--mode", "vcf-graph"]

    def write_vcf(self, records=None, compressed=False):
        path = self.root / ("panel.vcf.gz" if compressed else "panel.vcf")
        header = ("##fileformat=VCFv4.2\n"
                  "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\n")
        if records is None:
            records = "chr1\t2\t.\tA\tC\t.\tPASS\t.\tGT\t0|1\n"
        if compressed:
            with gzip.open(path, "wt") as out:
                out.write(header + records)
        else:
            path.write_text(header + records)
        return path

    def test_mode_input_contract(self):
        argv = self.argv.copy()
        idx = argv.index("--r2")
        del argv[idx:idx+2]
        with self.assertRaisesRegex(ValueError, "requires --r2"):
            self.config(argv)
        vcf = self.write_vcf(compressed=True)
        cfg = self.config(self.vcf_args(vcf))
        self.assertEqual(cfg["sample"].keys(), {"name", "r1"})
        self.assertEqual(cfg["mode"], "vcf-graph")
        self.assertEqual([s for s, _ in p.tasks(cfg)],
                         ["prepare", "pangenie_index", "pangenie", "consensus", "finish"])
        self.assertEqual(cfg["options"], {"asm_preset": "asm20", "kmer_size": 31})
        with self.assertRaisesRegex(ValueError, "omit --r2"):
            self.config(self.vcf_args(vcf) + ["--r2", str(self.reads / "A_R2.fastq")])
        with self.assertRaisesRegex(ValueError, "--vcf requires"):
            self.config(self.vcf_args(vcf) + ["--mode", "graph", "--r2", str(self.reads / "A_R2.fastq")])
        with self.assertRaisesRegex(ValueError, "--gfa requires"):
            gfa_argv = self.gfa_args(self.write_gfa("P\tchr1\t1+\t*\n"))
            mate = gfa_argv.index("--r2")
            del gfa_argv[mate:mate+2]
            self.config(gfa_argv + ["--mode", "vcf-graph"])

    def test_assembly_pairs_and_source_reference(self):
        panel = self.root / "panel"
        panel.mkdir()
        for name in ("P.hap1.Chr01_15.fa", "P.hap2.Chr01_15.fa"):
            (panel / name).write_text(self.ref.read_text())
        argv = self.argv.copy()
        idx = argv.index("--r2")
        del argv[idx:idx+2]
        argv += ["--mode", "vcf-graph", "--genomes", str(panel)]
        cfg = self.config(argv)
        self.assertEqual(list(cfg["pairs"]), ["P.Chr01_15"])
        self.assertEqual([cfg["genomes"][i]["filename"] for i in cfg["pairs"]["P.Chr01_15"]],
                         ["P.hap1.Chr01_15.fa", "P.hap2.Chr01_15.fa"])
        self.assertIn(("vcf_build", 0), list(p.shared_tasks(cfg)))
        (panel / "P.hap2.Chr01_15.fa").unlink()
        with self.assertRaisesRegex(ValueError, "Missing source haplotype"):
            self.config(argv)

    def test_shared_graph_reuse_for_new_samples(self):
        calls = []
        cfg = self.config()
        argv_b = self.argv + ["--sample", "B", "--r1", str(self.reads / "B_R1.fastq"),
                              "--r2", str(self.reads / "B_R2.fastq"), "--min-gq", "33"]
        cfg_b = self.config(argv_b)
        self.assertEqual(p.shared_config(cfg), p.shared_config(cfg_b))
        self.assertNotEqual(cfg["output"], cfg_b["output"])
        with patch.object(p.shutil, "which", return_value="/bin/tool"), \
             patch.dict(p.WORKERS, self.fake_workers(calls)), patch.dict(os.environ):
            p.launch(p.parser().parse_args(self.argv))
            calls.clear()
            p.launch(p.parser().parse_args(argv_b))
            self.assertEqual(calls, [(stage, i, 1) for stage, i in p.sample_tasks(cfg_b)])
            with self.assertRaisesRegex(ValueError, "Incompatible"):
                p.launch(p.parser().parse_args(argv_b + ["--segment-length", "5000"]))

    def test_shared_pangenie_reuse_and_mode_isolation(self):
        calls = []
        argv = self.vcf_args(self.write_vcf())
        cfg = self.config(argv)
        argv_b = argv + ["--sample", "B", "--r1", str(self.reads / "B_R1.fastq")]
        with patch.object(p.shutil, "which", return_value="/bin/tool"), \
             patch.object(p, "pangenie_version"), \
             patch.dict(p.WORKERS, self.fake_workers(calls)), patch.dict(os.environ):
            p.launch(p.parser().parse_args(argv))
            calls.clear()
            p.launch(p.parser().parse_args(argv_b))
            self.assertEqual(calls, [(stage, i, 1) for stage, i in p.sample_tasks(cfg)])
            with self.assertRaisesRegex(ValueError, "Incompatible"):
                p.launch(p.parser().parse_args(argv_b + ["--kmer-size", "21"]))
        self.assertNotEqual(self.config()["shared_output"], cfg["shared_output"])

    def test_concurrent_samples_build_shared_index_once(self):
        # Actual separate Linux processes exercising flock and atomic receipts.
        ctx = multiprocessing.get_context("fork")
        entered, release, second_started = ctx.Event(), ctx.Event(), ctx.Event()
        history = self.root / "history.txt"
        argv = self.vcf_args(self.write_vcf())
        argv_b = argv + ["--sample", "B", "--r1", str(self.reads / "B_R1.fastq")]
        def make_worker(stage):
            def worker(cfg, work, index, threads):
                if stage == "pangenie_index":
                    entered.set()
                    if not release.wait(15):
                        raise RuntimeError("test timeout")
                with open(history, "a") as out:
                    out.write(stage + ":" + cfg["sample"]["name"] + "\n")
                (work / "data").write_text("ok")
                return ["data"]
            return worker
        def launch(args, started=None):
            if started is not None:
                started.set()
            p.launch(p.parser().parse_args(args))
        workers = {s: make_worker(s) for s in p.WORKERS}
        with patch.object(p.shutil, "which", return_value="/bin/tool"), \
             patch.object(p, "pangenie_version"), patch.dict(p.WORKERS, workers):
            a = ctx.Process(target=launch, args=(argv,))
            b = ctx.Process(target=launch, args=(argv_b, second_started))
            a.start()
            try:
                self.assertTrue(entered.wait(10))
                b.start()
                self.assertTrue(second_started.wait(10))
                release.set()
                a.join(20)
                b.join(20)
                self.assertEqual((a.exitcode, b.exitcode), (0, 0))
            finally:
                release.set()
                for process in (a, b):
                    if process.pid is not None and process.is_alive():
                        process.terminate()
                        process.join(5)
        lines = history.read_text().splitlines()
        self.assertEqual(sum(x.startswith("pangenie_index:") for x in lines), 1)
        self.assertIn("pangenie:A", lines)
        self.assertIn("pangenie:B", lines)
        self.assertTrue(p.receipt_ok(p.stage_dir(self.config(argv_b), "finish")))

    def test_panel_validation_and_gt_only(self):
        panel = self.write_vcf("chr1\t100\t.\tA\tC,G\t.\tPASS\t.\tGT:PS\t1|.:100\n"
                               "chr1\t101\t.\tA\tT\t.\tPASS\t.\tGT:PS\t0|1:100\n"
                               "chr2\t1\t.\tA\tC\t.\tPASS\t.\tGT\t0|1\n")
        lengths = {"chr1": 200, "chr2": 200}
        counts, chromosomes = p.validate_bubbles(panel, lengths, kmer_size=31)
        self.assertEqual((counts["records"], counts["indexable_records"], chromosomes), (3, 2, ["chr1"]))
        dest = self.root / "gt.vcf"
        p.panel_gt_only(panel, dest)
        records = [line for line in dest.read_text().splitlines() if not line.startswith("#")]
        self.assertTrue(records[0].endswith("\tGT\t1|."))
        self.assertTrue(records[1].endswith("\tGT\t0|1"))
        for rec, message in [
            ("chr1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n", "Unphased"),
            ("chr1\t100\t.\tA\t<DEL>\t.\tPASS\t.\tGT\t0|1\n", "sequence-resolved"),
            ("chr1\t100\t.\tAA\tC\t.\tPASS\t.\tGT\t0|1\nchr1\t101\t.\tA\tT\t.\tPASS\t.\tGT\t0|1\n", "Overlapping"),
            ("chr1\t100\t.\tA\tC\t.\tPASS\t.\tGT:PS\t0|1:100\nchr1\t101\t.\tA\tT\t.\tPASS\t.\tGT:PS\t0|1:101\n", "multiple phase blocks"),
        ]:
            with self.subTest(rec=rec), self.assertRaisesRegex(ValueError, message):
                p.validate_bubbles(self.write_vcf(rec), lengths)

    def test_pangenie_r1_only_native_phasing(self):
        reads = self.root / "reads.fastq.gz"
        with gzip.open(reads, "wt") as out:
            out.write("@r\nACGT\n+\nIIII\n")
        cfg = self.config(self.vcf_args(self.write_vcf()) + ["--r1", str(reads)])
        work = self.root / "work"
        work.mkdir()
        idx = self.root / "index"
        idx.mkdir()
        prep = self.root / "prep"
        prep.mkdir()
        shutil.copyfile(self.ref, prep / "reference.fa")
        shutil.copyfile(str(self.ref) + ".fai", prep / "reference.fa.fai")
        commands = []
        def fake_run(cmd, stdout=None, **kwargs):
            commands.append(cmd)
            if cmd[0] == "PanGenie":
                self.assertEqual(pathlib.Path(cmd[cmd.index("-i")+1]).read_text(), "@r\nACGT\n+\nIIII\n")
                self.assertIn("-p", cmd)
                self.assertNotIn("-g", cmd)
                self.assertNotIn("-u", cmd)
                (work / "A_phasing.vcf").write_text(
                    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n"
                    "chr1\t2\t.\tA\tC\t.\tPASS\t.\tGT\t1|.\n")
            elif cmd[:2] == ["bcftools", "sort"]:
                (work / "phased.vcf.gz").write_text("vcf")
            elif cmd[:2] == ["bcftools", "index"]:
                (work / "phased.vcf.gz.tbi").write_text("index")
        with patch.object(p, "completed", return_value=idx), \
             patch.object(p, "reference_inputs", return_value=prep), \
             patch.object(p, "run", side_effect=fake_run), patch.object(p, "vcf_check"):
            files = p.pangenie(cfg, work, 0, 1)
        self.assertIn("phased.vcf.gz", files)
        self.assertFalse((work / "reads.fastq").exists())
        self.assertEqual(p.load(work / "phasing_summary.json")["called_alleles"], 1)
        self.assertEqual([c[:2] for c in commands[1:]], [["bcftools", "sort"], ["bcftools", "index"]])

    def gfa_args(self, graph):
        argv = self.argv.copy()
        idx = argv.index("--genomes")
        argv[idx:idx+2] = ["--gfa", str(graph)]
        return argv

    def write_gfa(self, paths, compressed=False):
        graph = self.root / ("graph.gfa.gz" if compressed else "graph.gfa")
        data = "H\tVN:Z:1.1\nS\t1\tAAGC\nS\t2\tTGCA\nS\t3\tGCTT\nS\t4\tAAGC\n" + paths
        if compressed:
            with gzip.open(graph, "wt") as f:
                f.write(data)
        else:
            graph.write_text(data)
        return graph

    def mock_graph_digests(self, graph):
        """Spell tiny candidate paths for unit tests without installing VG."""
        nodes, paths = {}, {}
        for line in graph.read_text().splitlines():
            f = line.split("\t")
            if f[0] == "S":
                nodes[f[1]] = f[2]
            elif f[0] == "P" and f[1].startswith(p.CANDIDATE_PREFIX):
                paths[f[1]] = f[2].split(",")
        rev = str.maketrans("ACGT", "TGCA")
        return {name: hashlib.sha256("".join(
            nodes[step[:-1]] if step[-1] == "+" else nodes[step[:-1]].translate(rev)[::-1]
            for step in steps).encode()).hexdigest() for name, steps in paths.items()}

    def select_reference(self, graph):
        cfg = self.config(self.gfa_args(graph))
        dest = self.root / "reference.gfa"
        with patch.object(p, "graph_path_digests", side_effect=self.mock_graph_digests):
            p.external_reference_gfa(cfg, dest, self.ref)
        return dest.read_text(), p.load(self.root / "reference_paths.json")

    def test_auto_reference_prefers_exact_names(self):
        graph = self.write_gfa("P\tchr1\t1+\t*\nP\tchr2\t2+\t*\n"
                               "P\tOther#1#chr1\t4+\t*\nP\tOther#1#chr2\t2+\t*\n")
        result, mapping = self.select_reference(graph)
        self.assertEqual(mapping, {"chr1": "chr1", "chr2": "chr2"})
        self.assertIn("P\tPACHA_REF#chr1\t1+\t*\n", result)
        self.assertNotIn(p.CANDIDATE_PREFIX, result)

    def test_auto_reference_matches_pansn_and_walks(self):
        graph = self.write_gfa("P\tWrong#1#chr1\t3+\t*\nP\tWrong#1#chr2\t2+\t*\n"
                               "P\tRef#1#chr1\t1+\t0M\nW\tRef\t1\tchr2\t0\t4\t<2\n", True)
        original = graph.read_bytes()
        result, mapping = self.select_reference(graph)
        self.assertEqual(mapping, {"chr1": "Ref#1#chr1", "chr2": "Ref#1#chr2"})
        self.assertIn("P\tPACHA_REF#chr1\t1+\t0M\n", result)
        self.assertIn("P\tPACHA_REF#chr2\t2-\t*\n", result)
        self.assertNotIn(p.CANDIDATE_PREFIX, result)
        self.assertEqual(graph.read_bytes(), original)

    def test_auto_reference_falls_back_from_mismatching_plain_names(self):
        graph = self.write_gfa("P\tchr1\t3+\t*\nP\tchr2\t2+\t*\n"
                               "W\tRef\t1\tchr1\t0\t4\t<3\nP\tRef#1#chr2\t2+\t*\n")
        result, mapping = self.select_reference(graph)
        self.assertEqual(mapping["chr1"], "Ref#1#chr1")
        self.assertIn("P\tPACHA_REF#chr1\t3-\t*\n", result)

    def test_auto_reference_rejects_incomplete_and_mismatched_paths(self):
        for paths, message in [
            ("P\tA#1#chr1\t1+\t*\nP\tB#1#chr2\t2+\t*\n", "No complete"),
            ("P\tchr1\t1+\t*\nP\tchr1\t1+\t*\nP\tchr2\t2+\t*\n", "No complete"),
            ("P\tchr1\t1+\t2M\nP\tchr2\t2+\t*\n", "No complete"),
            ("W\tA\t1\tchr1\t1\t4\t>1\nP\tA#1#chr2\t2+\t*\n", "No complete"),
            ("P\tchr1\t3+\t*\nP\tchr2\t2+\t*\n", "do not match"),
            ("P\tPACHA_REF#chr1\t1+\t*\n", "reserved PACHA"),
        ]:
            with self.subTest(paths=paths), self.assertRaisesRegex(ValueError, message):
                self.select_reference(self.write_gfa(paths))

    def test_auto_reference_ambiguity(self):
        shared = "P\tA#1#chr1\t1+\t*\nP\tA#1#chr2\t2+\t*\n"
        graph = self.write_gfa(shared + "P\tB#1#chr1\t4+\t*\nP\tB#1#chr2\t2+\t*\n")
        with self.assertRaisesRegex(ValueError, "Ambiguous GFA reference"):
            self.select_reference(graph)
        graph = self.write_gfa(shared + "P\tB#1#chr1\t1+\t*\nP\tB#1#chr2\t2+\t*\n")
        _, mapping = self.select_reference(graph)
        self.assertEqual(mapping["chr1"], "A#1#chr1")

    def test_gfa_index_uses_existing_graph(self):
        graph = self.write_gfa("P\tchr1\t1+\t*\nP\tchr2\t2+\t*\n")
        cfg = self.config(self.gfa_args(graph))
        work = self.root / "index"
        work.mkdir()
        prep = self.root / "prep"
        prep.mkdir()
        shutil.copyfile(self.ref, prep / "reference.fa")
        shutil.copyfile(str(self.ref) + ".fai", prep / "reference.fa.fai")
        commands = []
        def fake_run(cmd, stdout=None, **kwargs):
            commands.append(cmd)
            if cmd[:2] == ["vg", "deconstruct"]:
                pathlib.Path(stdout).write_text("vcf")
            elif cmd[:2] == ["bcftools", "sort"]:
                (work / "pangenome.vcf.gz").write_text("vcf")
            elif cmd[:2] == ["bcftools", "index"]:
                (work / "pangenome.vcf.gz.tbi").write_text("index")
            elif cmd[:2] == ["vg", "autoindex"]:
                for suffix in (".giraffe.gbz", ".dist", ".shortread.withzip.min", ".shortread.zipcodes"):
                    (work / ("pangenome" + suffix)).write_text("index")
        with patch.object(p, "reference_inputs", return_value=prep), \
             patch.object(p, "graph_path_digests", side_effect=self.mock_graph_digests), \
             patch.object(p, "run", side_effect=fake_run), \
             patch.object(p, "vcf_check", return_value=["source"]), \
             patch.object(p, "capture", return_value="chr1\nchr2\n"):
            files = p.index_graph(cfg, work, 0, 1)
        self.assertEqual([c[:2] for c in commands], [
            ["vg", "deconstruct"], ["bcftools", "sort"], ["bcftools", "index"], ["vg", "autoindex"]])
        self.assertIn(p.EXTERNAL_REF_PREFIX, commands[0])
        self.assertIn("reference_paths.json", files)
        self.assertNotIn("merged.og", files)

    @unittest.skipUnless(shutil.which("vg"), "requires installed VG")
    def test_real_vg_reference_paths(self):
        graph = self.write_gfa("P\tWrong#1#chr1\t3+\t*\nP\tWrong#1#chr2\t2+\t*\n"
                               "P\tRef#1#chr1\t1+\t*\nW\tRef\t1\tchr2\t0\t4\t>2\n")
        cfg = self.config(self.gfa_args(graph))
        dest = self.root / "reference.gfa"
        p.external_reference_gfa(cfg, dest, self.ref)
        self.assertEqual(p.load(self.root / "reference_paths.json")["chr1"], "Ref#1#chr1")
        # Verify the final aliases are not silently renamed as haplotype paths.
        expected = {p.EXTERNAL_REF_PREFIX + chrom: digest
                    for chrom, digest in p.fasta_digests(self.ref).items()}
        self.assertEqual(p.graph_path_digests(dest, p.EXTERNAL_REF_PREFIX), expected)

    def test_built_graph_reference_aliases(self):
        cfg = self.config()
        work = self.root / "built"
        work.mkdir()
        records = ["H\tVN:Z:1.1", "S\t1\tAAGC", "S\t2\tTGCA"]
        for genome in cfg["genomes"]:
            for chrom, node in (("chr1", "1"), ("chr2", "2")):
                records.append(f"P\t{genome['id']}#1#{chrom}\t{node}+\t*")
        def fake_run(cmd, stdout=None, **kwargs):
            if cmd[:2] == ["odgi", "view"]:
                pathlib.Path(stdout).write_text("\n".join(records) + "\n")
        with patch.object(p, "completed", return_value=work), \
             patch.object(p, "run", side_effect=fake_run):
            p.built_reference_gfa(cfg, work, 1)
        result = (work / "reference.gfa").read_text()
        for record in records:
            self.assertIn(record + "\n", result)
        self.assertIn("P\tPACHA_REF#chr1\t1+\t*\n", result)
        self.assertIn("P\tPACHA_REF#chr2\t2+\t*\n", result)
        self.assertNotIn("PACHA_REF#1#", result)

    @unittest.skipUnless(shutil.which("vg"), "requires installed VG")
    def test_real_vg_deconstruct_reference_alias(self):
        # A small connected graph with a single SNP bubble.
        reference = self.root / "single.fa"
        reference.write_text(">chr1\nAACGCC\n")
        pathlib.Path(str(reference) + ".fai").write_text("chr1\t6\t6\t6\t7\n")
        graph = self.root / "bubble.gfa"
        graph.write_text(
            "H\tVN:Z:1.1\n"
            "S\t1\tAAC\nS\t2\tG\nS\t3\tT\nS\t4\tCC\n"
            "L\t1\t+\t2\t+\t0M\nL\t1\t+\t3\t+\t0M\n"
            "L\t2\t+\t4\t+\t0M\nL\t3\t+\t4\t+\t0M\n"
            "P\tRef#1#chr1\t1+,2+,4+\t*\n"
            "P\tOther#1#chr1\t1+,3+,4+\t*\n")
        cfg = self.config(self.gfa_args(graph) + ["--reference", str(reference)])
        dest = self.root / "reference.gfa"
        p.external_reference_gfa(cfg, dest, reference)
        result = p.capture(["vg", "deconstruct", "-C", "-P", p.EXTERNAL_REF_PREFIX,
                            "-t", "1", dest])
        self.assertIn("##contig=<ID=chr1,length=6>", result)
        records = [line.split("\t") for line in result.splitlines() if line and not line.startswith("#")]
        self.assertTrue(records, "Expected a SNP bubble in the deconstructed VCF")
        self.assertTrue(all(record[0] == "chr1" for record in records))
        header = next(line for line in result.splitlines() if line.startswith("#CHROM"))
        self.assertTrue({"Ref", "Other"}.issubset(header.split("\t")[9:]))


if __name__ == "__main__":
    unittest.main()
