import argparse
import gzip
import hashlib
import importlib.machinery
import importlib.util
import os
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
        self.assertEqual(actual, {"--help", "--version", "--sample", "--r1", "--r2",
            "--genomes", "--gfa", "--reference", "--threads", "--output",
            "--segment-length", "--mapping-identity", "--poa-preset", "--min-match",
            "--poa-length", "--poa-padding", "--min-aln-identity", "--min-mapq",
            "--min-qual", "--min-gq", "--min-depth"})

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

    def test_required_inputs(self):
        for flag in ("--sample", "--r1", "--r2", "--genomes", "--reference", "--output"):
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
        return {stage: make_worker(stage) for stage in p.STAGES}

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
        self.assertIn("P\tPACHA_REF#1#chr1\t1+\t*\n", result)
        self.assertNotIn(p.CANDIDATE_PREFIX, result)

    def test_auto_reference_matches_pansn_and_walks(self):
        graph = self.write_gfa("P\tWrong#1#chr1\t3+\t*\nP\tWrong#1#chr2\t2+\t*\n"
                               "P\tRef#1#chr1\t1+\t0M\nW\tRef\t1\tchr2\t0\t4\t<2\n", True)
        original = graph.read_bytes()
        result, mapping = self.select_reference(graph)
        self.assertEqual(mapping, {"chr1": "Ref#1#chr1", "chr2": "Ref#1#chr2"})
        self.assertIn("P\tPACHA_REF#1#chr1\t1+\t0M\n", result)
        self.assertIn("P\tPACHA_REF#1#chr2\t2-\t*\n", result)
        self.assertNotIn(p.CANDIDATE_PREFIX, result)
        self.assertEqual(graph.read_bytes(), original)

    def test_auto_reference_falls_back_from_mismatching_plain_names(self):
        graph = self.write_gfa("P\tchr1\t3+\t*\nP\tchr2\t2+\t*\n"
                               "W\tRef\t1\tchr1\t0\t4\t<3\nP\tRef#1#chr2\t2+\t*\n")
        result, mapping = self.select_reference(graph)
        self.assertEqual(mapping["chr1"], "Ref#1#chr1")
        self.assertIn("P\tPACHA_REF#1#chr1\t3-\t*\n", result)

    def test_auto_reference_rejects_incomplete_and_mismatched_paths(self):
        for paths, message in [
            ("P\tA#1#chr1\t1+\t*\nP\tB#1#chr2\t2+\t*\n", "No complete"),
            ("P\tchr1\t1+\t*\nP\tchr1\t1+\t*\nP\tchr2\t2+\t*\n", "No complete"),
            ("P\tchr1\t1+\t2M\nP\tchr2\t2+\t*\n", "No complete"),
            ("W\tA\t1\tchr1\t1\t4\t>1\nP\tA#1#chr2\t2+\t*\n", "No complete"),
            ("P\tchr1\t3+\t*\nP\tchr2\t2+\t*\n", "do not match"),
            ("P\tPACHA_REF#1#chr1\t1+\t*\n", "reserved PACHA"),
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


if __name__ == "__main__":
    unittest.main()
