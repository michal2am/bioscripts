"""Unit and end-to-end integration tests for the universal md_analysis QC package."""

from __future__ import annotations

import importlib.util
import json
import math
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

SCRIPT_ROOT = Path(__file__).resolve().parent.parent
if str(SCRIPT_ROOT) not in sys.path:
    sys.path.insert(0, str(SCRIPT_ROOT))

from md_analysis.config import AnalysisConfig, ReplicaContext, ReplicaInput
from md_analysis.discovery import (
    classify_gromacs_stage,
    discover_replicas,
    discover_stage_files,
    natural_sort_key,
    resolve_workspace_paths,
)
from md_analysis.io import clean_segment_labels, detect_protein_chains, split_residues_into_chains
from md_analysis.metrics import (
    BaseMetric,
    get_metric_class,
    list_metrics,
    list_metrics_by_system,
    list_system_presets,
    list_universal_metrics,
    register_metric,
)
from md_analysis.metrics.base import MetricResult
from md_analysis.metrics.edr_audit import parse_gromacs_log
from md_analysis.plotting.layout import compute_multipanel_layout
from md_analysis.plotting.style import (
    detect_replica_count_drops,
    get_series_styles,
    hex_to_rgba,
    stride_indices,
)
from md_analysis.qc import QCCheck, worst_status
from md_analysis.reporting import generate_qc_report
import run_analysis


def _has_module(name: str) -> bool:
    return importlib.util.find_spec(name) is not None


class TestDiscoveryAndPaths(unittest.TestCase):
    def test_natural_sort_orders_sys10_after_sys9(self) -> None:
        names = ["sys10", "sys2", "sys1", "sys9", "sys3"]
        self.assertEqual(sorted(names, key=natural_sort_key), ["sys1", "sys2", "sys3", "sys9", "sys10"])

    def test_resolve_workspace_paths_from_analysis_dir(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_POPC80CHOL20"
            (top / "sys1").mkdir(parents=True)
            (top / "sys2").mkdir(parents=True)
            analysis_dir = top / "analysis"
            analysis_dir.mkdir(parents=True)

            root, out = resolve_workspace_paths(cwd=analysis_dir)
            self.assertEqual(root, top.resolve())
            self.assertEqual(out, analysis_dir.resolve())

            root2, out2 = resolve_workspace_paths(cwd=top)
            self.assertEqual(root2, top.resolve())
            self.assertEqual(out2, analysis_dir.resolve())

    def test_discover_replicas_ignores_gromacs_backups_and_sorts_naturally(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp)
            for name in ["sys10", "sys2", "sys1"]:
                d = top / name
                d.mkdir()
                (d / "md.tpr").write_text("tpr")
                (d / "md.gro").write_text("gro")
                (d / "md_center.xtc").write_text("xtc")
                (d / "#md_center.xtc.1#").write_text("backup")
                (d / ".hidden.xtc").write_text("hidden")

            (top / "analysis").mkdir()
            (top / "mdp").mkdir()

            reps = discover_replicas(top)
            self.assertEqual([r.name for r in reps], ["sys1", "sys2", "sys10"])
            self.assertEqual(reps[0].xtc.name, "md_center.xtc")

    def test_discover_replicas_raises_on_ambiguous_xtc(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp)
            d = top / "sys1"
            d.mkdir()
            (d / "md.tpr").write_text("tpr")
            (d / "raw.xtc").write_text("xtc1")
            (d / "center.xtc").write_text("xtc2")

            with self.assertRaises(ValueError) as ctx:
                discover_replicas(top)
            self.assertIn("--xtc-pattern", str(ctx.exception))

            reps = discover_replicas(top, xtc_pattern="*center*.xtc")
            self.assertEqual(len(reps), 1)
            self.assertEqual(reps[0].xtc.name, "center.xtc")

    def test_discover_replicas_auto_selects_stargate_center_scheme_and_stages(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_POPC100"
            d = top / "sys1"
            d.mkdir(parents=True)
            # Standard CHARMM-GUI / GROMACS stages
            for ext in ("edr", "log", "tpr", "gro"):
                (d / f"step6.0_minimization.{ext}").write_text("x")
            for i in range(1, 7):
                for ext in ("edr", "log", "xtc", "tpr", "gro"):
                    (d / f"step6.{i}_equilibration.{ext}").write_text("x")
            for ext in ("edr", "log", "xtc", "tpr", "gro"):
                (d / f"step7_production.{ext}").write_text("x")
            # Concatenated + centered scheme files
            (d / "8V8S_POPC100_concat_sys1.xtc").write_text("concat")
            (d / "8V8S_POPC100_center_sys1.xtc").write_text("center")
            (d / "8V8S_POPC100_center_sys1.tpr").write_text("center_tpr")
            (d / "8V8S_POPC100_center_sys1.gro").write_text("center_gro")

            reps = discover_replicas(top)
            self.assertEqual(len(reps), 1)
            rep = reps[0]
            self.assertEqual(rep.xtc.name, "8V8S_POPC100_center_sys1.xtc")
            self.assertEqual(rep.tpr.name, "8V8S_POPC100_center_sys1.tpr")
            self.assertEqual(rep.gro.name, "8V8S_POPC100_center_sys1.gro")
            self.assertEqual(rep.concat_xtc.name, "8V8S_POPC100_concat_sys1.xtc")
            self.assertEqual(len(rep.stages), 8)
            self.assertEqual(rep.stages[0].phase, "minimization")
            self.assertEqual([s.phase for s in rep.stages[1:7]], ["equilibration"] * 6)
            self.assertEqual(rep.stages[7].phase, "production")

        # Also supports `<prefix>_<sysN>_center.<ext>` and `<prefix>_<sysN>_concat.xtc` order
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_POPC100"
            d = top / "sys1"
            d.mkdir(parents=True)
            (d / "step7_production.xtc").write_text("x")
            (d / "step7_production.tpr").write_text("x")
            (d / "step7_production.gro").write_text("x")
            (d / "8V8S_POPC100_sys1_concat.xtc").write_text("concat")
            (d / "8V8S_POPC100_sys1_center.xtc").write_text("center")
            (d / "8V8S_POPC100_sys1_center.tpr").write_text("center_tpr")
            (d / "8V8S_POPC100_sys1_center.gro").write_text("center_gro")

            reps = discover_replicas(top)
            self.assertEqual(reps[0].xtc.name, "8V8S_POPC100_sys1_center.xtc")
            self.assertEqual(reps[0].tpr.name, "8V8S_POPC100_sys1_center.tpr")
            self.assertEqual(reps[0].gro.name, "8V8S_POPC100_sys1_center.gro")
            self.assertEqual(reps[0].concat_xtc.name, "8V8S_POPC100_sys1_concat.xtc")

    def test_discover_replicas_allows_edr_only_when_trajectory_not_required(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_EQUIL_ONLY"
            d = top / "sys1"
            d.mkdir(parents=True)
            (d / "step6.0_minimization.log").write_text("Steepest Descents converged")
            (d / "step6.1_equilibration.log").write_text("Finished mdrun")

            reps = discover_replicas(top, require_trajectory=False)
            self.assertEqual(len(reps), 1)
            self.assertIsNone(reps[0].xtc)
            self.assertEqual(len(reps[0].stages), 2)

    def test_classify_gromacs_stage_variants(self) -> None:
        self.assertEqual(classify_gromacs_stage("step6.0_minimization"), "minimization")
        self.assertEqual(classify_gromacs_stage("em"), "minimization")
        self.assertEqual(classify_gromacs_stage("step6.4_equilibration"), "equilibration")
        self.assertEqual(classify_gromacs_stage("npt"), "equilibration")
        self.assertEqual(classify_gromacs_stage("step7_production.part0002"), "production")
        self.assertEqual(classify_gromacs_stage("md_0_1"), "production")


class TestLogParserAndQCReporting(unittest.TestCase):
    def test_parse_gromacs_minimization_and_prod_logs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            em_log = Path(tmp) / "step6.0_minimization.log"
            em_log.write_text(
                "\n".join(
                    [
                        "Steepest Descents converged to Fmax < 1000 in 412 steps",
                        "Potential Energy  = -1.4523100e+06",
                        "Maximum force     =  6.1234500e+02 on atom 4812",
                    ]
                ),
                encoding="utf-8",
            )
            em_info = parse_gromacs_log(em_log)
            self.assertTrue(em_info["finished"])
            self.assertTrue(em_info["em_converged"])
            self.assertAlmostEqual(em_info["fmax"], 612.345, places=3)
            self.assertEqual(em_info["fmax_atom"], 4812)
            self.assertEqual(em_info["lincs_warnings"], 0)

            prod_log = Path(tmp) / "step7_production.log"
            prod_log.write_text(
                "\n".join(
                    [
                        "   dt                   = 0.002",
                        "           Step           Time",
                        "              0        0.00000",
                        "",
                        "   Energies (kJ/mol)",
                        "      Potential    Kinetic En.   Total Energy    Temperature Pressure (bar)",
                        "   -1.40000e+06    2.80000e+05   -1.12000e+06    3.10100e+02    1.50000e+00",
                        "",
                        "Step 100, time 0.2 (ps)  LINCS WARNING",
                        "           Step           Time",
                        "          50000      100.00000",
                        "",
                        "   Energies (kJ/mol)",
                        "      Potential    Kinetic En.   Total Energy    Temperature Pressure (bar)",
                        "   -1.40100e+06    2.80500e+05   -1.12050e+06    3.09900e+02   -2.10000e+00",
                        "",
                        "Performance:      112.450        0.213",
                        "Finished mdrun on rank 0",
                    ]
                ),
                encoding="utf-8",
            )
            prod_info = parse_gromacs_log(prod_log)
            self.assertTrue(prod_info["finished"])
            self.assertAlmostEqual(prod_info["dt_ps"], 0.002)
            self.assertEqual(prod_info["lincs_warnings"], 1)
            self.assertEqual(prod_info["lincs_warning_lines"], [9])
            self.assertAlmostEqual(prod_info["ns_per_day"], 112.45)
            self.assertEqual(len(prod_info["log_energy_records"]), 2)
            self.assertAlmostEqual(prod_info["log_energy_records"][0]["Temperature"], 310.1)

            # Benign startup constraint projection (continuation = no in step6.1) must NOT trigger LINCS warning
            equil_log = Path(tmp) / "step6.1_equilibration.log"
            equil_log.write_text(
                "\n".join(
                    [
                        "Constraining the starting coordinates (step 0)",
                        "Constraining the coordinates at t0-dt (step 0)",
                        "rms relative constraint deviation after constraining: 3.12e-06",
                        "Finished mdrun on rank 0",
                    ]
                ),
                encoding="utf-8",
            )
            eq_info = parse_gromacs_log(equil_log)
            self.assertEqual(eq_info["lincs_warnings"], 0)
            self.assertEqual(eq_info["lincs_warning_lines"], [])

            # Real two-line LINCS warning must be counted ONCE (not doubled by detail line)
            real_warn_log = Path(tmp) / "step6.2_equilibration.log"
            real_warn_log.write_text(
                "\n".join(
                    [
                        "Step 42, time 0.042 (ps)  LINCS WARNING",
                        "relative constraint deviation after LINCS:",
                        "rms 0.001234, max 0.081234 (between atoms 100 and 101)",
                        "Fatal error:",
                        "Too many LINCS warnings",
                    ]
                ),
                encoding="utf-8",
            )
            rw_info = parse_gromacs_log(real_warn_log)
            self.assertEqual(rw_info["lincs_warnings"], 1)
            self.assertEqual(rw_info["lincs_warning_lines"], [1])
            self.assertEqual(rw_info["fatal_errors"], 1)
            self.assertEqual(rw_info["fatal_error_lines"], [4])

    def test_qc_report_generation_and_status_precedence(self) -> None:
        self.assertEqual(worst_status(["PASS", "INFO"]), "PASS")
        self.assertEqual(worst_status(["PASS", "WARN", "INFO"]), "WARN")
        self.assertEqual(worst_status(["PASS", "WARN", "FAIL"]), "FAIL")

        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "TEST_SYS"
            out = top / "analysis"
            cfg = AnalysisConfig(root_dir=top, output_dir=out, system_name="TEST_SYS")
            ctx1 = ReplicaContext(replica=ReplicaInput(name="sys1", directory=top / "sys1"))
            ctx2 = ReplicaContext(replica=ReplicaInput(name="sys2", directory=top / "sys2"))

            res = MetricResult(
                metric_name="rmsd",
                per_replica={},
                average=None,
                summary=None,
                qc_checks=[
                    QCCheck("rmsd", "rmsd_stability", "sys1", "PASS", "1.4 Å", "<= 3.0 Å"),
                    QCCheck("rmsd", "rmsd_stability", "sys2", "WARN", "3.4 Å", "<= 3.0 Å"),
                ],
            )
            overall, checks, files = generate_qc_report(
                config=cfg,
                contexts=[ctx1, ctx2],
                metric_results={"rmsd": res},
                metric_files={"rmsd": []},
            )
            self.assertEqual(overall, "WARN")
            self.assertEqual(len(checks), 2)
            file_names = {p.name for p in files}
            self.assertEqual(
                file_names,
                {"qc_checks.csv", "qc_report.json", "qc_report.md", "qc_report.html"},
            )
            payload = json.loads((out / "qc_report" / "qc_report.json").read_text(encoding="utf-8"))
            self.assertEqual(payload["overall_status"], "WARN")
            self.assertEqual(payload["replica_verdicts"]["sys1"], "PASS")
            self.assertEqual(payload["replica_verdicts"]["sys2"], "WARN")

    def test_qc_report_incremental_merge_overwrite_and_report_only(self) -> None:
        """Re-running a metric merges with existing analysis/ metrics and overwrites only itself."""
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_MERGE_TEST"
            out = top / "analysis"
            out.mkdir(parents=True)

            def _write_disk_metric(
                folder: str,
                meta_name: str,
                metric_key: str,
                checks: list[QCCheck],
                plots: list[str],
                burn_in_ns: float = 300.0,
                system_specific: str | None = None,
            ) -> list[Path]:
                mdir = out / folder
                mdir.mkdir(parents=True, exist_ok=True)
                meta = {
                    "metric": metric_key,
                    "system_name": "8V8S_MERGE_TEST",
                    "generated_at": "2026-12-26T15:00:00+00:00",
                    "time_unit": "ns",
                    "length_unit": "A",
                    "burn_in_ns": burn_in_ns,
                    "replicas": [{"name": "sys1"}, {"name": "sys2"}],
                    "qc_checks": [c.to_dict() for c in checks],
                }
                if system_specific:
                    meta["system_specific"] = system_specific
                (mdir / meta_name).write_text(json.dumps(meta, indent=2), encoding="utf-8")
                plot_paths: list[Path] = []
                for pname in plots:
                    p = mdir / pname
                    p.write_text("dummy", encoding="utf-8")
                    plot_paths.append(p)
                return plot_paths

            # Simulate prior universal run (edr_audit + rmsd) already saved in analysis/
            _write_disk_metric(
                "edr_audit",
                "edr_metadata.json",
                "edr_audit",
                [
                    QCCheck("edr_audit", "log_fatal_errors", "sys1", "PASS", "0", "0"),
                    QCCheck("edr_audit", "log_fatal_errors", "sys2", "PASS", "0", "0"),
                ],
                ["edr_prod_multipanel.jpg", "edr_prod_interactive.html"],
            )
            _write_disk_metric(
                "rmsd",
                "rmsd_metadata.json",
                "rmsd",
                [
                    QCCheck("rmsd", "rmsd_stability", "sys1", "PASS", "1.5 Å", "<= 3.0 Å"),
                    QCCheck("rmsd", "rmsd_stability", "sys2", "WARN", "3.4 Å", "<= 3.0 Å"),
                ],
                ["rmsd_multipanel.jpg", "rmsd_interactive.html"],
            )
            # Seed a prior trajectory check in qc_report.json
            (out / "qc_report").mkdir(parents=True, exist_ok=True)
            (out / "qc_report" / "qc_report.json").write_text(
                json.dumps(
                    {
                        "checks": [
                            QCCheck(
                                "trajectory",
                                "trajectory_time_axis",
                                "sys1",
                                "PASS",
                                "monotonic [0, 500] ns",
                                "strictly increasing ts.time",
                            ).to_dict()
                        ]
                    }
                ),
                encoding="utf-8",
            )

            # 1. Run ONLY aqp4_pore: report must keep edr_audit, rmsd, and trajectory checks + add aqp4_pore
            aqp_checks = [
                QCCheck("aqp4_pore", "aqp4_arR_radius", "sys1", "PASS", "0.86 Å", "0.70–1.85 Å"),
                QCCheck("aqp4_pore", "aqp4_arR_radius", "sys2", "PASS", "0.83 Å", "0.70–1.85 Å"),
            ]
            aqp_plots = _write_disk_metric(
                "aqp4_pore",
                "aqp4_pore_metadata.json",
                "aqp4_pore",
                aqp_checks,
                ["aqp4_pore_profile_multipanel.jpg", "aqp4_pore_profile_interactive.html"],
                system_specific="AQP4",
            )
            cfg = AnalysisConfig(
                root_dir=top, output_dir=out, system_name="8V8S_MERGE_TEST", burn_in_ns=300.0
            )
            ctx1 = ReplicaContext(replica=ReplicaInput(name="sys1", directory=top / "sys1"))
            ctx2 = ReplicaContext(replica=ReplicaInput(name="sys2", directory=top / "sys2"))
            aqp_res = MetricResult(
                metric_name="aqp4_pore",
                per_replica={},
                average=None,
                summary=None,
                metadata={
                    "metric": "aqp4_pore",
                    "burn_in_ns": 300.0,
                    "generated_at": "2026-12-28T03:38:00+00:00",
                    "system_specific": "AQP4",
                },
                qc_checks=aqp_checks,
            )
            overall, checks, _ = generate_qc_report(
                config=cfg,
                contexts=[ctx1, ctx2],
                metric_results={"aqp4_pore": aqp_res},
                metric_files={"aqp4_pore": aqp_plots},
            )
            self.assertEqual(overall, "WARN")  # inherited from rmsd sys2 WARN
            payload = json.loads((out / "qc_report" / "qc_report.json").read_text(encoding="utf-8"))
            self.assertEqual(payload["metrics_included"], ["edr_audit", "rmsd", "aqp4_pore"])
            self.assertEqual(payload["metrics_updated_this_run"], ["aqp4_pore"])
            self.assertIn("trajectory", payload["metric_verdicts"])
            self.assertEqual(payload["metric_verdicts"]["edr_audit"], "PASS")
            self.assertEqual(payload["metric_verdicts"]["rmsd"], "WARN")
            self.assertEqual(payload["metric_verdicts"]["aqp4_pore"], "PASS")
            html_text = (out / "qc_report" / "qc_report.html").read_text(encoding="utf-8")
            self.assertIn("edr_prod_interactive.html", html_text)
            self.assertIn("rmsd_interactive.html", html_text)
            self.assertIn("aqp4_pore_profile_interactive.html", html_text)
            self.assertIn("AQP4-specific", html_text)
            self.assertIn("Universal QC Metrics", html_text)
            self.assertIn("System-Specific Metrics", html_text)

            # 2. Recalculate rmsd (now PASS): old rmsd checks must be replaced, not duplicated
            rmsd_new_checks = [
                QCCheck("rmsd", "rmsd_stability", "sys1", "PASS", "1.4 Å", "<= 3.0 Å"),
                QCCheck("rmsd", "rmsd_stability", "sys2", "PASS", "1.9 Å", "<= 3.0 Å"),
            ]
            rmsd_plots = _write_disk_metric(
                "rmsd",
                "rmsd_metadata.json",
                "rmsd",
                rmsd_new_checks,
                ["rmsd_multipanel.jpg", "rmsd_interactive.html"],
            )
            rmsd_res = MetricResult(
                metric_name="rmsd",
                per_replica={},
                average=None,
                summary=None,
                metadata={"metric": "rmsd", "burn_in_ns": 300.0},
                qc_checks=rmsd_new_checks,
            )
            overall2, checks2, _ = generate_qc_report(
                config=cfg,
                contexts=[ctx1, ctx2],
                metric_results={"rmsd": rmsd_res},
                metric_files={"rmsd": rmsd_plots},
            )
            self.assertEqual(overall2, "PASS")
            rmsd_checks_in_report = [c for c in checks2 if c.metric == "rmsd"]
            self.assertEqual(len(rmsd_checks_in_report), 2)
            self.assertEqual(
                {c.metric for c in checks2},
                {"trajectory", "edr_audit", "rmsd", "aqp4_pore"},
            )

            # 3. Delete edr_audit folder and run --report-only via CLI/pipeline (no sys* dirs needed!)
            shutil.rmtree(out / "edr_audit")
            cfg_ro, _ = run_analysis.parse_config(["--outdir", str(out), "--report-only"])
            self.assertTrue(cfg_ro.report_only)
            ro_outputs = run_analysis.run_pipeline(cfg_ro)
            self.assertIn("qc_report", ro_outputs)
            payload_ro = json.loads((out / "qc_report" / "qc_report.json").read_text(encoding="utf-8"))
            self.assertEqual(payload_ro["metrics_included"], ["rmsd", "aqp4_pore"])
            self.assertEqual(payload_ro["replica_verdicts"], {"sys1": "PASS", "sys2": "PASS"})
            md_ro = (out / "qc_report" / "qc_report.md").read_text(encoding="utf-8")
            self.assertIn("300 ns", md_ro)
            self.assertNotIn("edr_audit", md_ro)

            # 4. --fresh-report ignores other metric folders on disk
            cfg_fresh, _ = run_analysis.parse_config(
                ["--root", str(top), "--metrics", "aqp4_pore", "--fresh-report"]
            )
            self.assertTrue(cfg_fresh.fresh_report)
            _, checks_fresh, _ = generate_qc_report(
                config=cfg_fresh,
                contexts=[ctx1, ctx2],
                metric_results={"aqp4_pore": aqp_res},
                metric_files={"aqp4_pore": aqp_plots},
            )
            self.assertEqual({c.metric for c in checks_fresh}, {"aqp4_pore"})


class TestChainLabelingAndDetection(unittest.TestCase):
    def test_clean_segment_labels_charmm_gui_unique(self) -> None:
        raw = ["seg_0_PROA", "seg_1_PROB", "seg_2_PROC", "seg_3_PROD"]
        self.assertEqual(clean_segment_labels(raw), ["PROA", "PROB", "PROC", "PROD"])

    def test_clean_segment_labels_duplicate_moltypes(self) -> None:
        raw = ["seg_0_PROA", "seg_1_PROA", "seg_2_PROA", "seg_3_PROA"]
        self.assertEqual(clean_segment_labels(raw), ["PROA_1", "PROA_2", "PROA_3", "PROA_4"])

    def test_clean_segment_labels_gromacs_pdb2gmx(self) -> None:
        raw = ["seg_0_Protein_chain_A", "seg_1_Protein_chain_B"]
        self.assertEqual(clean_segment_labels(raw), ["Chain A", "Chain B"])

    def test_split_residues_by_resid_reset(self) -> None:
        fake_residues = [
            SimpleNamespace(resid=r)
            for r in [32, 33, 34, 32, 33, 34, 32, 33, 34, 32, 33, 34]
        ]
        groups = split_residues_into_chains(fake_residues)
        self.assertEqual(len(groups), 4)
        self.assertEqual([len(g) for g in groups], [3, 3, 3, 3])

    def test_detect_protein_chains_via_mock_segments(self) -> None:
        class MockAtomGroup:
            def __init__(self, indices, segs=None, chain_ids=None):
                self._indices = list(indices)
                self.segments = segs or []
                self.chainIDs = chain_ids if chain_ids is not None else [""] * len(self._indices)

            def __len__(self):
                return len(self._indices)

            def intersection(self, other):
                inter = sorted(set(self._indices).intersection(other._indices))
                return MockAtomGroup(inter)

        seg_a = SimpleNamespace(segid="seg_0_PROA", atoms=MockAtomGroup([0, 1, 2]))
        seg_b = SimpleNamespace(segid="seg_1_PROB", atoms=MockAtomGroup([3, 4, 5]))
        protein = MockAtomGroup([0, 1, 2, 3, 4, 5], segs=[seg_a, seg_b])
        universe = SimpleNamespace(select_atoms=lambda sel: protein, atoms=protein)

        chains, method = detect_protein_chains(universe)
        self.assertEqual(method, "segments")
        self.assertEqual(list(chains.keys()), ["PROA", "PROB"])
        self.assertEqual(len(chains["PROA"]), 3)
        self.assertEqual(len(chains["PROB"]), 3)


class TestLayoutAndStyle(unittest.TestCase):
    def test_layout_zero_empty_cells_for_1_to_9_replicas(self) -> None:
        for n in range(1, 10):
            reps = [f"sys{i}" for i in range(1, n + 1)]
            layout = compute_multipanel_layout(reps, average_title="Average")
            total_cells = layout.nrows * layout.ncols
            covered = sum(p.colspan for p in layout.panels)
            self.assertEqual(covered, total_cells, f"Empty cell detected for n={n}")
            self.assertEqual(len(layout.panels), n + 1)
            self.assertEqual(layout.panels[-1].kind, "average")
            specs = layout.plotly_specs()
            non_none = sum(1 for row in specs for cell in row if cell is not None)
            self.assertEqual(non_none, len(layout.subplot_titles()))

    def test_layout_4_replicas_spans_average_across_bottom_row(self) -> None:
        layout = compute_multipanel_layout(["sys1", "sys2", "sys3", "sys4"])
        self.assertEqual((layout.nrows, layout.ncols), (3, 2))
        avg = layout.panels[-1]
        self.assertEqual((avg.row, avg.col, avg.colspan), (2, 0, 2))

    def test_style_helpers(self) -> None:
        self.assertEqual(hex_to_rgba("#0072B2", 0.2), "rgba(0, 114, 178, 0.200)")
        styles = get_series_styles(["Whole protein", "PROA", "PROB"])
        self.assertTrue(styles["Whole protein"].is_primary)
        self.assertNotEqual(styles["PROA"].color, styles["PROB"].color)
        self.assertEqual(stride_indices(10, 3), [0, 3, 6, 9])
        self.assertEqual(stride_indices(11, 3), [0, 3, 6, 9, 10])
        self.assertEqual(detect_replica_count_drops([0, 1, 2, 3, 4], [4, 4, 3, 3, 2]), [(2.0, 3), (4.0, 2)])


class TestCLIAndExtensibility(unittest.TestCase):
    def test_cli_parses_defaults_and_tier1_options(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_TEST"
            (top / "sys1").mkdir(parents=True)
            config, _ = run_analysis.parse_config(
                [
                    "--root",
                    str(top),
                    "--burn-in-ns",
                    "50",
                    "--target-temp",
                    "310",
                    "--rmsd-selection",
                    "protein and name CA",
                    "--rmsd-fit-mode",
                    "whole",
                    "--error-band",
                    "sem",
                    "--step",
                    "2",
                ]
            )
            self.assertEqual(config.system_name, "8V8S_TEST")
            self.assertEqual(config.output_dir, (top / "analysis").resolve())
            for expected_metric in (
                "edr_audit",
                "rmsd",
                "rmsf",
                "pbc_mindist",
                "membrane_qc",
                "dssp",
                "density_z",
                "order_params",
                "lipid_equil",
                "oligomer_geom",
            ):
                self.assertIn(expected_metric, config.metrics)

            cfg_t1, _ = run_analysis.parse_config(["--root", str(top), "--metrics", "tier1"])
            self.assertEqual(
                set(cfg_t1.metrics),
                {"edr_audit", "rmsd", "rmsf", "pbc_mindist", "membrane_qc", "dssp"},
            )
            cfg_t2, _ = run_analysis.parse_config(["--root", str(top), "--metrics", "tier2"])
            self.assertEqual(
                set(cfg_t2.metrics),
                {"density_z", "order_params", "lipid_equil", "oligomer_geom"},
            )
            self.assertAlmostEqual(config.burn_in_ns, 50.0)
            self.assertAlmostEqual(config.metric_options["target_temp"], 310.0)
            self.assertEqual(config.metric_options["rmsd_selection"], "protein and name CA")
            self.assertEqual(config.metric_options["rmsd_fit_mode"], "whole")
            self.assertEqual(config.error_band, "sem")
            self.assertEqual(config.step, 2)

    def test_metric_registry_supports_custom_metric(self) -> None:
        class DummyMetric(BaseMetric):
            name = "_test_dummy_metric"
            description = "Dummy metric for registry verification"

            def compute_replica(self, ctx):
                return None

            def aggregate(self, per_replica):
                return None, None

            def save_data(self, result, metric_dir):
                return []

            def plot(self, result, metric_dir):
                return []

        register_metric(DummyMetric)
        self.assertIn("_test_dummy_metric", list_metrics())
        self.assertIs(get_metric_class("_test_dummy_metric"), DummyMetric)

    def test_system_specific_aqp4_metric_scoping_and_presets(self) -> None:
        cls = get_metric_class("aqp4_pore")
        self.assertEqual(cls.system_specific, "AQP4")
        self.assertIn("aqp4_pore", list_metrics(include_system_specific=True))
        self.assertNotIn("aqp4_pore", list_universal_metrics())
        self.assertEqual(list_metrics_by_system("aqp4"), ["aqp4_pore"])
        self.assertIn("aqp4", list_system_presets())

        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "KIR41_TEST"
            (top / "sys1").mkdir(parents=True)
            cfg_all, _ = run_analysis.parse_config(["--root", str(top), "--metrics", "all"])
            self.assertNotIn("aqp4_pore", cfg_all.metrics)

            cfg_aqp4, _ = run_analysis.parse_config(["--root", str(top), "--metrics", "aqp4"])
            self.assertEqual(cfg_aqp4.metrics, ["aqp4_pore"])

            cfg_combo, _ = run_analysis.parse_config(["--root", str(top), "--metrics", "tier1", "aqp4"])
            self.assertIn("rmsd", cfg_combo.metrics)
            self.assertIn("aqp4_pore", cfg_combo.metrics)


def _build_ideal_alpha_helix_backbone(n_res: int, center_xy: tuple[float, float], z_start: float):
    """Construct realistic right-handed α-helix backbone `(N, CA, C, O)` coordinates in Å.

    Uses standard α-helix parameters (rise 1.5 Å/res, 100°/res, radius 2.3 Å) with
    carbonyl C=O vectors aligned along +Z so Kabsch–Sander `i -> i+4` H-bonds form cleanly.
    """
    import numpy as np

    cx, cy = center_xy
    coords = np.zeros((n_res, 4, 3), dtype=np.float64)  # [res, (N, CA, C, O), xyz]
    r_ca = 2.30
    rise = 1.50
    dtheta = math.radians(100.0)

    for k in range(n_res):
        th_n = k * dtheta - math.radians(28.0)
        th_ca = k * dtheta
        th_c = k * dtheta + math.radians(32.0)

        z_n = z_start + k * rise - 0.50
        z_ca = z_start + k * rise
        z_c = z_start + k * rise + 0.55

        p_n = np.array([cx + 1.55 * math.cos(th_n), cy + 1.55 * math.sin(th_n), z_n])
        p_ca = np.array([cx + r_ca * math.cos(th_ca), cy + r_ca * math.sin(th_ca), z_ca])
        p_c = np.array([cx + 1.65 * math.cos(th_c), cy + 1.65 * math.sin(th_c), z_c])
        # C=O points primarily along +Z (toward N(k+4)), slight radial tilt
        o_dir = np.array([0.15 * math.cos(th_c), 0.15 * math.sin(th_c), 1.0])
        o_dir /= np.linalg.norm(o_dir)
        p_o = p_c + 1.23 * o_dir

        coords[k, 0] = p_n
        coords[k, 1] = p_ca
        coords[k, 2] = p_c
        coords[k, 3] = p_o

    return coords.reshape(-1, 3)


@unittest.skipUnless(
    all(_has_module(m) for m in ("MDAnalysis", "scipy", "numpy", "pandas", "matplotlib", "plotly")),
    "Integration test requires MDAnalysis, scipy, numpy, pandas, matplotlib, and plotly",
)
class TestEndToEndIntegration(unittest.TestCase):
    """Full end-to-end Tier 1 QC integration tests on synthetic membrane-protein systems."""

    def test_scientific_math_primitives(self) -> None:
        import numpy as np
        from md_analysis.io import circular_bilayer_midplane_z
        from md_analysis.metrics.dssp import assign_dssp_3state
        from md_analysis.metrics.membrane_qc import _kabsch_tilt_angle_deg
        from md_analysis.metrics.pbc_mindist import compute_periodic_image_distances

        # 1. PBC-wrapped bilayer thickness recovery across z = 0 / L_z boundary
        # Upper leaflet at z = 19 Å, lower leaflet at z = 81 Å (=-19 Å mod 100) -> D_PP = 38 Å
        hg_z = np.concatenate([np.full(16, 19.0), np.full(16, 81.0)])
        z_mid, dz = circular_bilayer_midplane_z(hg_z, box_z=100.0)
        d_pp = float(np.mean(dz[dz >= 0]) - np.mean(dz[dz < 0]))
        self.assertAlmostEqual(d_pp, 38.0, places=5)
        self.assertTrue(z_mid < 1e-4 or abs(z_mid - 100.0) < 1e-4)

        # 2. Exact rigid-body Kabsch tilt angle recovery (20° rotation around X-axis)
        rng = np.random.default_rng(7)
        ref = rng.normal(0.0, 10.0, size=(30, 3))
        theta = math.radians(20.0)
        rot_x = np.array(
            [[1.0, 0.0, 0.0], [0.0, math.cos(theta), -math.sin(theta)], [0.0, math.sin(theta), math.cos(theta)]]
        )
        mob = ref @ rot_x.T + np.array([5.0, -3.0, 2.0])
        self.assertAlmostEqual(_kabsch_tilt_angle_deg(ref, mob), 20.0, places=3)

        # 3. Exact periodic image distance in orthorhombic box
        # Diagonal atoms at [40,50,30] & [60,50,50] in 100x100x80 box:
        # (+100,0,0) shift -> sqrt(80^2 + 20^2); (0,0,+80) shift -> sqrt(20^2 + 60^2)
        pts = np.array([[40.0, 50.0, 30.0], [60.0, 50.0, 50.0]])
        d_all, d_xy, d_z = compute_periodic_image_distances(pts, [100.0, 100.0, 80.0, 90.0, 90.0, 90.0])
        self.assertAlmostEqual(d_xy, math.hypot(80.0, 20.0), places=4)
        self.assertAlmostEqual(d_z, math.hypot(20.0, 60.0), places=4)
        self.assertAlmostEqual(d_all, math.hypot(20.0, 60.0), places=4)

        # Collinear atoms along X at same Z -> exact 80.0 Å in XY and 80.0 Å in Z
        pts_col = np.array([[40.0, 50.0, 40.0], [60.0, 50.0, 40.0]])
        d_all2, d_xy2, d_z2 = compute_periodic_image_distances(pts_col, [100.0, 100.0, 80.0, 90.0, 90.0, 90.0])
        self.assertAlmostEqual(d_xy2, 80.0, places=4)
        self.assertAlmostEqual(d_z2, 80.0, places=4)
        self.assertAlmostEqual(d_all2, 80.0, places=4)

        # 4. DSSP detects α-helix on ideal helical backbone
        helix = _build_ideal_alpha_helix_backbone(16, (0.0, 0.0), 0.0).reshape(16, 4, 3)
        ss = assign_dssp_3state(
            helix[:, 0], helix[:, 1], helix[:, 2], helix[:, 3],
            chain_ids=np.zeros(16, dtype=int),
            is_proline=np.zeros(16, dtype=bool),
        )
        helix_frac = float(np.mean(ss == "H"))
        self.assertGreater(helix_frac, 0.5, f"Expected >50% helix on ideal helix, got {ss}")

    def test_full_tier1_pipeline_synthetic_membrane_tetramer(self) -> None:
        import MDAnalysis as mda
        import numpy as np

        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_POPC100"
            rng = np.random.default_rng(42)

            # 4-chain α-helical tetramer (18 res/chain: TM core + extramembrane ends) + 32 POPC P + 8 CHL1
            n_chains = 4
            n_res_per_chain = 18
            atom_names_res = ["N", "CA", "C", "O"]
            n_prot_atoms = n_chains * n_res_per_chain * len(atom_names_res)
            n_popc = 32
            n_chol = 8
            n_atoms = n_prot_atoms + n_popc + n_chol

            # Protein coordinates centered around (55, 55, 50) in a 110 x 110 x 100 Å box
            chain_centers = [(47.0, 47.0), (63.0, 47.0), (47.0, 63.0), (63.0, 63.0)]
            prot_coords = np.vstack(
                [
                    _build_ideal_alpha_helix_backbone(n_res_per_chain, xy, z_start=36.5)
                    for xy in chain_centers
                ]
            ).astype(np.float32)

            # Upper/lower POPC phosphorus atoms at z = 69 Å (+19) and z = 31 Å (-19) -> D_PP = 38 Å
            grid_xy = np.linspace(12.0, 98.0, 4)
            popc_coords = []
            for z_leaf in (69.0, 31.0):
                for gx in grid_xy:
                    for gy in grid_xy:
                        popc_coords.append([gx, gy, z_leaf])
            popc_coords_arr = np.asarray(popc_coords, dtype=np.float32)
            chol_coords_arr = np.column_stack(
                [
                    np.linspace(15.0, 95.0, n_chol),
                    np.full(n_chol, 25.0),
                    np.array([65.0, 35.0] * (n_chol // 2)),
                ]
            ).astype(np.float32)
            base_coords = np.vstack([prot_coords, popc_coords_arr, chol_coords_arr])

            n_prot_res = n_chains * n_res_per_chain
            total_res = n_prot_res + n_popc + n_chol
            atom_resindex = np.concatenate(
                [
                    np.repeat(np.arange(n_prot_res), 4),
                    np.arange(n_prot_res, total_res),
                ]
            )
            residue_segindex = np.concatenate(
                [
                    np.repeat(np.arange(n_chains), n_res_per_chain),
                    np.full(n_popc + n_chol, n_chains),
                ]
            )

            for rep_i, n_frames in enumerate([12, 12, 10], start=1):
                rep_dir = top / f"sys{rep_i}"
                rep_dir.mkdir(parents=True)

                # Write realistic minimization + equilibration + production logs
                (rep_dir / "step6.0_minimization.log").write_text(
                    "Steepest Descents converged to Fmax < 1000 in 350 steps\n"
                    "Potential Energy  = -1.50000e+06\n"
                    "Maximum force     =  4.80000e+02 on atom 120\n",
                    encoding="utf-8",
                )
                (rep_dir / "step6.1_equilibration.log").write_text(
                    "   dt = 0.001\n"
                    "           Step           Time\n"
                    "              0        0.00000\n"
                    "   Energies (kJ/mol)\n"
                    "      Potential    Kinetic En.   Total Energy    Temperature Pressure (bar)\n"
                    "   -1.42000e+06    2.80000e+05   -1.14000e+06    3.09500e+02    5.00000e+00\n"
                    "           Step           Time\n"
                    "         125000      125.00000\n"
                    "   Energies (kJ/mol)\n"
                    "      Potential    Kinetic En.   Total Energy    Temperature Pressure (bar)\n"
                    "   -1.42500e+06    2.80200e+05   -1.14480e+06    3.10200e+02    1.20000e+00\n"
                    "Finished mdrun on rank 0\n",
                    encoding="utf-8",
                )
                (rep_dir / "step7_production.log").write_text(
                    "   dt = 0.002\n"
                    "           Step           Time\n"
                    "              0        0.00000\n"
                    "   Energies (kJ/mol)\n"
                    "      Potential    Kinetic En.   Total Energy    Temperature Pressure (bar)\n"
                    "   -1.43000e+06    2.80100e+05   -1.14990e+06    3.10000e+02    1.10000e+00\n"
                    "           Step           Time\n"
                    "         500000     1000.00000\n"
                    "   Energies (kJ/mol)\n"
                    "      Potential    Kinetic En.   Total Energy    Temperature Pressure (bar)\n"
                    "   -1.43050e+06    2.80000e+05   -1.15050e+06    3.10100e+02    0.80000e+00\n"
                    "Performance: 95.2 0.252\n"
                    "Finished mdrun on rank 0\n",
                    encoding="utf-8",
                )

                u = mda.Universe.empty(
                    n_atoms,
                    n_residues=total_res,
                    n_segments=n_chains + 1,
                    atom_resindex=atom_resindex,
                    residue_segindex=residue_segindex,
                    trajectory=True,
                )
                u.add_TopologyAttr(
                    "name",
                    atom_names_res * n_prot_res + ["P"] * n_popc + ["O3"] * n_chol,
                )
                u.add_TopologyAttr(
                    "resname",
                    ["ALA"] * n_prot_res + ["POPC"] * n_popc + ["CHL1"] * n_chol,
                )
                u.add_TopologyAttr(
                    "resid",
                    list(range(32, 32 + n_res_per_chain)) * n_chains
                    + list(range(1, n_popc + n_chol + 1)),
                )
                u.add_TopologyAttr("segid", ["PROA", "PROB", "PROC", "PROD", "MEMB"])
                u.dimensions = np.array([110.0, 110.0, 100.0, 90.0, 90.0, 90.0], dtype=np.float32)
                u.atoms.positions = base_coords.copy()

                # Also create dummy step7 xtc to test auto-selection of *_center_sysN.*
                (rep_dir / "step7_production.xtc").write_text("dummy")
                (rep_dir / f"8V8S_POPC100_concat_sys{rep_i}.xtc").write_text("dummy")

                gro_path = rep_dir / f"8V8S_POPC100_center_sys{rep_i}.gro"
                xtc_path = rep_dir / f"8V8S_POPC100_center_sys{rep_i}.xtc"
                u.atoms.write(str(gro_path))

                with mda.Writer(str(xtc_path), n_atoms) as writer:
                    for f in range(n_frames):
                        noise = rng.normal(0.0, 0.12, size=base_coords.shape).astype(np.float32)
                        u.atoms.positions = base_coords + noise
                        u.trajectory.ts.time = f * 100.0  # 0.1 ns/frame
                        writer.write(u.atoms)

            # Run ALL 6 Tier 1 metrics + automatic QC dashboard
            config = AnalysisConfig(
                root_dir=top,
                output_dir=top / "analysis",
                system_name="8V8S_POPC100",
                metrics=["edr_audit", "rmsd", "rmsf", "pbc_mindist", "membrane_qc", "dssp"],
                burn_in_ns=0.2,
                metric_options={"target_temp": 310.0},
            )
            outputs = run_analysis.run_pipeline(config)

            for key in ("edr_audit", "rmsd", "rmsf", "pbc_mindist", "membrane_qc", "dssp", "qc_report"):
                self.assertIn(key, outputs)
                self.assertGreater(len(outputs[key]), 0)

            rmsd_names = {p.name for p in outputs["rmsd"]}
            self.assertIn("rmsd_multipanel.jpg", rmsd_names)
            self.assertIn("rmsd_interactive.html", rmsd_names)
            self.assertIn("rmsd_regions_multipanel.jpg", rmsd_names)
            self.assertIn("rmsd_pairwise_heatmap.jpg", rmsd_names)

            qc_json = json.loads((top / "analysis" / "qc_report" / "qc_report.json").read_text(encoding="utf-8"))
            self.assertEqual(qc_json["overall_status"], "PASS")
            self.assertGreater(qc_json["counts"]["PASS"], 15)
            self.assertEqual(qc_json["counts"]["FAIL"], 0)
            self.assertTrue((top / "analysis" / "qc_report" / "qc_report.html").stat().st_size > 2000)

    def test_edr_audit_only_and_fail_detection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_EQUIL_CHECK"
            d = top / "sys1"
            d.mkdir(parents=True)
            (d / "step6.0_minimization.log").write_text(
                "Steepest Descents converged\nMaximum force = 2500.0 on atom 99\n",
                encoding="utf-8",
            )
            (d / "step7_production.log").write_text(
                "Step 10, time 0.02 (ps) LINCS WARNING\n"
                "           Step           Time\n"
                "              0        0.00000\n"
                "   Energies (kJ/mol)\n"
                "      Potential    Temperature\n"
                "   -1.00000e+06    3.10000e+02\n"
                "           Step           Time\n"
                "           1000        2.00000\n"
                "   Energies (kJ/mol)\n"
                "      Potential    Temperature\n"
                "   -1.00100e+06    3.16000e+02\n"
                "Finished mdrun on rank 0\n",
                encoding="utf-8",
            )
            cfg = AnalysisConfig(
                root_dir=top,
                output_dir=top / "analysis",
                system_name="8V8S_EQUIL_CHECK",
                metrics=["edr_audit"],
                skip_plots=True,
                metric_options={"target_temp": 310.0},
            )
            outputs = run_analysis.run_pipeline(cfg)
            self.assertIn("edr_audit", outputs)
            self.assertIn("qc_report", outputs)
            qc_json = json.loads((top / "analysis" / "qc_report" / "qc_report.json").read_text(encoding="utf-8"))
            self.assertEqual(qc_json["overall_status"], "FAIL")
            failed_checks = {c["check"] for c in qc_json["checks"] if c["status"] == "FAIL"}
            self.assertIn("minimization_fmax", failed_checks)
            self.assertIn("log_lincs_warnings", failed_checks)

    def test_pbc_fail_detection_small_box_and_chain_jump(self) -> None:
        import MDAnalysis as mda
        import numpy as np

        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_BAD_PBC"
            d = top / "sys1"
            d.mkdir(parents=True)

            # 2 chains x 4 residues x 1 CA atom each
            u = mda.Universe.empty(
                8,
                n_residues=8,
                n_segments=2,
                atom_resindex=np.arange(8),
                residue_segindex=np.array([0, 0, 0, 0, 1, 1, 1, 1]),
                trajectory=True,
            )
            u.add_TopologyAttr("name", ["CA"] * 8)
            u.add_TopologyAttr("resname", ["ALA"] * 8)
            u.add_TopologyAttr("resid", [1, 2, 3, 4, 1, 2, 3, 4])
            u.add_TopologyAttr("segid", ["PROA", "PROB"])
            # Tight box (40 Å) with protein spanning 32 Å -> periodic image distance = 8 Å < 12 Å FAIL!
            u.dimensions = np.array([40.0, 40.0, 40.0, 90.0, 90.0, 90.0], dtype=np.float32)
            base = np.array(
                [
                    [4.0, 20.0, 20.0],
                    [10.0, 20.0, 20.0],
                    [16.0, 20.0, 20.0],
                    [20.0, 20.0, 20.0],
                    [24.0, 20.0, 20.0],
                    [28.0, 20.0, 20.0],
                    [32.0, 20.0, 20.0],
                    [36.0, 20.0, 20.0],
                ],
                dtype=np.float32,
            )
            u.atoms.positions = base.copy()
            u.atoms.write(str(d / "8V8S_BAD_center_sys1.gro"))

            with mda.Writer(str(d / "8V8S_BAD_center_sys1.xtc"), 8) as writer:
                for f in range(4):
                    pos = base.copy()
                    if f >= 2:
                        # Simulate broken PBC jump of Chain B by +30 Å
                        pos[4:, 0] += 30.0
                    u.atoms.positions = pos
                    u.trajectory.ts.time = f * 100.0
                    writer.write(u.atoms)

            cfg = AnalysisConfig(
                root_dir=top,
                output_dir=top / "analysis",
                system_name="8V8S_BAD_PBC",
                metrics=["pbc_mindist"],
                skip_plots=True,
            )
            run_analysis.run_pipeline(cfg)
            qc_json = json.loads((top / "analysis" / "qc_report" / "qc_report.json").read_text(encoding="utf-8"))
            self.assertEqual(qc_json["overall_status"], "FAIL")
            failed_checks = {c["check"] for c in qc_json["checks"] if c["status"] == "FAIL"}
            self.assertIn("pbc_image_distance", failed_checks)
            self.assertIn("pbc_oligomer_integrity", failed_checks)

    def test_tier2_math_primitives(self) -> None:
        import numpy as np
        from md_analysis.metrics.lipid_equil import count_hysteresis_flip_flops
        from md_analysis.metrics.oligomer_geom import compute_anisotropic_rg
        from md_analysis.metrics.order_params import compute_bond_order_parameter

        # 1. Exact |S_CD| bond order parameter limits
        self.assertAlmostEqual(compute_bond_order_parameter(np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])), -0.5, places=6)
        self.assertAlmostEqual(compute_bond_order_parameter(np.array([[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]])), 1.0, places=6)
        # Magic angle: cos^2(theta) = 1/3 -> z = 1/sqrt(3), xy = sqrt(2/3) -> S = 0
        magic = np.array([[math.sqrt(2.0 / 3.0), 0.0, math.sqrt(1.0 / 3.0)]])
        self.assertAlmostEqual(compute_bond_order_parameter(magic), 0.0, places=6)

        # 2. Hysteresis flip-flop filter: col 0 jitters inside ±5 Å (0 flips), col 1 crosses twice (2 flips)
        dz_hist = np.array(
            [
                [12.0, 12.0],
                [3.0, 2.0],
                [-3.0, -10.0],  # col 1 flips upper->lower (#1)
                [4.0, -2.0],
                [-4.0, 11.0],   # col 1 flips lower->upper (#2)
                [10.0, 10.0],
            ],
            dtype=np.float64,
        )
        cum, total = count_hysteresis_flip_flops(dz_hist, buffer_angstrom=5.0)
        self.assertEqual(total, 2)
        self.assertEqual(cum.tolist(), [0, 0, 1, 1, 2, 2])

        # 3. Anisotropic Rg exact Pythagorean decomposition on symmetric 8-corner prism (±3, ±4, ±5)
        corners = np.array(
            [[sx * 3.0, sy * 4.0, sz * 5.0] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)],
            dtype=np.float64,
        )
        rg_tot, rg_xy, rg_z = compute_anisotropic_rg(corners, np.ones(8))
        self.assertAlmostEqual(rg_xy, 5.0, places=6)  # sqrt(3^2 + 4^2)
        self.assertAlmostEqual(rg_z, 5.0, places=6)
        self.assertAlmostEqual(rg_tot, math.sqrt(50.0), places=6)
        self.assertAlmostEqual(rg_tot**2, rg_xy**2 + rg_z**2, places=6)

    def test_tier2_pipeline_multicomponent_membrane_tetramer(self) -> None:
        import MDAnalysis as mda
        import numpy as np

        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_POPC80CHOL20"
            rng = np.random.default_rng(123)

            # 4-chain tetramer (8 res/chain x 4 backbone atoms = 128 atoms)
            n_chains = 4
            n_res_per_chain = 8
            prot_atom_names = ["N", "CA", "C", "O"]
            n_prot_res = n_chains * n_res_per_chain
            chain_centers = [(48.0, 48.0), (62.0, 48.0), (48.0, 62.0), (62.0, 62.0)]
            prot_coords = np.vstack(
                [_build_ideal_alpha_helix_backbone(n_res_per_chain, xy, z_start=44.0) for xy in chain_centers]
            ).astype(np.float32)

            # 16 POPC molecules (8 upper @ z=69, 8 lower @ z=31), each with P + sn-1 (C32..C36 + H) + sn-2 (C22..C26 + H)
            # C-H tilt chosen so |S_CD| ~ 0.25 (fluid phase: cos^2(theta) = 0.167 -> z_component ~ 0.41 * 1.09 Å)
            popc_template_names = ["P"]
            popc_template_offsets = [[0.0, 0.0, 0.0]]
            for chain_prefix, x_off in [("C3", -1.2), ("C2", 1.2)]:
                for idx_c, c_num in enumerate(range(2, 7), start=1):
                    z_step = -2.2 * idx_c  # relative to headgroup (flipped for lower leaflet)
                    popc_template_names.extend([f"{chain_prefix}{c_num}", f"H{chain_prefix[1]}{c_num}A", f"H{chain_prefix[1]}{c_num}B"])
                    popc_template_offsets.append([x_off, 0.0, z_step])
                    # Two C-H bonds at ~66 deg from Z -> S_CD ~ -0.25 -> |S_CD| ~ 0.25
                    popc_template_offsets.append([x_off + 0.99, 0.10, z_step + 0.44])
                    popc_template_offsets.append([x_off - 0.99, -0.10, z_step - 0.44])
            n_atoms_popc = len(popc_template_names)  # 1 + 2 * 5 * 3 = 31 atoms/POPC
            n_popc = 16
            popc_offsets_arr = np.asarray(popc_template_offsets, dtype=np.float32)

            # Place POPC on a ring around protein (some within 5 Å annular shell, some in bulk)
            popc_xy = [
                (44.0, 48.0), (66.0, 48.0), (48.0, 66.0), (62.0, 66.0),  # annular
                (20.0, 20.0), (88.0, 20.0), (20.0, 88.0), (88.0, 88.0),  # bulk
            ]
            popc_coords_list = []
            for leaf_sign, z_p in [(1.0, 69.0), (-1.0, 31.0)]:
                for gx, gy in popc_xy:
                    offs = popc_offsets_arr.copy()
                    offs[:, 2] *= leaf_sign
                    popc_coords_list.append(offs + np.array([gx, gy, z_p], dtype=np.float32))
            popc_coords = np.vstack(popc_coords_list)

            # 6 CHL1 sterols (2 atoms each: O3 + C3; 3 upper, 3 lower, 2 near protein annular shell)
            n_chol = 6
            chol_xy = [(45.0, 55.0), (65.0, 55.0), (25.0, 50.0), (85.0, 50.0), (50.0, 25.0), (50.0, 85.0)]
            chol_z = [66.0, 66.0, 66.0, 34.0, 34.0, 34.0]
            chol_coords_list = []
            for (gx, gy), gz in zip(chol_xy, chol_z):
                dz_c = -1.5 if gz > 50.0 else 1.5
                chol_coords_list.append(np.array([[gx, gy, gz], [gx, gy, gz + dz_c]], dtype=np.float32))
            chol_coords = np.vstack(chol_coords_list)

            # Bulk water slabs at z in [2..20] and [80..98] at ~1000 kg/m^3 density:
            # Box 110x110 = 12100 A^2; 36 A total water slab -> vol = 435600 A^3
            # 1000 kg/m^3 / (18.015 amu * 1660.54) = 0.03343 water/A^3 -> ~14560 waters.
            # Use compact box 60x60x80? No, keep 110x110x100 with a realistic grid of waters in [82..98] & [2..18]
            # Wait: 400 waters/slab in 40x40? Let's scale water count to match ~990 kg/m^3 in a 56x56x90 box!
            # Actually let's check: in 56x56x90 box (3136 A^2), 20 A water slab (z in [5..15] & [75..85]) has
            # vol = 62720 A^3 -> 2097 waters (1 atom per water residue? Use OW+HW1+HW2 or 1-atom TIP3? Let's use 1 OW + 2 HW = 3 atoms, or 700 waters in 20x20? Even cleaner: 40x40x80 box -> 1600 A^2 -> 24 A slab -> 38400 A^3 -> 1280 waters = fast!).
            # Better: keep our 110x110x100 coordinates? No, 1000 kg/m^3 only depends on water count / (area * slab_z)!
            # In a 76x76x90 box (area = 5776 A^2), 18 A total bulk slab (z in [1..10] & [80..89]) needs ~3470 water molecules;
            # let's place 1800 waters uniformly in z in [2..11] and [89..98] for a 54x54x100 box? Wait: keep protein inside [18..36]!
            # Let's check: 4 chains centered at (22,22), (34,22), (22,34), (34,34) in a 60x60x96 box (area = 3600 A^2):
            # Water slab z in [2..18] and [78..94] (total 32 A, vol = 115200 A^3) -> 3850 waters -> 3850 atoms (with OW mass 18.015 or 3 atoms = 11550 atoms, <0.05s in numpy!).
            # Even simpler and faster: use Martini-like or 1-bead/3-atom SOL: 3 atoms/water for 2400 waters in z in [2..12] & [84..94] (20 A slab in 60x60 = 72000 A^3 -> 2400 waters = 997 kg/m^3!).
            box_xy = 60.0
            box_z = 96.0
            chain_centers = [(23.0, 23.0), (37.0, 23.0), (23.0, 37.0), (37.0, 37.0)]
            prot_coords = np.vstack(
                [_build_ideal_alpha_helix_backbone(n_res_per_chain, xy, z_start=42.0) for xy in chain_centers]
            ).astype(np.float32)

            popc_xy = [
                (19.5, 23.0), (40.5, 23.0), (23.0, 40.5), (37.0, 40.5),  # annular (<= 5 A)
                (6.0, 6.0), (54.0, 6.0), (6.0, 54.0), (54.0, 54.0),      # bulk
            ]
            popc_coords_list = []
            for leaf_sign, z_p in [(1.0, 67.0), (-1.0, 29.0)]:  # midplane = 48.0, D_PP = 38.0
                for gx, gy in popc_xy:
                    offs = popc_offsets_arr.copy()
                    offs[:, 2] *= leaf_sign
                    popc_coords_list.append(offs + np.array([gx, gy, z_p], dtype=np.float32))
            popc_coords = np.vstack(popc_coords_list)

            # Place CHL1 (2 right next to protein in annular shell, 4 in bulk)
            chol_xy = [(20.5, 26.0), (39.5, 26.0), (10.0, 30.0), (50.0, 30.0), (30.0, 10.0), (30.0, 50.0)]
            chol_z = [64.0, 64.0, 64.0, 32.0, 32.0, 32.0]
            chol_coords_list = []
            for (gx, gy), gz in zip(chol_xy, chol_z):
                dz_c = -1.5 if gz > 48.0 else 1.5
                chol_coords_list.append(np.array([[gx, gy, gz], [gx, gy, gz + dz_c]], dtype=np.float32))
            chol_coords = np.vstack(chol_coords_list)

            # Bulk waters filling z in [0..24] and [72..96] (48 A total slab x 3600 A^2 = 172800 A^3 -> 5770 waters ~ 998 kg/m^3)
            # + 2 legitimate pore waters right inside the protein center (30, 30, 48) to test protein exclusion!
            n_bulk_w = 5770
            n_pore_w = 2
            n_w = n_bulk_w + n_pore_w
            w_o_list = []
            for z_lo, z_hi in [(0.0, 24.0), (72.0, 96.0)]:
                nw_half = n_bulk_w // 2
                wx = rng.uniform(0.0, box_xy, size=nw_half)
                wy = rng.uniform(0.0, box_xy, size=nw_half)
                wz = rng.uniform(z_lo, z_hi, size=nw_half)
                w_o_list.append(np.column_stack([wx, wy, wz]))
            w_o_list.append(np.array([[30.0, 30.0, 47.0], [30.0, 30.0, 49.0]]))  # pore waters inside protein
            w_o = np.vstack(w_o_list).astype(np.float32)
            # 3-atom SOL (OW, HW1, HW2)
            water_coords = np.empty((n_w * 3, 3), dtype=np.float32)
            water_coords[0::3] = w_o
            water_coords[1::3] = w_o + np.array([0.75, 0.58, 0.0], dtype=np.float32)
            water_coords[2::3] = w_o + np.array([-0.75, 0.58, 0.0], dtype=np.float32)

            # 12 NA + 12 CL ions in bulk water slabs
            n_na, n_cl = 12, 12
            ion_coords = np.vstack(
                [
                    np.column_stack([rng.uniform(5, 55, n_na), rng.uniform(5, 55, n_na), rng.uniform(3, 11, n_na)]),
                    np.column_stack([rng.uniform(5, 55, n_cl), rng.uniform(5, 55, n_cl), rng.uniform(85, 93, n_cl)]),
                ]
            ).astype(np.float32)

            base_coords = np.vstack([prot_coords, popc_coords, chol_coords, water_coords, ion_coords])
            n_atoms_prot = len(prot_coords)
            n_atoms_lip_popc = len(popc_coords)
            n_atoms_chol = len(chol_coords)
            n_atoms_water = len(water_coords)
            n_atoms_total = len(base_coords)

            res_popc_start = n_prot_res
            res_chol_start = res_popc_start + n_popc
            res_w_start = res_chol_start + n_chol
            res_ion_start = res_w_start + n_w
            total_res = res_ion_start + n_na + n_cl

            atom_resindex = np.concatenate(
                [
                    np.repeat(np.arange(n_prot_res), 4),
                    np.repeat(np.arange(res_popc_start, res_chol_start), n_atoms_popc),
                    np.repeat(np.arange(res_chol_start, res_w_start), 2),
                    np.repeat(np.arange(res_w_start, res_ion_start), 3),
                    np.arange(res_ion_start, total_res),
                ]
            )
            residue_segindex = np.concatenate(
                [
                    np.repeat(np.arange(n_chains), n_res_per_chain),
                    np.full(n_popc + n_chol, n_chains),
                    np.full(n_w + n_na + n_cl, n_chains + 1),
                ]
            )
            atom_names = (
                prot_atom_names * n_prot_res
                + popc_template_names * n_popc
                + ["O3", "C3"] * n_chol
                + ["OW", "HW1", "HW2"] * n_w
                + ["NA"] * n_na
                + ["CL"] * n_cl
            )
            resnames = (
                ["ALA"] * n_prot_res
                + ["POPC"] * n_popc
                + ["CHL1"] * n_chol
                + ["SOL"] * n_w
                + ["NA"] * n_na
                + ["CL"] * n_cl
            )
            resids = (
                list(range(32, 32 + n_res_per_chain)) * n_chains
                + list(range(1, n_popc + n_chol + n_w + n_na + n_cl + 1))
            )

            chol0_atom_start = n_atoms_prot + n_atoms_lip_popc

            for rep_i in (1, 2):
                rep_dir = top / f"sys{rep_i}"
                rep_dir.mkdir(parents=True)
                u = mda.Universe.empty(
                    n_atoms_total,
                    n_residues=total_res,
                    n_segments=n_chains + 2,
                    atom_resindex=atom_resindex,
                    residue_segindex=residue_segindex,
                    trajectory=True,
                )
                u.add_TopologyAttr("name", atom_names)
                u.add_TopologyAttr("resname", resnames)
                u.add_TopologyAttr("resid", resids)
                u.add_TopologyAttr("segid", ["PROA", "PROB", "PROC", "PROD", "MEMB", "SOLV"])
                u.dimensions = np.array([box_xy, box_xy, box_z, 90.0, 90.0, 90.0], dtype=np.float32)
                u.atoms.positions = base_coords.copy()

                gro_path = rep_dir / f"8V8S_POPC80CHOL20_center_sys{rep_i}.gro"
                xtc_path = rep_dir / f"8V8S_POPC80CHOL20_center_sys{rep_i}.xtc"
                u.atoms.write(str(gro_path))

                # 8 frames; in frames >= 5, cholesterol #0 flips cleanly from upper (z=64) to lower (z=32)
                with mda.Writer(str(xtc_path), n_atoms_total) as writer:
                    for f in range(8):
                        pos = base_coords.copy()
                        # Tiny jitter on protein only so C-H geometry stays realistic
                        pos[:n_atoms_prot] += rng.normal(0.0, 0.08, size=(n_atoms_prot, 3)).astype(np.float32)
                        if f == 4:
                            # Transition midpoint near midplane
                            pos[chol0_atom_start : chol0_atom_start + 2, 2] = [48.5, 47.0]
                        elif f >= 5:
                            # Completed flip-flop into lower leaflet
                            pos[chol0_atom_start : chol0_atom_start + 2, 2] = [32.0, 33.5]
                        u.atoms.positions = pos
                        u.trajectory.ts.time = f * 100.0
                        writer.write(u.atoms)

            cfg = AnalysisConfig(
                root_dir=top,
                output_dir=top / "analysis",
                system_name="8V8S_POPC80CHOL20",
                metrics=["density_z", "order_params", "lipid_equil", "oligomer_geom"],
                burn_in_ns=0.1,
            )
            outputs = run_analysis.run_pipeline(cfg)

            for key in ("density_z", "order_params", "lipid_equil", "oligomer_geom", "qc_report"):
                self.assertIn(key, outputs)
                self.assertGreater(len(outputs[key]), 0)

            self.assertIn("density_z_multipanel.jpg", {p.name for p in outputs["density_z"]})
            self.assertIn("density_z_ions_multipanel.jpg", {p.name for p in outputs["density_z"]})
            self.assertIn("order_params_tidy.csv", {p.name for p in outputs["order_params"]})
            self.assertIn("order_params_multipanel.jpg", {p.name for p in outputs["order_params"]})
            self.assertIn("lipid_equil_multipanel.jpg", {p.name for p in outputs["lipid_equil"]})
            self.assertIn("oligomer_com_matrix.csv", {p.name for p in outputs["oligomer_geom"]})
            self.assertIn("oligomer_rg_multipanel.jpg", {p.name for p in outputs["oligomer_geom"]})
            self.assertIn("oligomer_com_multipanel.jpg", {p.name for p in outputs["oligomer_geom"]})

            qc_json = json.loads((top / "analysis" / "qc_report" / "qc_report.json").read_text(encoding="utf-8"))
            self.assertEqual(qc_json["overall_status"], "PASS", f"Unexpected QC statuses: {qc_json['checks']}")
            checks_by_key = {(c["metric"], c["check"], c["replica"]): c for c in qc_json["checks"]}
            # Confirm protein pore waters did NOT trigger a false core water leak
            self.assertEqual(checks_by_key[("density_z", "hydrophobic_core_water_leak", "sys1")]["status"], "PASS")
            self.assertEqual(checks_by_key[("density_z", "bulk_water_density", "sys1")]["status"], "PASS")
            # Confirm fluid |S_CD| PASS and exact 1 sterol flip-flop detected
            self.assertEqual(checks_by_key[("order_params", "acyl_order_phase_state", "sys1")]["status"], "PASS")
            self.assertIn("1 events", checks_by_key[("lipid_equil", "sterol_flip_flops", "sys1")]["value"])
            self.assertEqual(checks_by_key[("lipid_equil", "phospholipid_flip_flops", "sys1")]["status"], "PASS")
            self.assertEqual(checks_by_key[("oligomer_geom", "oligomer_com_packing", "sys1")]["status"], "PASS")

    def test_audit_fixes_regression_suite(self) -> None:
        """Regression tests for all 5 code-audit fixes (resids, EDR stitching, burn-in/time, frame-0 PBC, masses)."""
        import MDAnalysis as mda
        import numpy as np
        import pandas as pd
        from md_analysis.io import safe_atom_masses, sync_resids_from_gro
        from md_analysis.metrics.edr_audit import _concat_stage_frames
        from md_analysis.metrics.pbc_mindist import detect_split_oligomer_frame
        from md_analysis.qc import audit_time_axis, build_time_axis_qc_checks, select_stationary_slice

        # --- Fix 1: Restore canonical per-chain resids from .gro onto sequential .tpr Universe ---
        with tempfile.TemporaryDirectory() as tmp:
            gro_path = Path(tmp) / "canonical.gro"
            u_gro = mda.Universe.empty(
                8,
                n_residues=8,
                n_segments=2,
                atom_resindex=np.arange(8),
                residue_segindex=np.array([0, 0, 0, 0, 1, 1, 1, 1]),
                trajectory=True,
            )
            u_gro.add_TopologyAttr("name", ["CA"] * 8)
            u_gro.add_TopologyAttr("resname", ["ALA"] * 8)
            u_gro.add_TopologyAttr("resid", [32, 33, 34, 35, 32, 33, 34, 35])
            u_gro.atoms.positions = np.column_stack([np.arange(8) * 3.8, np.zeros(8), np.zeros(8)]).astype(np.float32)
            u_gro.dimensions = np.array([60.0, 60.0, 60.0, 90.0, 90.0, 90.0], dtype=np.float32)
            u_gro.atoms.write(str(gro_path))

            # Simulate sequential TPR numbering (1..8)
            u_tpr = u_gro.copy()
            u_tpr.residues.resids = np.arange(1, 9)
            synced, src = sync_resids_from_gro(u_tpr, gro_path)
            self.assertTrue(synced)
            self.assertIn("gro:", src)
            self.assertEqual(u_tpr.residues.resids.tolist(), [32, 33, 34, 35, 32, 33, 34, 35])
            # Selection with canonical resid now hits BOTH chains (4 atoms, not 2)
            self.assertEqual(len(u_tpr.select_atoms("protein and resid 33:34")), 4)

        # --- Fix 2: EDR production part stitching with t=0 reset (equal & longer part 2) + -cpi overlap ---
        df_p1 = pd.DataFrame({"time_ps": np.linspace(0.0, 10000.0, 11), "potential": np.full(11, -100.0)})
        df_p2_eq = pd.DataFrame({"time_ps": np.linspace(0.0, 10000.0, 11), "potential": np.full(11, -101.0)})
        comb_eq, _ = _concat_stage_frames([("step7_1", df_p1), ("step7_2", df_p2_eq)], cumulative_reset=False, time_factor=1e-3)
        self.assertEqual(len(comb_eq), 21)
        self.assertAlmostEqual(float(comb_eq["time"].iloc[0]), 0.0)
        self.assertAlmostEqual(float(comb_eq["time"].iloc[-1]), 20.0)

        df_p2_long = pd.DataFrame({"time_ps": np.linspace(0.0, 25000.0, 26), "potential": np.full(26, -102.0)})
        comb_long, _ = _concat_stage_frames([("step7_1", df_p1), ("step7_2", df_p2_long)], cumulative_reset=False, time_factor=1e-3)
        self.assertEqual(len(comb_long), 36)
        self.assertAlmostEqual(float(comb_long["time"].iloc[0]), 0.0)
        self.assertAlmostEqual(float(comb_long["time"].iloc[-1]), 35.0)

        df_cpi2 = pd.DataFrame({"time_ps": np.linspace(9000.0, 20000.0, 12), "potential": np.full(12, -103.0)})
        comb_cpi, _ = _concat_stage_frames([("part0001", df_p1), ("part0002", df_cpi2)], cumulative_reset=False, time_factor=1e-3)
        self.assertEqual(len(comb_cpi), 21)
        self.assertAlmostEqual(float(comb_cpi["time"].iloc[-1]), 20.0)

        # --- Fix 3: Non-monotonic time axis & burn-in fallback warning ---
        bad_audit = audit_time_axis([0.0, 1.0, 2.0, 0.0, 1.0, 2.0])
        self.assertFalse(bad_audit["is_monotonic"])
        self.assertEqual(bad_audit["n_backwards_jumps"], 1)

        with self.assertLogs("md_analysis.qc", level="WARNING"):
            select_stationary_slice([0.0, 1.0, 2.0, 3.0], [1.0, 1.0, 1.0, 1.0], burn_in=50.0, context_label="test")

        cfg_t = AnalysisConfig(root_dir=Path("."), output_dir=Path("."), system_name="T", burn_in_ns=50.0)
        ctx_t = ReplicaContext(replica=ReplicaInput(name="sys1", directory=Path(".")))
        res_t = MetricResult(
            metric_name="rmsd",
            per_replica={"sys1": pd.DataFrame({"time": [0.0, 1.0, 0.0, 2.0], "Whole protein": [0.0, 1.0, 0.5, 1.2]})},
            average=None,
            summary=None,
        )
        t_checks = build_time_axis_qc_checks(cfg_t, [ctx_t], {"rmsd": res_t})
        by_name = {c.check: c for c in t_checks}
        self.assertEqual(by_name["trajectory_time_axis"].status, "FAIL")
        self.assertEqual(by_name["burn_in_coverage"].status, "WARN")

        # --- Fix 4: Frame-0 PBC-split oligomer with zero frame-to-frame jumps must FAIL ---
        dims = np.array([100.0, 100.0, 100.0, 90.0, 90.0, 90.0], dtype=np.float32)
        ch_a = np.array([[5.0, 50.0, 50.0], [8.0, 50.0, 50.0]], dtype=np.float64)
        ch_b_split = np.array([[94.0, 50.0, 50.0], [97.0, 50.0, 50.0]], dtype=np.float64)
        ch_b_intact = np.array([[11.0, 50.0, 50.0], [14.0, 50.0, 50.0]], dtype=np.float64)
        is_split, disc = detect_split_oligomer_frame([ch_a, ch_b_split], dims)
        self.assertTrue(is_split)
        self.assertGreater(disc, 50.0)
        is_split_ok, _ = detect_split_oligomer_frame([ch_a, ch_b_intact], dims)
        self.assertFalse(is_split_ok)

        # Full pbc_mindist run on a dimer frozen split from frame 0 -> 0 jumps, 4 split frames -> FAIL
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "SPLIT_FRAME0"
            d = top / "sys1"
            d.mkdir(parents=True)
            u_sp = mda.Universe.empty(
                4,
                n_residues=4,
                n_segments=2,
                atom_resindex=np.arange(4),
                residue_segindex=np.array([0, 0, 1, 1]),
                trajectory=True,
            )
            u_sp.add_TopologyAttr("name", ["CA"] * 4)
            u_sp.add_TopologyAttr("resname", ["ALA"] * 4)
            u_sp.add_TopologyAttr("resid", [1, 2, 1, 2])
            u_sp.add_TopologyAttr("segid", ["PROA", "PROB"])
            u_sp.dimensions = dims
            pos_split = np.vstack([ch_a, ch_b_split]).astype(np.float32)
            u_sp.atoms.positions = pos_split
            u_sp.atoms.write(str(d / "SPLIT_center_sys1.gro"))
            with mda.Writer(str(d / "SPLIT_center_sys1.xtc"), 4) as writer:
                for f in range(4):
                    u_sp.atoms.positions = pos_split
                    u_sp.trajectory.ts.time = f * 100.0
                    writer.write(u_sp.atoms)

            cfg_sp = AnalysisConfig(
                root_dir=top,
                output_dir=top / "analysis",
                system_name="SPLIT_FRAME0",
                metrics=["pbc_mindist"],
                skip_plots=True,
            )
            run_analysis.run_pipeline(cfg_sp)
            qc_sp = json.loads((top / "analysis" / "qc_report" / "qc_report.json").read_text(encoding="utf-8"))
            by_chk = {c["check"]: c for c in qc_sp["checks"]}
            self.assertEqual(by_chk["pbc_oligomer_integrity"]["status"], "FAIL")
            self.assertIn("split at frame 0", by_chk["pbc_oligomer_integrity"]["value"])

        # --- Fix 5: TIP4P/OPC virtual-site 0.0 amu preservation & Martini W bead override ---
        u_tip4 = mda.Universe.empty(4, n_residues=1, atom_resindex=np.zeros(4, dtype=int))
        u_tip4.add_TopologyAttr("name", ["OW", "HW1", "HW2", "MW"])
        u_tip4.add_TopologyAttr("resname", ["SOL"])
        u_tip4.add_TopologyAttr("mass", [15.9994, 1.008, 1.008, 0.0])
        m_tpr = safe_atom_masses(u_tip4.atoms, topology_source="tpr")
        m_gro = safe_atom_masses(u_tip4.atoms, topology_source="gro")
        self.assertAlmostEqual(float(m_tpr[3]), 0.0, places=6)
        self.assertAlmostEqual(float(np.sum(m_tpr)), 18.0154, places=4)
        self.assertAlmostEqual(float(m_gro[3]), 0.0, places=6)
        self.assertAlmostEqual(float(np.sum(m_gro)), 18.0154, places=4)

        u_martini = mda.Universe.empty(4, n_residues=2, atom_resindex=np.array([0, 1, 1, 1]))
        u_martini.add_TopologyAttr("name", ["W", "W", "WP", "WM"])
        u_martini.add_TopologyAttr("resname", ["W", "PW"])
        # Simulate MDAnalysis .gro guessing tungsten (183.84 amu) for W
        u_martini.add_TopologyAttr("mass", [183.84, 183.84, 183.84, 183.84])
        m_cg = safe_atom_masses(u_martini.atoms, topology_source="gro")
        self.assertAlmostEqual(float(m_cg[0]), 72.06, places=4)
        self.assertAlmostEqual(float(m_cg[1]), 72.06, places=4)
        self.assertAlmostEqual(float(m_cg[2]), 0.0, places=4)
        self.assertAlmostEqual(float(m_cg[3]), 0.0, places=4)

    def test_aqp4_pore_analytical_cylinder_and_end_to_end_pipeline(self) -> None:
        """Validate built-in HOLE-equivalent pore solver accuracy and full AQP4 tetramer workflow."""
        import MDAnalysis as mda
        import numpy as np
        from scipy.spatial import cKDTree
        from md_analysis.metrics.aqp4_pore import trace_pore_builtin

        # 1. Analytical validation: cylinder R_wall=3.85 Å (C vdW=1.85 -> exact pore R=2.00 Å)
        #    with an ar/R bottleneck ring at z=+7.5 Å of R_ring=2.90 Å (exact clearance R=1.05 Å)
        z_rings = np.arange(-16.0, 16.5, 1.0)
        angles = np.linspace(0.0, 2.0 * np.pi, 18, endpoint=False)
        pts = []
        for zv in z_rings:
            rad_ring = 2.90 if abs(zv - 7.5) < 0.6 else 3.85
            for ang in angles:
                pts.append([25.0 + rad_ring * math.cos(ang), 30.0 + rad_ring * math.sin(ang), 50.0 + zv])
        # Also place an off-axis ring at z=+7.5 specifically (since z_rings are integers)
        for ang in angles:
            pts.append([25.0 + 2.90 * math.cos(ang), 30.0 + 2.90 * math.sin(ang), 57.5])
        coords = np.asarray(pts, dtype=np.float64)
        radii = np.full(len(coords), 1.85, dtype=np.float64)
        z_rel = np.arange(-14.0, 14.5, 0.5)
        r_prof, xy_prof, _ = trace_pore_builtin(
            tree=cKDTree(coords),
            coords=coords,
            radii=radii,
            seed_xy=np.array([25.4, 29.7]),
            z_rel_grid=z_rel,
            z_mid_abs=50.0,
            z_sign=1.0,
            end_radius=5.0,
        )
        i_mid = int(np.argmin(np.abs(z_rel - 0.0)))
        i_arr = int(np.argmin(np.abs(z_rel - 7.5)))
        self.assertAlmostEqual(float(r_prof[i_mid]), 2.00, delta=0.06)
        self.assertAlmostEqual(float(r_prof[i_arr]), 1.05, delta=0.06)
        self.assertAlmostEqual(float(xy_prof[i_mid, 0]), 25.0, delta=0.10)
        self.assertAlmostEqual(float(xy_prof[i_mid, 1]), 30.0, delta=0.10)

        # 2. End-to-end synthetic 4-chain AQP4 tetramer + 1 non-AQP4 partner chain + 7 pore waters/chain
        with tempfile.TemporaryDirectory() as tmp:
            top = Path(tmp) / "8V8S_SYNTH"
            box_xy, box_z = 110.0, 100.0
            z_mid = 50.0
            # 4 AQP4 monomer pore axes arranged symmetrically around (55, 55)
            pore_centers = [(42.0, 42.0), (68.0, 42.0), (68.0, 68.0), (42.0, 68.0)]

            # Construct minimal AQP4 monomer residues forming a cylindrical pore + canonical landmark resids
            # Resids: 75(LEU), 77(PHE), 81(ILE), 94(GLY), 95(HSD), 97(ASN), 174(ILE), 178(CYS),
            #         191(LEU), 195(PHE), 197(VAL), 201(HSD), 210(ALA), 213(ASN), 216(ARG)
            # Plus filler rings spanning z in [-14..+14] so every slice is enclosed like a real barrel
            landmark_defs = [
                (75, "LEU", 4.0, 0.0, 3.8),
                (77, "PHE", 7.0, 0.0, 2.95),
                (81, "ILE", -1.5, 0.3, 3.65),
                (94, "GLY", -8.0, 1.0, 3.55),
                (95, "HSD", -7.0, 1.8, 3.55),
                (97, "ASN", -0.5, 2.4, 3.65),
                (174, "ILE", -7.0, 4.9, 3.55),
                (178, "CYS", -12.0, 5.2, 4.10),
                (191, "LEU", -4.0, 0.2, 3.80),
                (195, "PHE", 0.5, 0.4, 3.80),
                (197, "VAL", 2.0, 3.5, 3.65),
                (201, "HSD", 7.5, 2.1, 2.95),
                (210, "ALA", 8.0, 3.8, 2.95),
                (213, "ASN", 0.5, 5.5, 3.65),
                (216, "ARG", 7.5, 5.2, 2.95),
            ]
            # Add 60 cylindrical wall ALA residues covering z=-14..+14 around the monomer pore
            # plus a 4-fold central-pore backing wall around (55, 55) like real H2/H5 packing
            wall_defs = []
            rid_wall = 300
            for zv in np.arange(-14.0, 14.5, 2.0):
                rr = 2.95 if 6.0 <= zv <= 9.0 else 3.65
                for k in range(6):
                    wall_defs.append((rid_wall, "ALA", float(zv), k * (2.0 * np.pi / 6.0), rr))
                    rid_wall += 1

            monomer_res_defs = landmark_defs + wall_defs
            n_res_mon = len(monomer_res_defs)

            all_coords = []
            atom_names = []
            resnames = []
            resids = []
            atom_resindex = []
            residue_segindex = []
            res_counter = 0

            for seg_i, (cx, cy) in enumerate(pore_centers):
                for rid, rname, dz, ang, rr in monomer_res_defs:
                    # Central plug residues (75, 191, 195) placed around central axis (55, 55)
                    if rid in (75, 191, 195):
                        theta_c = seg_i * (np.pi / 2.0) + (0.2 if rid == 191 else 0.0)
                        px = 55.0 + 2.65 * math.cos(theta_c)
                        py = 55.0 + 2.65 * math.sin(theta_c)
                    else:
                        px = cx + rr * math.cos(ang)
                        py = cy + rr * math.sin(ang)
                    pz = z_mid + dz
                    # CA + sidechain atom slightly outward so CA sits cleanly on cylinder
                    all_coords.append([px, py, pz])
                    all_coords.append([px + 0.5 * math.cos(ang), py + 0.5 * math.sin(ang), pz + 0.2])
                    sc_name = "CZ" if rname == "ARG" else ("NE2" if rname == "HSD" else "CB")
                    atom_names.extend(["CA", sc_name])
                    resnames.append(rname)
                    resids.append(rid)
                    atom_resindex.extend([res_counter, res_counter])
                    residue_segindex.append(seg_i)
                    res_counter += 1
                # Enclose the synthetic central 4-fold pore (r = 2.75 Å) along z=-10..+10
                for zv_c in np.arange(-10.0, 10.5, 2.0):
                    for sub_k in (0, 1):
                        th = seg_i * (np.pi / 2.0) + sub_k * (np.pi / 4.0)
                        all_coords.append([55.0 + 2.75 * math.cos(th), 55.0 + 2.75 * math.sin(th), z_mid + zv_c])
                        atom_names.append("CA")
                        resnames.append("LEU")
                        resids.append(500 + int(zv_c + 20) * 2 + sub_k)
                        atom_resindex.append(res_counter)
                        residue_segindex.append(seg_i)
                        res_counter += 1

            # Add a non-AQP4 partner chain (e.g. Fab light chain, resids 1..5) to verify auto-skip
            for fab_rid in range(1, 6):
                all_coords.append([15.0 + fab_rid, 15.0, 82.0])
                atom_names.append("CA")
                resnames.append("GLY")
                resids.append(fab_rid)
                atom_resindex.append(res_counter)
                residue_segindex.append(4)
                res_counter += 1

            # Place 7 single-file pore waters along each of the 4 AQP4 monomer pores
            water_z_rel = [-7.2, -4.4, -1.7, 1.0, 3.7, 6.5, 9.3]
            for cx, cy in pore_centers:
                for wz in water_z_rel:
                    all_coords.append([cx, cy, z_mid + wz])
                    atom_names.append("OW")
                    resnames.append("SOL")
                    resids.append(res_counter + 1)
                    atom_resindex.append(res_counter)
                    residue_segindex.append(5)
                    res_counter += 1

            base_pos = np.asarray(all_coords, dtype=np.float32)
            n_atoms = len(base_pos)
            rng = np.random.default_rng(7)

            for rep_i in (1, 2):
                rep_dir = top / f"sys{rep_i}"
                rep_dir.mkdir(parents=True)
                u = mda.Universe.empty(
                    n_atoms,
                    n_residues=res_counter,
                    n_segments=6,
                    atom_resindex=np.asarray(atom_resindex, dtype=int),
                    residue_segindex=np.asarray(residue_segindex, dtype=int),
                    trajectory=True,
                )
                u.add_TopologyAttr("name", atom_names)
                u.add_TopologyAttr("resname", resnames)
                u.add_TopologyAttr("resid", resids)
                u.add_TopologyAttr("segid", ["PROA", "PROB", "PROC", "PROD", "FABL", "SOLV"])
                u.dimensions = np.array([box_xy, box_xy, box_z, 90.0, 90.0, 90.0], dtype=np.float32)
                u.atoms.positions = base_pos.copy()
                u.atoms.write(str(rep_dir / f"8V8S_SYNTH_center_sys{rep_i}.gro"))
                with mda.Writer(str(rep_dir / f"8V8S_SYNTH_center_sys{rep_i}.xtc"), n_atoms) as writer:
                    for f in range(5):
                        pos = base_pos.copy()
                        pos += rng.normal(0.0, 0.04, size=pos.shape).astype(np.float32)
                        u.atoms.positions = pos
                        u.trajectory.ts.time = f * 100.0
                        writer.write(u.atoms)

            cfg = AnalysisConfig(
                root_dir=top,
                output_dir=top / "analysis",
                system_name="8V8S_SYNTH",
                metrics=["aqp4_pore"],
                burn_in_ns=0.1,
                metric_options={"pore_include_central": True, "pore_dz": 1.0},
            )
            outputs = run_analysis.run_pipeline(cfg)
            self.assertIn("aqp4_pore", outputs)
            out_names = {p.name for p in outputs["aqp4_pore"]}
            for expected in (
                "aqp4_pore_profiles_per_replica.csv",
                "aqp4_pore_profiles_average.csv",
                "aqp4_pore_bottlenecks_timeseries.csv",
                "aqp4_pore_lining_residues.csv",
                "aqp4_pore_summary.csv",
                "aqp4_pore_metadata.json",
                "aqp4_pore_profile_multipanel.jpg",
                "aqp4_pore_profile_interactive.html",
                "aqp4_pore_bottleneck_multipanel.jpg",
                "aqp4_pore_bottleneck_interactive.html",
                "aqp4_pore_hydration_multipanel.jpg",
                "aqp4_pore_hydration_interactive.html",
            ):
                self.assertIn(expected, out_names)

            qc_json = json.loads((top / "analysis" / "qc_report" / "qc_report.json").read_text(encoding="utf-8"))
            self.assertEqual(qc_json["overall_status"], "PASS", f"Unexpected AQP4 QC: {qc_json['checks']}")
            checks_by_key = {(c["metric"], c["check"], c["replica"]): c for c in qc_json["checks"]}
            self.assertEqual(checks_by_key[("aqp4_pore", "aqp4_arR_radius", "sys1")]["status"], "PASS")
            self.assertEqual(checks_by_key[("aqp4_pore", "aqp4_pore_hydration", "sys1")]["status"], "PASS")
            self.assertEqual(checks_by_key[("aqp4_pore", "aqp4_subunit_symmetry", "sys1")]["status"], "PASS")
            self.assertEqual(checks_by_key[("aqp4_pore", "aqp4_central_pore_plug", "sys1")]["status"], "PASS")
            # Confirm FABL was skipped and 4 pores were analyzed
            self.assertIn("n=4 pores", checks_by_key[("aqp4_pore", "aqp4_arR_radius", "sys1")]["value"])
            # Confirm HTML QC report explicitly badges the metric as AQP4-specific
            qc_html = (top / "analysis" / "qc_report" / "qc_report.html").read_text(encoding="utf-8")
            self.assertIn("AQP4-specific", qc_html)
            # Confirm split open-fraction columns are emitted and sensible (1.0 on open synthetic pore)
            import pandas as pd

            pore_sum = pd.read_csv(top / "analysis" / "aqp4_pore" / "aqp4_pore_summary.csv")
            for col in ("arR_open_fraction", "CE_open_fraction", "dual_open_fraction"):
                self.assertIn(col, pore_sum.columns)
            mon_sum = pore_sum[pore_sum["series"] == "All water pores"]
            self.assertGreater(len(mon_sum), 0)
            self.assertAlmostEqual(float(mon_sum["arR_open_fraction"].iloc[0]), 1.0, places=3)
            self.assertAlmostEqual(float(mon_sum["CE_open_fraction"].iloc[0]), 1.0, places=3)
            self.assertAlmostEqual(float(mon_sum["dual_open_fraction"].iloc[0]), 1.0, places=3)

            # Confirm running aqp4_pore on a non-AQP4 protein fails with a clear AQP4-specific message
            non_aqp = Path(tmp) / "NON_AQP4"
            (non_aqp / "sys1").mkdir(parents=True)
            u_bad = mda.Universe.empty(4, n_residues=4, n_segments=1, atom_resindex=np.arange(4), residue_segindex=np.zeros(4, dtype=int), trajectory=True)
            u_bad.add_TopologyAttr("name", ["CA"] * 4)
            u_bad.add_TopologyAttr("resname", ["ALA"] * 4)
            u_bad.add_TopologyAttr("resid", [1, 2, 3, 4])
            u_bad.add_TopologyAttr("segid", ["PROA"])
            u_bad.dimensions = np.array([50.0, 50.0, 50.0, 90.0, 90.0, 90.0], dtype=np.float32)
            u_bad.atoms.positions = np.array([[10, 10, 10], [12, 10, 10], [14, 10, 10], [16, 10, 10]], dtype=np.float32)
            u_bad.atoms.write(str(non_aqp / "sys1" / "NON_AQP4_center_sys1.gro"))
            with mda.Writer(str(non_aqp / "sys1" / "NON_AQP4_center_sys1.xtc"), 4) as w_bad:
                u_bad.trajectory.ts.time = 0.0
                w_bad.write(u_bad.atoms)
            cfg_bad = AnalysisConfig(
                root_dir=non_aqp,
                output_dir=non_aqp / "analysis",
                system_name="NON_AQP4",
                metrics=["aqp4_pore"],
                skip_plots=True,
            )
            with self.assertRaises(ValueError) as bad_ctx:
                run_analysis.run_pipeline(cfg_bad)
            self.assertIn("AQP4-specific", str(bad_ctx.exception))


if __name__ == "__main__":
    unittest.main()
