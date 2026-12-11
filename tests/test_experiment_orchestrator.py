import json
import sys
import tempfile
import unittest
from pathlib import Path

from examples.run_all_experiments import (
    EXPERIMENTS,
    ROOT,
    Experiment,
    run_experiments,
    select_experiments,
    write_run_summaries,
)


class ExperimentOrchestratorTests(unittest.TestCase):
    def test_quick_manifest_selects_fast_non_spice_reports(self):
        selected = select_experiments("quick")

        self.assertEqual([item.experiment_id for item in selected], ["synthetic_hot_start", "visibility_fixture"])
        self.assertTrue(all(item.quick for item in selected))
        self.assertTrue(all(not item.requires_spice for item in selected))
        self.assertTrue(all(not item.long_running for item in selected))

    def test_full_manifest_includes_all_experiments(self):
        selected = select_experiments("full")

        self.assertEqual(len(selected), len(EXPERIMENTS))
        self.assertTrue(any(item.requires_spice for item in selected))
        self.assertTrue(any(item.long_running for item in selected))

    def test_only_and_skip_filter_by_id_or_script_stem(self):
        selected = select_experiments(
            "full",
            only=("synthetic_hot_start_report", "formal_handoff"),
            skip=("formal_handoff",),
        )

        self.assertEqual([item.experiment_id for item in selected], ["synthetic_hot_start"])

    def test_dry_run_writes_csv_and_json_summaries(self):
        selected = select_experiments("quick")
        with tempfile.TemporaryDirectory() as tmpdir:
            runs = run_experiments(
                selected,
                mode="quick",
                dry_run=True,
                stop_on_fail=False,
                timeout_s=None,
                python_executable="python",
                repo_root=ROOT,
            )
            csv_path, json_path = write_run_summaries(runs, tmpdir)

            self.assertEqual([run.status for run in runs], ["planned", "planned"])
            self.assertTrue(csv_path.is_file())
            self.assertTrue(json_path.is_file())
            csv_text = csv_path.read_text(encoding="utf-8")
            payload = json.loads(json_path.read_text(encoding="utf-8"))

        self.assertIn("experiment_id,script,mode,status", csv_text)
        self.assertEqual(payload[0]["experiment_id"], "synthetic_hot_start")
        self.assertEqual(payload[0]["status"], "planned")


    def test_manifest_names_scripts_and_outputs_of_this_checkout(self):
        self.assertEqual(ROOT, Path(__file__).resolve().parents[1])
        for experiment in EXPERIMENTS:
            self.assertTrue((ROOT / "examples" / experiment.script).is_file(), experiment.script)
            for output in experiment.expected_outputs:
                self.assertTrue(output.startswith("results/"), output)

    def test_run_executes_script_below_repo_root_from_repo_root(self):
        probe = Experiment("probe", "probe.py", "", quick=True, requires_spice=False,
                           long_running=False, expected_outputs=("results/probe.txt",))
        with tempfile.TemporaryDirectory() as tmpdir:
            repo = Path(tmpdir) / "checkout-of-any-name"
            (repo / "examples").mkdir(parents=True)
            (repo / "examples" / "probe.py").write_text(
                "from pathlib import Path\n"
                "Path('results').mkdir()\n"
                "Path('results/probe.txt').write_text(str(Path.cwd()), encoding='utf-8')\n",
                encoding="utf-8",
            )
            (run,) = run_experiments(
                (probe,),
                mode="quick",
                dry_run=False,
                stop_on_fail=False,
                timeout_s=60.0,
                python_executable=sys.executable,
                repo_root=repo,
            )
            self.assertEqual(run.status, "passed", run.stderr_tail)
            written = (repo / "results" / "probe.txt").read_text(encoding="utf-8")
            self.assertEqual(Path(written).resolve(), repo.resolve())


if __name__ == "__main__":
    unittest.main()
