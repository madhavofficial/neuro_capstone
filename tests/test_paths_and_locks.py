"""Tests for project-root path anchoring and thread-safe shared globals (Wave 3)."""

import os
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from unittest import mock

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
BACKEND_DIR = os.path.join(PROJECT_ROOT, "User Interface", "backend")
if PROJECT_ROOT not in sys.path:
    sys.path.insert(0, PROJECT_ROOT)
if BACKEND_DIR not in sys.path:
    sys.path.insert(0, BACKEND_DIR)


class TestProjectRootPaths(unittest.TestCase):
    """Verify all data paths resolve under <PROJECT_ROOT>/data regardless of CWD."""

    def test_module_data_dirs_anchored_to_project_root_even_when_cwd_changes(self):
        import analyze_structure
        import app
        import assemble_payload
        import fetch_context
        import fetch_structure
        import pipeline
        import vector_engine

        expected_data = os.path.join(PROJECT_ROOT, "data")
        orig_cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as tmpdir:
            try:
                os.chdir(tmpdir)
                self.assertEqual(os.path.abspath(assemble_payload.DATA_DIR), expected_data)
                self.assertEqual(
                    os.path.abspath(assemble_payload.OUTPUT_PATH),
                    os.path.join(expected_data, "context_payload.json"),
                )
                self.assertEqual(
                    os.path.abspath(app.DEFAULT_PAYLOAD_OUTPUT_PATH),
                    os.path.join(expected_data, "context_payload.json"),
                )
                self.assertEqual(
                    os.path.abspath(analyze_structure.DEFAULT_ANALYSIS_DIR),
                    os.path.join(expected_data, "analysis"),
                )
                self.assertTrue(
                    os.path.abspath(
                        analyze_structure._default_physics_json_path("SNCA.pdb", "A53T")
                    ).startswith(os.path.join(expected_data, "analysis") + os.sep)
                )
                self.assertEqual(
                    os.path.abspath(vector_engine._get_faiss_dir()),
                    os.path.join(expected_data, "faiss"),
                )
                self.assertTrue(
                    os.path.abspath(vector_engine._get_chunked_corpus_path("SNCA", "A53T")).startswith(
                        os.path.join(expected_data, "literature") + os.sep
                    )
                )
                self.assertEqual(
                    os.path.abspath(fetch_structure.STRUCTURE_DIR),
                    os.path.join(expected_data, "structure"),
                )
                self.assertEqual(
                    os.path.abspath(fetch_context.DATA_DIR),
                    os.path.join(expected_data, "context"),
                )
                self.assertEqual(
                    os.path.abspath(pipeline.DEFAULT_LITERATURE_DIR),
                    os.path.join(expected_data, "literature"),
                )
                self.assertEqual(
                    os.path.abspath(pipeline.DEFAULT_ANALYSIS_DIR),
                    os.path.join(expected_data, "analysis"),
                )
            finally:
                os.chdir(orig_cwd)

    def test_api_resolve_artifact_path_prefers_project_root_over_cwd_collision(self):
        import api

        orig_cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as tmpdir:
            try:
                os.chdir(tmpdir)
                # Create a colliding relative file in CWD with the same name as a PROJECT_ROOT file
                cwd_collision = os.path.join(tmpdir, "pipeline.py")
                with open(cwd_collision, "w", encoding="utf-8") as handle:
                    handle.write("# colliding cwd copy\n")

                expected = os.path.join(PROJECT_ROOT, "pipeline.py")
                self.assertEqual(api._resolve_artifact_path("pipeline.py"), expected)
                self.assertEqual(api.find_physics_path("pipeline.py"), expected)
                self.assertIsNone(api._resolve_artifact_path("nonexistent_artifact_12345.json"))
                self.assertIsNone(api._resolve_artifact_path(None))
            finally:
                os.chdir(orig_cwd)


class TestSharedGlobalLocks(unittest.TestCase):
    """Verify thread locks exist and serialize concurrent access to shared globals."""

    def test_locks_exist_on_expected_modules(self):
        import fetch_context
        import pipeline
        from benchmark import thermompnn_s669

        self.assertTrue(hasattr(fetch_context, "_LOVD_LOCK"))
        self.assertTrue(hasattr(pipeline, "_TOKENIZER_LOCK"))
        self.assertTrue(hasattr(thermompnn_s669, "_THERMOMPNN_LOCK"))

    def test_lovd_reset_and_read_are_thread_safe(self):
        import fetch_context

        errors = []

        def worker():
            try:
                for _ in range(25):
                    fetch_context._reset_lovd_host_state()
                    with fetch_context._LOVD_LOCK:
                        _ = fetch_context._lovd_host_down_until
            except Exception as exc:
                errors.append(exc)

        threads = [threading.Thread(target=worker) for _ in range(6)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        self.assertEqual(errors, [])

    def test_thermompnn_load_cache_serializes_concurrent_callers(self):
        from benchmark import thermompnn_s669

        fake_repo = Path(tempfile.mkdtemp())
        fake_model_dir = fake_repo / "models"
        fake_model_dir.mkdir(parents=True, exist_ok=True)
        (fake_model_dir / "thermoMPNN_default.pt").write_bytes(b"fake")

        load_calls = 0
        barrier = threading.Barrier(4)
        results = []
        errors = []

        class _FakeModel:
            def load_state_dict(self, state, strict=True):
                return None

            def eval(self):
                return self

        def fake_transfer_model(cfg):
            nonlocal load_calls
            load_calls += 1
            return _FakeModel()

        fake_transfer_module = mock.MagicMock(TransferModel=fake_transfer_model)

        try:
            with (
                mock.patch.dict(sys.modules, {"transfer_model": fake_transfer_module}),
                mock.patch.object(thermompnn_s669.torch, "load", return_value={"w": 1}),
            ):
                def worker():
                    try:
                        barrier.wait(timeout=5)
                        results.append(thermompnn_s669.load_thermompnn(fake_repo))
                    except Exception as exc:
                        errors.append(exc)

                threads = [threading.Thread(target=worker) for _ in range(4)]
                for t in threads:
                    t.start()
                for t in threads:
                    t.join()

            self.assertEqual(errors, [])
            self.assertEqual(len(results), 4)
            self.assertEqual(load_calls, 1)
            self.assertTrue(all(r is results[0] for r in results))
        finally:
            thermompnn_s669._MODEL_CACHE.pop(fake_repo.resolve(), None)
            import shutil

            shutil.rmtree(fake_repo, ignore_errors=True)

    def test_thermompnn_import_path_serializes_concurrent_callers(self):
        from benchmark import thermompnn_s669

        fake_repo = Path(tempfile.mkdtemp()).resolve()
        repo_str = str(fake_repo)
        active = 0
        max_concurrent = 0
        missing_in_block = False
        counter_lock = threading.Lock()
        barrier = threading.Barrier(4)

        def worker():
            nonlocal active, max_concurrent, missing_in_block
            barrier.wait(timeout=5)
            with thermompnn_s669._thermompnn_import_path(fake_repo):
                with counter_lock:
                    active += 1
                    max_concurrent = max(max_concurrent, active)
                if repo_str not in sys.path:
                    missing_in_block = True
                threading.Event().wait(0.01)
                if repo_str not in sys.path:
                    missing_in_block = True
                with counter_lock:
                    active -= 1

        try:
            threads = [threading.Thread(target=worker) for _ in range(4)]
            for t in threads:
                t.start()
            for t in threads:
                t.join()
            self.assertEqual(max_concurrent, 1)
            self.assertFalse(missing_in_block)
            self.assertNotIn(repo_str, sys.path)
        finally:
            import shutil

            shutil.rmtree(fake_repo, ignore_errors=True)

    def test_scoped_transfer_model_torch_does_not_mutate_global_torch_load(self):
        import types
        import torch
        from benchmark import thermompnn_s669

        original_global_load = torch.load
        fake_module = types.SimpleNamespace(torch=torch)
        captured_kwargs = {}

        with mock.patch.object(torch, "load", side_effect=lambda *a, **kw: captured_kwargs.update(kw) or {"ok": True}):
            patched_global = torch.load
            with thermompnn_s669._scoped_transfer_model_torch(fake_module):
                # Global torch.load must remain completely untouched
                self.assertIs(torch.load, patched_global)
                self.assertIsNot(fake_module.torch, torch)
                fake_module.torch.load("dummy.pt", map_location="cpu")
            # Module binding is restored after exiting context
            self.assertIs(fake_module.torch, torch)

        self.assertIs(torch.load, original_global_load)
        self.assertEqual(captured_kwargs.get("weights_only"), False)
        self.assertEqual(captured_kwargs.get("map_location"), "cpu")


if __name__ == "__main__":
    unittest.main()
