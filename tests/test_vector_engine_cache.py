"""Unit tests for vector_engine FAISS caching, per-target concurrency locking, and LRU eviction."""

import json
import os
import sys
import tempfile
import threading
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

import numpy as np

root_dir = Path(__file__).resolve().parent.parent
if str(root_dir) not in sys.path:
    sys.path.insert(0, str(root_dir))

import vector_engine


class TestVectorEngineCacheAndConcurrency(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.lit_dir = Path(self.tmpdir.name) / "literature"
        self.faiss_dir = Path(self.tmpdir.name) / "faiss"
        self.lit_dir.mkdir(parents=True, exist_ok=True)
        self.faiss_dir.mkdir(parents=True, exist_ok=True)

        with vector_engine._CACHE_LOCK:
            vector_engine._TARGET_CACHE.clear()
            vector_engine._TARGET_BUILD_LOCKS.clear()
            vector_engine._INDEX = None
            vector_engine._METADATA = None
            vector_engine._CURRENT_TARGET = None

    def tearDown(self):
        with vector_engine._CACHE_LOCK:
            vector_engine._TARGET_CACHE.clear()
            vector_engine._TARGET_BUILD_LOCKS.clear()
            vector_engine._INDEX = None
            vector_engine._METADATA = None
            vector_engine._CURRENT_TARGET = None
        self.tmpdir.cleanup()

    def _write_corpus(self, gene: str, variant: str, n_chunks: int = 3):
        corpus = [
            {"chunk_id": f"{i}", "pmid": f"1000000{i}", "title": f"Paper {i}", "chunk": f"Text {gene} {variant} {i}"}
            for i in range(n_chunks)
        ]
        tid = vector_engine._safe_target_id(gene, variant)
        path = self.lit_dir / f"{tid}_chunked_corpus.json"
        path.write_text(json.dumps(corpus), encoding="utf-8")
        return corpus

    def _patch_dirs(self):
        return (
            patch.object(vector_engine, "_get_faiss_dir", return_value=str(self.faiss_dir)),
            patch.object(
                vector_engine,
                "_get_chunked_corpus_path",
                side_effect=lambda g, v: str(self.lit_dir / f"{vector_engine._safe_target_id(g, v)}_chunked_corpus.json"),
            ),
        )

    def test_concurrent_same_target_setup_embeds_only_once(self):
        """Two concurrent requests for the same uncached target must serialize and embed once."""
        self._write_corpus("SNCA", "A53T", n_chunks=4)
        embed_calls = 0
        embed_lock = threading.Lock()

        def fake_create_embeddings(_bi, corpus):
            nonlocal embed_calls
            with embed_lock:
                embed_calls += 1
            time.sleep(0.05)
            return np.ones((len(corpus), 8), dtype=np.float32)

        p1, p2 = self._patch_dirs()
        with p1, p2, \
             patch.object(vector_engine, "get_models", return_value=(object(), object())), \
             patch.object(vector_engine, "create_embeddings", side_effect=fake_create_embeddings):
            with ThreadPoolExecutor(max_workers=4) as pool:
                futs = [pool.submit(vector_engine.setup_pipeline, "SNCA", "A53T") for _ in range(4)]
                for f in futs:
                    f.result()
            paths = vector_engine._get_paths("SNCA", "A53T")

        self.assertEqual(embed_calls, 1)
        self.assertTrue(Path(paths["index"]).is_file())
        self.assertTrue(Path(paths["metadata"]).is_file())
        self.assertTrue(Path(paths["manifest"]).is_file())

    def test_disk_cache_reused_without_reembedding(self):
        """Clearing in-memory cache still reuses matching on-disk FAISS index."""
        self._write_corpus("LRRK2", "L119P", n_chunks=3)
        embed_calls = 0

        def fake_create_embeddings(_bi, corpus):
            nonlocal embed_calls
            embed_calls += 1
            return np.ones((len(corpus), 8), dtype=np.float32)

        p1, p2 = self._patch_dirs()
        with p1, p2, \
             patch.object(vector_engine, "get_models", return_value=(object(), object())), \
             patch.object(vector_engine, "create_embeddings", side_effect=fake_create_embeddings):
            vector_engine.setup_pipeline("LRRK2", "L119P")
            self.assertEqual(embed_calls, 1)

            # Clear in-memory cache; second call must reuse on-disk FAISS index
            with vector_engine._CACHE_LOCK:
                vector_engine._TARGET_CACHE.clear()
                vector_engine._INDEX = None
                vector_engine._METADATA = None
                vector_engine._CURRENT_TARGET = None

            vector_engine.setup_pipeline("LRRK2", "L119P")
            self.assertEqual(embed_calls, 1)

    def test_lru_cache_eviction_bounds_memory(self):
        """_TARGET_CACHE must evict oldest entries beyond MAX_CACHED_TARGETS."""
        p1, p2 = self._patch_dirs()
        with p1, p2, \
             patch.object(vector_engine, "MAX_CACHED_TARGETS", 3), \
             patch.object(vector_engine, "get_models", return_value=(object(), object())), \
             patch.object(
                 vector_engine,
                 "create_embeddings",
                 side_effect=lambda _bi, corpus: np.ones((len(corpus), 8), dtype=np.float32),
             ):
            for i in range(5):
                self._write_corpus(f"GENE{i}", "A1T", n_chunks=2)
                vector_engine.setup_pipeline(f"GENE{i}", "A1T")

            with vector_engine._CACHE_LOCK:
                keys = list(vector_engine._TARGET_CACHE.keys())

        self.assertEqual(len(keys), 3)
        self.assertEqual(
            keys,
            [
                vector_engine._safe_target_id("GENE2", "A1T"),
                vector_engine._safe_target_id("GENE3", "A1T"),
                vector_engine._safe_target_id("GENE4", "A1T"),
            ],
        )

    def test_interrupted_rebuild_without_manifest_update_triggers_rebuild(self):
        """If metadata was overwritten before FAISS index + manifest committed, cache must NOT reuse stale index."""
        self._write_corpus("TTR", "G26S", n_chunks=3)
        embed_calls = 0

        def fake_create_embeddings(_bi, corpus):
            nonlocal embed_calls
            embed_calls += 1
            return np.ones((len(corpus), 8), dtype=np.float32)

        p1, p2 = self._patch_dirs()
        with p1, p2, \
             patch.object(vector_engine, "get_models", return_value=(object(), object())), \
             patch.object(vector_engine, "create_embeddings", side_effect=fake_create_embeddings):
            vector_engine.setup_pipeline("TTR", "G26S")
            self.assertEqual(embed_calls, 1)

            # Simulate crash after corpus + metadata were replaced with new text (same length!),
            # leaving old FAISS index & old manifest on disk.
            new_corpus = [
                {"chunk_id": f"{i}", "pmid": f"2000000{i}", "title": f"New Paper {i}", "chunk": f"Different text {i}"}
                for i in range(3)
            ]
            tid = vector_engine._safe_target_id("TTR", "G26S")
            (self.lit_dir / f"{tid}_chunked_corpus.json").write_text(json.dumps(new_corpus), encoding="utf-8")
            Path(vector_engine._get_paths("TTR", "G26S")["metadata"]).write_text(json.dumps(new_corpus), encoding="utf-8")

            with vector_engine._CACHE_LOCK:
                vector_engine._TARGET_CACHE.clear()

            vector_engine.setup_pipeline("TTR", "G26S")
            self.assertEqual(embed_calls, 2)

    def test_encoder_model_change_invalidates_manifest_cache(self):
        """Changing MODEL_NAME must invalidate the on-disk manifest and trigger a rebuild."""
        self._write_corpus("PARK7", "R48C", n_chunks=2)
        embed_calls = 0

        def fake_create_embeddings(_bi, corpus):
            nonlocal embed_calls
            embed_calls += 1
            return np.ones((len(corpus), 8), dtype=np.float32)

        p1, p2 = self._patch_dirs()
        with p1, p2, \
             patch.object(vector_engine, "get_models", return_value=(object(), object())), \
             patch.object(vector_engine, "create_embeddings", side_effect=fake_create_embeddings):
            vector_engine.setup_pipeline("PARK7", "R48C")
            self.assertEqual(embed_calls, 1)

            with vector_engine._CACHE_LOCK:
                vector_engine._TARGET_CACHE.clear()

            with patch.object(vector_engine, "MODEL_NAME", "different/bi-encoder-v2"):
                vector_engine.setup_pipeline("PARK7", "R48C")
            self.assertEqual(embed_calls, 2)

    def test_lock_registry_is_weak_and_bounded(self):
        """_TARGET_BUILD_LOCKS must release entries once no thread holds the lock."""
        import gc

        p1, p2 = self._patch_dirs()
        with p1, p2:
            for i in range(10):
                with vector_engine._target_lock(f"TEMP_{i}"):
                    pass
        gc.collect()
        self.assertEqual(len(vector_engine._TARGET_BUILD_LOCKS), 0)

    def test_rejects_path_traversal_identifiers(self):
        """Gene/variant inputs containing path separators or '..' must be rejected."""
        for bad_gene, bad_var in [("../etc", "A53T"), ("SNCA", "../passwd"), ("SNCA/bad", "A53T"), ("SNCA", "A53T/../../x")]:
            with self.assertRaises(ValueError):
                vector_engine._safe_target_id(bad_gene, bad_var)

    def test_reentrant_target_lock_serializes_fetch_chunk_and_setup(self):
        """Holding public target_lock around Phases 1-3 must be re-entrant with setup_pipeline."""
        self._write_corpus("SNCA", "A53T", n_chunks=2)
        order = []

        def run_locked(tag: str):
            with vector_engine.target_lock("SNCA", "A53T"):
                order.append(f"start-{tag}")
                time.sleep(0.03)
                vector_engine.setup_pipeline("SNCA", "A53T")
                order.append(f"end-{tag}")

        p1, p2 = self._patch_dirs()
        with p1, p2, \
             patch.object(vector_engine, "get_models", return_value=(object(), object())), \
             patch.object(
                 vector_engine,
                 "create_embeddings",
                 side_effect=lambda _bi, corpus: np.ones((len(corpus), 8), dtype=np.float32),
             ):
            with ThreadPoolExecutor(max_workers=2) as pool:
                f1 = pool.submit(run_locked, "A")
                f2 = pool.submit(run_locked, "B")
                f1.result()
                f2.result()

        # Must strictly serialize (no interleaving between start/end of A and B)
        self.assertIn(order, [["start-A", "end-A", "start-B", "end-B"], ["start-B", "end-B", "start-A", "end-A"]])

    def test_underscore_pairs_do_not_collide(self):
        """Distinct (gene, variant) pairs with underscores must produce distinct target IDs and corpus paths."""
        id1 = vector_engine._safe_target_id("A_B", "C")
        id2 = vector_engine._safe_target_id("A", "B_C")
        self.assertNotEqual(id1, id2)
        self.assertNotEqual(
            vector_engine._get_chunked_corpus_path("A_B", "C"),
            vector_engine._get_chunked_corpus_path("A", "B_C"),
        )


if __name__ == "__main__":
    unittest.main()
