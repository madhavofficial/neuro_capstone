import os
import re
import json
import hashlib
import logging
import tempfile
import threading
import uuid
import weakref
from collections import OrderedDict
from contextlib import contextmanager
import numpy as np
import torch
import faiss

try:
    import fcntl
except ImportError:
    fcntl = None  # Windows fallback: in-process lock still applies

from sentence_transformers import SentenceTransformer, CrossEncoder

# Configure logging
logger = logging.getLogger(__name__)


class EmptyCorpusError(RuntimeError):
    """
    Raised when the chunked corpus for a target has zero chunks
    and there are no passages to embed or index.
    """
    pass

MODEL_NAME = "pritamdeka/S-PubMedBert-MS-MARCO"
RERANK_MODEL = "cross-encoder/ms-marco-TinyBERT-L-2-v2"

_BI_ENCODER = None
_CROSS_ENCODER = None
_INDEX = None
_METADATA = None
_CURRENT_TARGET = None  # To track which gene_variant is currently loaded
_MODEL_LOCK = threading.Lock()
_CACHE_LOCK = threading.Lock()
_TARGET_BUILD_LOCKS: "weakref.WeakValueDictionary[str, threading.RLock]" = weakref.WeakValueDictionary()
_THREAD_LOCK_STATE = threading.local()
MAX_CACHED_TARGETS = 16
_TARGET_CACHE: "OrderedDict[str, tuple]" = OrderedDict()  # target_id -> (index, metadata, corpus_digest)

from assemble_payload import DATA_DIR, canonical_target_id as _safe_target_id


@contextmanager
def _target_lock(target_id: str):
    """Acquire a re-entrant in-process weak-ref lock and a cross-process POSIX file lock."""
    with _CACHE_LOCK:
        tlock = _TARGET_BUILD_LOCKS.get(target_id)
        if tlock is None:
            tlock = threading.RLock()
            _TARGET_BUILD_LOCKS[target_id] = tlock

    depths = getattr(_THREAD_LOCK_STATE, "depths", None)
    if depths is None:
        depths = {}
        _THREAD_LOCK_STATE.depths = depths

    with tlock:
        depth = depths.get(target_id, 0)
        depths[target_id] = depth + 1
        lock_file = None
        try:
            if depth == 0 and fcntl is not None:
                lock_dir = os.path.join(_get_faiss_dir(), ".locks")
                os.makedirs(lock_dir, exist_ok=True)
                lock_path = os.path.join(lock_dir, f"{target_id}.lock")
                lock_file = open(lock_path, "a+")
                fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
            yield
        finally:
            if lock_file is not None:
                try:
                    fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
                finally:
                    lock_file.close()
            new_depth = depths.get(target_id, 1) - 1
            if new_depth <= 0:
                depths.pop(target_id, None)
            else:
                depths[target_id] = new_depth


@contextmanager
def target_lock(gene: str, variant: str):
    """Public per-target lock for serializing fetch -> chunk -> index -> retrieve."""
    tid = _safe_target_id(gene, variant)
    with _target_lock(tid):
        yield


def _corpus_digest(corpus) -> str:
    canonical = json.dumps(corpus, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(canonical).hexdigest()


def _atomic_write_json(path: str, payload) -> None:
    base_dir = os.path.dirname(path) or "."
    os.makedirs(base_dir, exist_ok=True)
    fd, tmp_path = tempfile.mkstemp(dir=base_dir, suffix=".json.tmp")
    os.close(fd)
    try:
        with open(tmp_path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2)
        os.replace(tmp_path, path)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise


def _put_cached_target(target_id: str, index, metadata, corpus_digest: str) -> None:
    """Insert or refresh target in bounded LRU cache (caller must hold _CACHE_LOCK)."""
    global _INDEX, _METADATA, _CURRENT_TARGET
    _TARGET_CACHE[target_id] = (index, metadata, corpus_digest)
    _TARGET_CACHE.move_to_end(target_id)
    while len(_TARGET_CACHE) > MAX_CACHED_TARGETS:
        _TARGET_CACHE.popitem(last=False)
    _INDEX = index
    _METADATA = metadata
    _CURRENT_TARGET = target_id

TOP_K_RETRIEVAL = 100   # bi-encoder candidate pool (wider recall net)
TOP_K_FINAL     = 5     # maximum number of distinct papers kept in payload

def _get_faiss_dir():
    path = os.path.join(DATA_DIR, "faiss")
    os.makedirs(path, exist_ok=True)
    return path

def _get_paths(gene, variant):
    base_dir = _get_faiss_dir()
    prefix = _safe_target_id(gene, variant)
    return {
        "embeddings": os.path.join(base_dir, f"{prefix}_embeddings.npy"),
        "index": os.path.join(base_dir, f"{prefix}_index.bin"),
        "metadata": os.path.join(base_dir, f"{prefix}_metadata.json"),
        "manifest": os.path.join(base_dir, f"{prefix}_manifest.json"),
    }

def _select_device():
    if torch.cuda.is_available():
        return "cuda"
    if hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
        return "mps"
    return "cpu"

def load_models():
    device = _select_device()
    logger.info(f"Loading Models on device: {device}")
    bi_encoder = SentenceTransformer(MODEL_NAME, device=device)
    cross_encoder = CrossEncoder(RERANK_MODEL, device=device)
    return bi_encoder, cross_encoder

def get_models():
    global _BI_ENCODER, _CROSS_ENCODER
    if _BI_ENCODER is None or _CROSS_ENCODER is None:
        with _MODEL_LOCK:
            if _BI_ENCODER is None or _CROSS_ENCODER is None:
                _BI_ENCODER, _CROSS_ENCODER = load_models()
    return _BI_ENCODER, _CROSS_ENCODER

def _get_chunked_corpus_path(gene, variant):
    prefix = _safe_target_id(gene, variant)
    return os.path.join(DATA_DIR, "literature", f"{prefix}_chunked_corpus.json")

def load_corpus(gene, variant):
    data_path = _get_chunked_corpus_path(gene, variant)
    if not os.path.isfile(data_path):
        raise FileNotFoundError(
            f"Chunked corpus not found: {data_path}. "
            "Run literature fetch/chunking for the requested gene and variant."
        )

    with open(data_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    return data

def create_embeddings(bi_encoder, corpus):
    texts = [item["chunk"] for item in corpus]
    logger.info(f"Creating embeddings for {len(texts)} chunks...")
    embeddings = bi_encoder.encode(
        texts,
        batch_size=32,
        show_progress_bar=True,
        normalize_embeddings=True
    )
    return embeddings

def save_embeddings(gene, variant, embeddings, corpus):
    paths = _get_paths(gene, variant)
    base_dir = os.path.dirname(paths["embeddings"]) or "."

    # Atomic .npy write
    fd, tmp_npy = tempfile.mkstemp(dir=base_dir, suffix=".npy.tmp")
    os.close(fd)
    try:
        with open(tmp_npy, "wb") as f:
            np.save(f, embeddings)
        os.replace(tmp_npy, paths["embeddings"])
    except Exception:
        if os.path.exists(tmp_npy):
            os.remove(tmp_npy)
        raise

    # Atomic metadata JSON write
    _atomic_write_json(paths["metadata"], corpus)

    logger.info(f"Saved embeddings and metadata for {gene} {variant}")

def build_faiss_index(gene, variant, embeddings):
    paths = _get_paths(gene, variant)

    if embeddings.ndim < 2 or embeddings.shape[0] == 0:
        raise EmptyCorpusError(
            f"Cannot build FAISS index for {gene} {variant}: "
            f"embeddings array is empty (shape={embeddings.shape}). "
            "This usually means the literature corpus has 0 valid chunks. "
            "Re-run after the literature fetch succeeds."
        )

    dim = embeddings.shape[1]
    index = faiss.IndexFlatIP(dim)  # cosine similarity
    index.add(embeddings)

    base_dir = os.path.dirname(paths["index"]) or "."
    fd, tmp_idx = tempfile.mkstemp(dir=base_dir, suffix=".bin.tmp")
    os.close(fd)
    try:
        faiss.write_index(index, tmp_idx)
        os.replace(tmp_idx, paths["index"])
    except Exception:
        if os.path.exists(tmp_idx):
            os.remove(tmp_idx)
        raise

    logger.info(f"Built and saved FAISS index for {gene} {variant}")
    return index

def load_index_and_metadata(gene, variant):
    paths = _get_paths(gene, variant)
    if not os.path.exists(paths["index"]) or not os.path.exists(paths["metadata"]):
        raise FileNotFoundError(f"Index or metadata missing for {gene} {variant}")
        
    index = faiss.read_index(paths["index"])
    with open(paths["metadata"], "r") as f:
        metadata = json.load(f)
    return index, metadata

def get_index_and_metadata(gene, variant):
    global _INDEX, _METADATA, _CURRENT_TARGET
    target_id = _safe_target_id(gene, variant)

    with _CACHE_LOCK:
        cached = _TARGET_CACHE.get(target_id)
        if cached is not None:
            index, metadata, _ = cached
            _TARGET_CACHE.move_to_end(target_id)
            _INDEX, _METADATA, _CURRENT_TARGET = index, metadata, target_id
            return index, metadata

        if _INDEX is not None and _METADATA is not None and _CURRENT_TARGET == target_id:
            return _INDEX, _METADATA

    with _target_lock(target_id):
        with _CACHE_LOCK:
            cached = _TARGET_CACHE.get(target_id)
            if cached is not None:
                index, metadata, _ = cached
                _TARGET_CACHE.move_to_end(target_id)
                _INDEX, _METADATA, _CURRENT_TARGET = index, metadata, target_id
                return index, metadata

        logger.info(f"Loading index and metadata for {target_id}...")
        index, metadata = load_index_and_metadata(gene, variant)
        digest = _corpus_digest(metadata)
        with _CACHE_LOCK:
            _put_cached_target(target_id, index, metadata, digest)
        return index, metadata

def retrieve_candidates(query, bi_encoder, index, metadata):
    if index.ntotal == 0 or not metadata:
        logger.warning("FAISS index is empty — no candidates to retrieve.")
        return []

    query_embedding = bi_encoder.encode(
        [query],
        normalize_embeddings=True
    )

    if query_embedding.ndim != 2 or query_embedding.shape[1] != index.d:
        raise ValueError(
            f"Query embedding dimension ({query_embedding.shape}) does not match FAISS index dimension ({index.d})."
        )

    scores, indices = index.search(query_embedding, min(TOP_K_RETRIEVAL, index.ntotal))
    results = []

    for idx, score in zip(indices[0], scores[0]):
        if idx < 0 or idx >= len(metadata):
            continue

        item = metadata[idx]
        results.append({
            "chunk_id": item["chunk_id"],
            "pmid": item["pmid"],
            "title": item["title"],
            "chunk": item["chunk"],
            "score": float(score)
        })

    return results

KEYWORD_BOOST_SCORE = 2.0  # Score boost applied when a chunk contains an exact variant alias


def _normalized_text(value):
    """Return a stable fingerprint for comparing passage text."""
    return " ".join(str(value or "").casefold().split())


def _source_key(item):
    """Identify a paper, preferring PMID and safely handling incomplete metadata."""
    pmid = str(item.get("pmid") or "").strip()
    if pmid:
        return f"pmid:{pmid}"

    title = _normalized_text(item.get("title"))
    if title:
        return f"title:{title}"

    # With no source metadata, do not collapse unrelated passages merely because
    # their metadata is incomplete. Exact passage duplicates are handled below.
    return None


def select_distinct_evidence(ranked_results, limit=TOP_K_FINAL):
    """Keep the highest-ranked passage from each paper and remove text duplicates.

    Abstracts are chunked with overlap, so independently scoring chunks from the
    same paper tend to occupy every top slot.  This selection happens *after*
    cross-encoder ranking: therefore it preserves the best available passage for
    each publication while returning at most ``limit`` distinct literature sources.
    """
    if limit <= 0:
        return []

    selected = []
    seen_sources = set()
    seen_texts = set()

    for item in ranked_results:
        text_key = _normalized_text(item.get("chunk"))
        if text_key and text_key in seen_texts:
            continue

        source_key = _source_key(item)
        if source_key and source_key in seen_sources:
            continue

        selected.append(item)
        if text_key:
            seen_texts.add(text_key)
        if source_key:
            seen_sources.add(source_key)
        if len(selected) >= limit:
            break

    return selected


def rerank(query, candidates, cross_encoder, keyword_boost_hints=None):
    """
    Reranks candidates using the cross-encoder.

    Keyword Safety Net: if the cross-encoder returns a negative score for a chunk
    that contains any of the variant alias strings (e.g. 'A53T', 'Ala53Thr'),
    a KEYWORD_BOOST_SCORE is added to prevent high-relevance mutation-specific
    papers from being discarded due to biophysical-math/literature vocabulary mismatch.

    Args:
        query: The search query string
        candidates: List of candidate chunks (dicts with 'chunk' key)
        cross_encoder: CrossEncoder model instance
        keyword_boost_hints: Optional list of variant alias strings (e.g. ['A53T', 'Ala53Thr'])

    Returns:
        Up to Top-K reranked results sorted by final score (descending), with
        no more than one passage from each paper.
    """
    if not candidates:
        return []

    boost_aliases = [str(a).strip() for a in (keyword_boost_hints or []) if str(a or "").strip()]
    alias_patterns = []
    for alias in boost_aliases:
        # Match 3-letter variants with optional arrow/hyphen/to separators (e.g. Val7-->Glu, Val7->Glu, Val7 to Glu)
        m3 = re.fullmatch(r"(?:p\.)?([A-Za-z]{3})(\d+)([A-Za-z]{3})", alias)
        if m3:
            w3, pos_s, mut3 = m3.groups()
            alias_patterns.append(
                re.compile(
                    rf"(?<![A-Za-z0-9])(?:p\.)?{re.escape(w3)}[- ]?{re.escape(pos_s)}(?:-->|->|→|-|\s+to\s+)?{re.escape(mut3)}(?![A-Za-z0-9])",
                    flags=re.IGNORECASE,
                )
            )
        else:
            alias_patterns.append(
                re.compile(rf"(?<![A-Za-z0-9]){re.escape(alias)}(?![A-Za-z0-9])", flags=re.IGNORECASE)
            )

    pairs = [
        (
            query,
            f"{item['title']}. {item['chunk']}" if item.get("title") else item["chunk"],
        )
        for item in candidates
    ]
    scores = [float(s) for s in cross_encoder.predict(pairs)]

    matches = [
        bool(
            alias_patterns
            and any(
                pat.search(f"{item.get('title', '')} {item.get('chunk', '')}")
                for pat in alias_patterns
            )
        )
        for item in candidates
    ]

    # Cap any boost applied to negative-scored chunks so a boosted negative chunk
    # can NEVER outrank a positive-scored chunk (matching or non-matching), while
    # preserving strict relative ordering among boosted negative chunks.
    min_positive = min((s for s in scores if s > 0), default=None)
    max_neg_match = max((s for s, m in zip(scores, matches) if s < 0 and m), default=None)
    if min_positive is not None and max_neg_match is not None:
        neg_boost = max(0.0, min(KEYWORD_BOOST_SCORE, (min_positive - 1e-4) - max_neg_match))
    else:
        neg_boost = KEYWORD_BOOST_SCORE

    for i, item in enumerate(candidates):
        raw_score = scores[i]
        if matches[i]:
            applied_boost = neg_boost if raw_score < 0 else KEYWORD_BOOST_SCORE
            logger.debug(
                f"Keyword boost applied for chunk {item.get('chunk_id', '?')} "
                f"(raw={raw_score:.3f}, boost={applied_boost:.3f}, aliases={boost_aliases})"
            )
            raw_score += applied_boost

        item["rerank_score"] = raw_score

    sorted_results = sorted(
        candidates,
        key=lambda x: x["rerank_score"],
        reverse=True
    )

    return select_distinct_evidence(sorted_results)

def retrieve_evidence(gene, variant, query, keyword_boost_hints=None):
    """
    Retrieve and rerank evidence for a specific gene and variant target.

    Args:
        gene: Gene symbol (e.g. 'SNCA')
        variant: Variant code (e.g. 'A53T')
        query: The search query string from nlp_formation
        keyword_boost_hints: Optional list of variant alias strings for the
            keyword safety-net score boost (passed through to rerank).

    Returns:
        Top-K reranked result dicts with 'rerank_score' key.
    """
    bi_encoder, cross_encoder = get_models()
    index, metadata = get_index_and_metadata(gene, variant)
    candidates = retrieve_candidates(query, bi_encoder, index, metadata)
    final_results = rerank(query, candidates, cross_encoder, keyword_boost_hints=keyword_boost_hints)
    return final_results

def _write_manifest(gene, variant, corpus_digest: str, chunk_count: int, index_dim: int) -> None:
    """Atomically publish generation manifest ONLY after both metadata and FAISS index are ready."""
    paths = _get_paths(gene, variant)
    manifest = {
        "model_name": MODEL_NAME,
        "corpus_sha256": corpus_digest,
        "chunk_count": chunk_count,
        "index_dim": int(index_dim),
        "generation": uuid.uuid4().hex,
    }
    _atomic_write_json(paths["manifest"], manifest)


def _load_matching_cached_index(gene, variant, corpus, corpus_digest: str):
    """Return (index, metadata) from disk only if the committed generation manifest,
    encoder identity, corpus digest, index dimensions, and metadata all match."""
    paths = _get_paths(gene, variant)
    if not (
        os.path.isfile(paths["manifest"])
        and os.path.isfile(paths["index"])
        and os.path.isfile(paths["metadata"])
    ):
        return None
    try:
        with open(paths["manifest"], "r", encoding="utf-8") as f:
            manifest = json.load(f)
        if (
            not isinstance(manifest, dict)
            or manifest.get("model_name") != MODEL_NAME
            or manifest.get("corpus_sha256") != corpus_digest
            or manifest.get("chunk_count") != len(corpus)
        ):
            return None
        index, metadata = load_index_and_metadata(gene, variant)
        if (
            index.ntotal == len(corpus)
            and index.d == manifest.get("index_dim")
            and metadata == corpus
        ):
            return index, metadata
    except Exception:
        return None
    return None


def setup_pipeline(gene, variant, force_rebuild: bool = False):
    """
    Builds or reuses the vector store for a target gene and variant.
    Serialized per target (in-process + POSIX file lock) across corpus load and artifact commit.
    Publishes a generation manifest only after embeddings, metadata, and FAISS index are ready.

    Raises:
        EmptyCorpusError: If the corpus has 0 chunks (literature fetch failed).
        FileNotFoundError: If the chunked corpus file does not exist.
    """
    target_id = _safe_target_id(gene, variant)

    with _target_lock(target_id):
        corpus = load_corpus(gene, variant)

        if not corpus:
            raise EmptyCorpusError(
                f"Chunked corpus for {gene} {variant} contains 0 chunks; "
                "no literature passages were retrieved."
            )

        digest = _corpus_digest(corpus)

        if not force_rebuild:
            with _CACHE_LOCK:
                cached = _TARGET_CACHE.get(target_id)
                if cached is not None:
                    idx, meta, cached_digest = cached
                    if cached_digest == digest and idx.ntotal == len(corpus) and meta == corpus:
                        _put_cached_target(target_id, idx, meta, digest)
                        logger.info(f"Reusing in-memory FAISS index for {gene} {variant} ({len(corpus)} chunks)")
                        return

            disk_cached = _load_matching_cached_index(gene, variant, corpus, digest)
            if disk_cached is not None:
                index, metadata = disk_cached
                with _CACHE_LOCK:
                    _put_cached_target(target_id, index, metadata, digest)
                logger.info(f"Reusing cached on-disk FAISS index for {gene} {variant} ({len(corpus)} chunks)")
                return

        bi_encoder, _ = get_models()

        embeddings = create_embeddings(bi_encoder, corpus)
        save_embeddings(gene, variant, embeddings, corpus)

        index = build_faiss_index(gene, variant, embeddings)
        _write_manifest(gene, variant, digest, len(corpus), index.d)
        with _CACHE_LOCK:
            _put_cached_target(target_id, index, corpus, digest)
        logger.info(f"Setup complete for {gene} {variant}")




