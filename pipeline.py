from __future__ import annotations

import argparse
import html

import json
import os
import re
import sys
import threading
import time
from dataclasses import dataclass
from typing import Iterable, Optional, Tuple

PROJECT_ROOT = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DATA_DIR = os.path.join(PROJECT_ROOT, "data")
DEFAULT_LITERATURE_DIR = os.path.join(DEFAULT_DATA_DIR, "literature")
DEFAULT_ANALYSIS_DIR = os.path.join(DEFAULT_DATA_DIR, "analysis")
DEFAULT_STRUCTURE_DIR = os.path.join(DEFAULT_DATA_DIR, "structure")


@dataclass(frozen=True)
class Target:
    gene: str
    variant: Optional[str] = None


def _ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def _parse_batch_line(line: str) -> Optional[Target]:
    stripped = line.strip()
    if not stripped or stripped.startswith("#"):
        return None

    # Allow comma-separated or whitespace-separated formats:
    #   SNCA A53T
    #   SNCA,A53T
    #   SNCA
    tokens = [t for t in stripped.replace(",", " ").split() if t]
    if not tokens:
        return None

    if len(tokens) == 1:
        return Target(gene=tokens[0], variant=None)

    return Target(gene=tokens[0], variant=tokens[1])


def load_targets(batch_file: Optional[str], gene: Optional[str], variant: Optional[str]) -> list[Target]:
    if batch_file:
        with open(batch_file, "r") as f:
            targets: list[Target] = []
            for line in f:
                target = _parse_batch_line(line)
                if target:
                    targets.append(target)
        return targets

    if not gene:
        raise ValueError("gene is required unless --batch is provided")

    return [Target(gene=gene, variant=variant)]


def save_physics_json(pdb_path: str, variant: str, physics_data: dict, out_dir: Optional[str]) -> str:
    base_name = os.path.basename(pdb_path).replace(".pdb", "")
    filename = f"{base_name}_{variant}_physics.json"

    if out_dir:
        _ensure_dir(out_dir)
        out_path = os.path.join(out_dir, filename)
    else:
        out_path = os.path.join(os.path.dirname(pdb_path), filename)

    with open(out_path, "w") as f:
        json.dump(physics_data, f, indent=4)

    return out_path


def _require_literature_runtime() -> None:
    try:
        import requests  # noqa: F401
        from bs4 import BeautifulSoup  # noqa: F401
        from transformers import AutoTokenizer  # noqa: F401
    except ModuleNotFoundError as e:
        raise RuntimeError(
            "Literature stage dependencies are missing. "
            "Please ensure they are in your requirements.txt and installed: "
            "`requests`, `beautifulsoup4`, `transformers` "
            f"(original error: {e})"
        )


def _clean_literature_text(text: str | None) -> str:
    if not text:
        return ""

    from bs4 import BeautifulSoup

    cleaned = html.unescape(text)
    cleaned = BeautifulSoup(cleaned, "html.parser").get_text(" ", strip=True)
    return cleaned.strip()


def _literature_query(
    gene: str,
    variant: str,
    aliases: Optional[Iterable[str]] = None,
) -> str:
    """Neutral variant-level literature query without directional pathogenicity bias.

    Expands to an OR clause across mature-chain / isoform aliases when provided
    (e.g. ``"SOD1" AND ("V8E" OR "V7E")``).
    """
    terms: list[str] = []
    seen: set[str] = set()
    for raw in [variant, *(list(aliases or ()))]:
        tok = str(raw or "").strip()
        if not tok:
            continue
        key = tok.upper()
        if key not in seen:
            seen.add(key)
            terms.append(tok)
        if len(terms) >= 6:
            break
    if len(terms) <= 1:
        return f'"{gene}" AND "{variant}"'
    variant_clause = " OR ".join(f'"{t}"' for t in terms)
    return f'"{gene}" AND ({variant_clause})'


def extract_variant_aliases(
    context_data: Optional[dict],
    variant: Optional[str] = None,
) -> list[str]:
    """Extract canonical + mature-chain + isoform 1-letter protein aliases from context."""
    aliases: list[str] = []
    seen: set[str] = set()

    def _add(val: object) -> None:
        tok = str(val or "").strip()
        if tok and tok.upper() not in seen:
            seen.add(tok.upper())
            aliases.append(tok)

    if variant:
        _add(variant)
    if not isinstance(context_data, dict):
        return aliases

    va = context_data.get("variant_aliases")
    if isinstance(va, dict):
        for key in ("mature_chain_aliases", "isoform_aliases", "all_aliases"):
            vals = va.get(key)
            if isinstance(vals, list):
                for item in vals:
                    _add(item)
    elif isinstance(va, list):
        for item in va:
            _add(item)
    return aliases


def extract_uniprot_citation_pmids(context_data: Optional[dict]) -> list[str]:
    """Extract normalized bare-digit PMIDs from clinical_context.uniprot_variant."""
    if not isinstance(context_data, dict):
        return []
    uvar = context_data.get("uniprot_variant")
    if not isinstance(uvar, dict):
        vsc = context_data.get("variant_specific_context")
        if isinstance(vsc, dict):
            uvar = vsc.get("uniprot_variant")
    if not isinstance(uvar, dict) or uvar.get("variant_match") is not True:
        return []
    raw_pmids = uvar.get("pmids")
    if not isinstance(raw_pmids, list):
        return []

    pmids: list[str] = []
    seen: set[str] = set()
    for raw in raw_pmids:
        match = re.fullmatch(r"(?:PMID:?\s*)?(\d{4,10})", str(raw or "").strip(), flags=re.IGNORECASE)
        if not match:
            continue
        pmid = match.group(1)
        if pmid not in seen:
            seen.add(pmid)
            pmids.append(pmid)
    return pmids


def extract_context_citation_pmids(context_data: Optional[dict]) -> list[str]:
    """Combine deduplicated exact-variant PMIDs from UniProt VAR_* and dbSNP."""
    pmids: list[str] = []
    seen: set[str] = set()
    for pmid in (*extract_uniprot_citation_pmids(context_data), *extract_dbsnp_citation_pmids(context_data)):
        if pmid not in seen:
            seen.add(pmid)
            pmids.append(pmid)
    return pmids


def extract_dbsnp_citation_pmids(context_data: Optional[dict]) -> list[str]:
    """Extract normalized bare-digit PMIDs from clinical_context.dbsnp citations."""
    if not isinstance(context_data, dict):
        return []
    dbsnp = context_data.get("dbsnp")
    if not isinstance(dbsnp, dict):
        return []

    raw_lists: list[object] = []
    dbsnp_data = dbsnp.get("dbsnp_data")
    if isinstance(dbsnp_data, dict) and isinstance(dbsnp_data.get("citations"), list):
        raw_lists.append(dbsnp_data["citations"])
    if isinstance(dbsnp.get("citations"), list):
        raw_lists.append(dbsnp["citations"])

    pmids: list[str] = []
    seen: set[str] = set()
    for items in raw_lists:
        for raw in items:
            match = re.fullmatch(r"(?:PMID:?\s*)?(\d{4,9})", str(raw or "").strip(), flags=re.IGNORECASE)
            if not match:
                continue
            pmid = match.group(1)
            if pmid not in seen:
                seen.add(pmid)
                pmids.append(pmid)
    return pmids


def fetch_papers_by_pmids(
    pmids: Iterable[str],
    *,
    seen: Optional[set[str]] = None,
    max_papers: Optional[int] = None,
    batch_size: int = 25,
) -> list[dict]:
    """Fetch paper titles and abstracts for explicit PMIDs from Europe PMC.

    Papers without both a title and an abstract are skipped so bare PMIDs
    never enter the corpus without text for the encoders.
    """
    import requests

    already_seen = set(seen or ())
    pending = [
        str(pmid).strip()
        for pmid in pmids
        if str(pmid).strip() and str(pmid).strip() not in already_seen
    ]
    if max_papers is not None:
        pending = pending[:max_papers]
    if not pending:
        return []

    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    fetched: list[dict] = []
    for start in range(0, len(pending), batch_size):
        batch = pending[start : start + batch_size]
        query = " OR ".join(f"EXT_ID:{pmid}" for pmid in batch)
        params = {
            "query": query,
            "format": "json",
            "pageSize": len(batch),
            "resultType": "core",
        }
        data = None
        for attempt in range(2):
            try:
                response = requests.get(url, params=params, timeout=30)
                response.raise_for_status()
                data = response.json()
                break
            except (requests.RequestException, ValueError):
                if attempt == 0:
                    time.sleep(1)
        if not isinstance(data, dict):
            continue
        results = data.get("resultList", {}).get("result", [])
        if not isinstance(results, list):
            continue
        for item in results:
            if not isinstance(item, dict):
                continue
            final_id = str(item.get("pmid") or item.get("id") or "").strip()
            if not final_id or final_id in already_seen:
                continue
            title = _clean_literature_text(item.get("title"))
            abstract = _clean_literature_text(item.get("abstractText"))
            if not title or not abstract:
                continue
            fetched.append(
                {
                    "pmid": final_id,
                    "title": title,
                    "abstract": abstract,
                    "source": "dbsnp_citation",
                }
            )
            already_seen.add(final_id)
    return fetched


def fetch_literature_json(
    gene: str,
    variant: str,
    *,
    literature_dir: str = DEFAULT_LITERATURE_DIR,
    max_papers: int = 100,
    extra_pmids: Optional[Iterable[str]] = None,
    variant_aliases: Optional[Iterable[str]] = None,
) -> str:
    import requests

    _require_literature_runtime()
    _ensure_dir(literature_dir)

    from assemble_payload import canonical_target_id

    query = _literature_query(gene, variant, aliases=variant_aliases)
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    target_id = canonical_target_id(gene, variant)
    output_path = os.path.join(literature_dir, f"{target_id}_corpus.json")

    cached_papers: list[dict] = []
    if os.path.exists(output_path):
        try:
            with open(output_path, "r", encoding="utf-8") as cached_file:
                loaded = json.load(cached_file)
            if isinstance(loaded, list):
                cached_papers = loaded
        except Exception:
            cached_papers = []

    papers: list[dict] = list(cached_papers)
    seen: set[str] = {
        str(p.get("pmid", "")).strip()
        for p in papers
        if isinstance(p, dict) and str(p.get("pmid", "")).strip()
    }
    cursor = "*"
    last_fetch_error: Optional[Exception] = None

    while len(papers) < max_papers:
        params = {
            "query": query,
            "format": "json",
            "pageSize": 50,
            "resultType": "core",
            "cursorMark": cursor,
        }

        data = None
        for attempt in range(3):
            try:
                time.sleep(1)
                response = requests.get(url, params=params, timeout=45)
                response.raise_for_status()
                data = response.json()
                break
            except (requests.RequestException, ValueError) as e:
                last_fetch_error = e
                if attempt == 2:
                    break
                time.sleep(2 ** attempt)

        if data is None:
            break

        if not isinstance(data, dict):
            break

        results = (data or {}).get("resultList", {}).get("result", [])
        if not results:
            break

        for item in results:
            pmid = item.get("pmid")
            paper_id = item.get("id")
            if paper_id and str(paper_id).startswith("PPR"):
                continue

            final_id = str(pmid or paper_id or "").strip()
            if not final_id or final_id in seen:
                continue

            title = _clean_literature_text(item.get("title"))
            abstract = _clean_literature_text(item.get("abstractText"))
            if not title or not abstract:
                continue

            papers.append(
                {
                    "pmid": final_id,
                    "title": title,
                    "abstract": abstract,
                }
            )
            seen.add(final_id)
            if len(papers) >= max_papers:
                break

        next_cursor = (data or {}).get("nextCursorMark")
        if not next_cursor or next_cursor == cursor:
            break
        cursor = next_cursor

    if extra_pmids:
        dbsnp_papers = fetch_papers_by_pmids(extra_pmids, seen=seen)
        for paper in dbsnp_papers:
            papers.append(paper)
            seen.add(paper["pmid"])

    if not papers and cached_papers:
        print(
            f"[WARN]  Europe PMC unavailable for {gene} {variant}; "
            f"using cached corpus with {len(cached_papers)} papers."
        )
        return output_path

    import tempfile

    base_dir = os.path.dirname(output_path) or "."
    fd, tmp_path = tempfile.mkstemp(dir=base_dir, suffix=".json.tmp")
    os.close(fd)
    try:
        with open(tmp_path, "w", encoding="utf-8") as f:
            json.dump(papers, f, indent=4, ensure_ascii=False)
        os.replace(tmp_path, output_path)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise

    if last_fetch_error is not None:
        print(
            f"[WARN]  Europe PMC fetch interrupted for {gene} {variant}: {last_fetch_error}. "
            f"Continuing with {len(papers)} papers."
        )

    return output_path


def _chunk_by_tokens_offsets(text: str, tokenizer, chunk_size: int = 400, overlap: int = 80) -> list[str]:
    encoded = tokenizer(
        text,
        add_special_tokens=False,
        return_offsets_mapping=True,
    )
    input_ids = encoded["input_ids"]
    offsets = encoded["offset_mapping"]

    if not input_ids:
        return []

    chunks: list[str] = []
    step = chunk_size - overlap
    for i in range(0, len(input_ids), step):
        window_offsets = offsets[i : i + chunk_size]
        if not window_offsets:
            continue
        start_char = window_offsets[0][0]
        end_char = window_offsets[-1][1]
        chunk_text = text[start_char:end_char]
        chunks.append(chunk_text)
        if i + chunk_size >= len(input_ids):
            break
    return chunks


def _chunk_by_words(text: str, chunk_size: int = 400, overlap: int = 80) -> list[str]:
    words = text.split()
    if not words:
        return []

    chunks: list[str] = []
    step = max(1, chunk_size - overlap)
    for i in range(0, len(words), step):
        chunk_words = words[i : i + chunk_size]
        if not chunk_words:
            continue
        chunks.append(" ".join(chunk_words))
        if i + chunk_size >= len(words):
            break
    return chunks


_TOKENIZER_CACHE = None
_TOKENIZER_LOCK = threading.Lock()

def process_literature_json(gene: str, variant: str, *, literature_dir: str = DEFAULT_LITERATURE_DIR) -> str:
    from transformers import AutoTokenizer

    _require_literature_runtime()
    _ensure_dir(literature_dir)

    from assemble_payload import canonical_target_id

    target_id = canonical_target_id(gene, variant)
    input_path = os.path.join(literature_dir, f"{target_id}_corpus.json")
    if not os.path.exists(input_path):
        raise RuntimeError(f"Literature corpus not found: {input_path}")

    with open(input_path, "r", encoding="utf-8") as f:
        papers = json.load(f)

    global _TOKENIZER_CACHE
    tokenizer = None
    try:
        with _TOKENIZER_LOCK:
            if _TOKENIZER_CACHE is None:
                _TOKENIZER_CACHE = AutoTokenizer.from_pretrained("pritamdeka/S-PubMedBert-MS-MARCO", use_fast=True)
            tokenizer = _TOKENIZER_CACHE
        if not tokenizer.is_fast:
            tokenizer = None
    except Exception:
        tokenizer = None

    chunked_data: list[dict] = []
    for paper in papers:
        pmid = paper.get("pmid")
        title = str(paper.get("title", "")).replace("\n", " ").strip()
        abstract = str(paper.get("abstract", "")).replace("\n", " ").strip()
        if not pmid or not abstract:
            continue

        chunks = _chunk_by_tokens_offsets(abstract, tokenizer) if tokenizer else _chunk_by_words(abstract)
        for i, chunk in enumerate(chunks):
            token_count = len(tokenizer.encode(chunk, add_special_tokens=False)) if tokenizer else len(chunk.split())
            if token_count < 40 and len(chunks) > 1:
                continue
            chunked_data.append(
                {
                    "chunk_id": f"{pmid}_{i}",
                    "pmid": pmid,
                    "title": title,
                    "chunk": chunk,
                }
            )

    import tempfile

    output_path = os.path.join(literature_dir, f"{target_id}_chunked_corpus.json")
    fd, tmp_path = tempfile.mkstemp(dir=literature_dir, suffix=".json.tmp")
    os.close(fd)
    try:
        with open(tmp_path, "w", encoding="utf-8") as f:
            json.dump(chunked_data, f, indent=4, ensure_ascii=False)
        os.replace(tmp_path, output_path)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise
    return output_path


def run_pipeline(
    gene: str,
    variant: Optional[str],
    *,
    uniprot_id: Optional[str] = None,
    manual_sequence: Optional[str] = None,
    chain_id: Optional[str] = None,
    run_structure: bool = True,
    run_context: bool = True,
    run_analysis: bool = True,
    run_fetch_literature: bool = True,
    run_process_literature: bool = True,
    literature_dir: str = DEFAULT_LITERATURE_DIR,
    analysis_out_dir: Optional[str] = None,
) -> Tuple[Optional[str], Optional[dict], Optional[str]]:
    """Runs structure -> context -> physics analysis.

    Returns (pdb_path, context_dict, physics_json_path).
    """

    pdb_path: Optional[str] = None
    context_data: Optional[dict] = None
    physics_json_path: Optional[str] = None

    if run_structure:
        try:
            from fetch_structure import get_last_structure_error, get_structure
        except ModuleNotFoundError as e:
            raise RuntimeError(
                "Structure step import failed. This usually means you're running the pipeline with a Python "
                "interpreter that doesn't have the project dependencies installed. "
                "If you have a venv, try: `source .venv/bin/activate` (Linux/macOS) "
                "or `.\\.venv\\Scripts\\Activate.ps1` (Windows PowerShell) then rerun with `python pipeline.py ...` "
                "(or run `./.venv/bin/python pipeline.py ...`). "
                f"Original error: {e}"
            )

        pdb_path = get_structure(
            gene,
            uniprot_id_arg=uniprot_id,
            manual_sequence=manual_sequence,
            # Mutation is handled virtually during analysis; keep structure WT/canonical.
            variant_tag=None,
        )
        if not pdb_path:
            reason = get_last_structure_error()
            detail = f": {reason}" if reason else ""
            raise RuntimeError(f"Structure step failed for {gene}{' ' + variant if variant else ''}{detail}")

    if run_context:
        try:
            from fetch_context import fetch_all_context
        except ModuleNotFoundError as e:
            raise RuntimeError(
                "Context step import failed. This usually means you're running the pipeline with a Python "
                "interpreter that doesn't have the project dependencies installed. "
                "If you have a venv, try: `source .venv/bin/activate` (Linux/macOS) "
                "or `.\\.venv\\Scripts\\Activate.ps1` (Windows PowerShell) then rerun with `python pipeline.py ...` "
                "(or run `./.venv/bin/python pipeline.py ...`). "
                f"Original error: {e}"
            )

        context_data = fetch_all_context(gene, variant)
        if context_data is None:
            raise RuntimeError(f"Context step failed for {gene}{' ' + variant if variant else ''}")

    if run_analysis:
        if not variant:
            raise ValueError("--variant is required to run physics analysis")
        if not pdb_path:
            raise RuntimeError("No PDB available for analysis step")

        try:
            from analyze_structure import calculate_physics_metrics
        except ModuleNotFoundError as e:
            raise RuntimeError(
                "Analysis step import failed. If the error mentions `Bio`/Biopython, you're likely not using the venv. "
                "Try: `source .venv/bin/activate` (Linux/macOS) "
                "or `.\\.venv\\Scripts\\Activate.ps1` (Windows PowerShell) then rerun with `python pipeline.py ...` "
                "(or run `./.venv/bin/python pipeline.py ...`). "
                f"Original error: {e}"
            )

        physics_data = calculate_physics_metrics(pdb_path, variant, chain_id=chain_id)
        if not physics_data:
            raise RuntimeError(f"Analysis step failed for {gene} {variant}")

        from benchmark.thermompnn_s669 import score_monomer_ddg

        ddg_result = score_monomer_ddg(pdb_path, variant, chain_id)
        physics_data["thermompnn_status"] = ddg_result["status"]
        if ddg_result["monomer_ddg"] is not None:
            physics_data["monomer_ddg"] = ddg_result["monomer_ddg"]
        elif ddg_result["error"]:
            physics_data["thermompnn_error"] = ddg_result["error"]

        physics_json_path = save_physics_json(pdb_path, variant, physics_data, analysis_out_dir)
    elif variant:
        # A rerun may intentionally skip structure/physics computation while
        # still assembling a payload from previously generated artifacts.
        # Preserve that existing physics input instead of silently reporting
        # the physics engine as unavailable.
        candidate_paths = []
        if analysis_out_dir:
            candidate_paths.append(
                os.path.join(analysis_out_dir, f"{gene}_{variant}_physics.json")
            )
        candidate_paths.extend([
            os.path.join(DEFAULT_ANALYSIS_DIR, f"{gene}_{variant}_physics.json"),
            os.path.join(DEFAULT_STRUCTURE_DIR, f"{gene}_{variant}_physics.json"),
        ])
        physics_json_path = next(
            (path for path in candidate_paths if os.path.exists(path)),
            None,
        )

    if run_fetch_literature or run_process_literature:
        if not variant:
            raise ValueError("--variant is required to run literature stages")

        citation_pmids = extract_context_citation_pmids(context_data)
        variant_aliases = extract_variant_aliases(context_data, variant)
        if run_fetch_literature and run_process_literature:
            fetch_literature_json(
                gene,
                variant,
                literature_dir=literature_dir,
                extra_pmids=citation_pmids,
                variant_aliases=variant_aliases,
            )
            process_literature_json(gene, variant, literature_dir=literature_dir)
        elif run_fetch_literature:
            fetch_literature_json(
                gene,
                variant,
                literature_dir=literature_dir,
                extra_pmids=citation_pmids,
                variant_aliases=variant_aliases,
            )
        elif run_process_literature:
            process_literature_json(gene, variant, literature_dir=literature_dir)

    return pdb_path, context_data, physics_json_path


def main(argv: Optional[Iterable[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="One-command pipeline: structure -> context -> physics analysis",
    )

    parser.add_argument("gene", nargs="?", help="Gene symbol (e.g., SNCA)")
    parser.add_argument("--variant", help="Variant code (e.g., A53T)", default=None)

    parser.add_argument(
        "--batch",
        help="Path to a batch file with one target per line: 'GENE VARIANT' or 'GENE,VARIANT' (variant optional)",
        default=None,
    )

    # Pass-through options to fetch_structure
    parser.add_argument("--id", dest="uniprot_id", help="Optional UniProt ID", default=None)
    parser.add_argument(
        "--seq",
        dest="manual_sequence",
        help="Manual WT/canonical sequence override for structure folding (used if AlphaFold is unavailable)",
        default=None,
    )

    # Analysis options
    parser.add_argument(
        "--chain",
        dest="chain_id",
        help="Chain ID to analyze (passed to analyze_structure; default: first chain)",
        default=None,
    )

    # Pipeline controls
    parser.add_argument("--no-structure", action="store_true", help="Skip structure step")
    parser.add_argument("--no-context", action="store_true", help="Skip context step")
    parser.add_argument("--no-analysis", action="store_true", help="Skip analysis step")
    parser.add_argument("--no-fetch-literature", action="store_true", help="Skip literature fetch JSON stage")
    parser.add_argument("--no-process-literature", action="store_true", help="Skip literature chunking JSON stage")
    parser.add_argument(
        "--literature-dir",
        help="Directory for literature JSON outputs",
        default=DEFAULT_LITERATURE_DIR,
    )
    parser.add_argument(
        "--analysis-out-dir",
        help="Where to save physics JSON output (default: <project_root>/data/analysis)",
        default=DEFAULT_ANALYSIS_DIR,
    )

    args = parser.parse_args(list(argv) if argv is not None else None)

    # --seq is allowed without --variant (WT folding override).

    try:
        targets = load_targets(args.batch, args.gene, args.variant)
    except Exception as e:
        print(f"[ERROR] Error: {e}")
        return 2

    failures: list[str] = []

    for target in targets:
        label = f"{target.gene}{' ' + target.variant if target.variant else ''}".strip()
        print(f"\n==============================\n PIPELINE TARGET: {label}\n==============================")
        try:
            effective_run_analysis = (not args.no_analysis) and bool(target.variant)
            if (not args.no_analysis) and (not target.variant):
                print("[INFO]  No variant provided for this target; skipping physics analysis.")
            effective_run_fetch_lit = (not args.no_fetch_literature) and bool(target.variant)
            effective_run_process_lit = (not args.no_process_literature) and bool(target.variant)
            if (not args.no_fetch_literature or not args.no_process_literature) and (not target.variant):
                print("[INFO]  No variant provided for this target; skipping literature stages.")

            pdb_path, _context, physics_json_path = run_pipeline(
                target.gene,
                target.variant,
                uniprot_id=args.uniprot_id,
                manual_sequence=args.manual_sequence,
                chain_id=args.chain_id,
                run_structure=not args.no_structure,
                run_context=not args.no_context,
                run_analysis=effective_run_analysis,
                run_fetch_literature=effective_run_fetch_lit,
                run_process_literature=effective_run_process_lit,
                literature_dir=args.literature_dir,
                analysis_out_dir=args.analysis_out_dir,
            )

            if pdb_path:
                print(f"[OK] Structure: {pdb_path}")
            if physics_json_path:
                print(f"[OK] Physics JSON: {physics_json_path}")

            # Automatically invoke NLP query generation if both gene and variant are present
            if target.gene and target.variant:
                try:
                    # Resolve clinical context before NLP query formation so disease
                    # terms and rsIDs feed directly into the retrieval query.
                    _clinical_ctx = _context or None
                    if _clinical_ctx is None:
                        _ctx_path = os.path.join(
                            "data", "context",
                            f"{target.gene}_{target.variant}_context.json"
                        )
                        if os.path.exists(_ctx_path):
                            try:
                                with open(_ctx_path, "r", encoding="utf-8") as _cf:
                                    _clinical_ctx = json.load(_cf)
                            except Exception:
                                pass

                    from nlp_formation import run_nlp_formation
                    print(f">> Generating NLP query for {target.gene} {target.variant}...")
                    nlp_query, keyword_boost_hints = run_nlp_formation(
                        target.gene,
                        target.variant,
                        data_dir="data",
                        clinical_context=_clinical_ctx,
                        physics_path=physics_json_path,
                    )
                    print(f"[OK] NLP Query Generated: {nlp_query[:100]}...")
                    print(f">> Keyword Boost Hints: {keyword_boost_hints}")

                    try:
                        from orchestration import phase_3_vector_engine, phase_4_assemble_payload
                        from vector_engine import EmptyCorpusError

                        # ── Physics vector ────────────────────────────────────
                        _physics_vec = None
                        if physics_json_path and os.path.exists(physics_json_path):
                            try:
                                with open(physics_json_path, "r", encoding="utf-8") as _pf:
                                    _physics_vec = json.load(_pf)
                            except Exception:
                                pass

                        # ── RAG retrieval ─────────────────────────────────────
                        print(f"\n>> Orchestrating vector retrieval and assembling payload...")
                        _rag_status = "NULL_RESULTS"
                        try:
                            ranked_results = phase_3_vector_engine(
                                target.gene, target.variant, nlp_query,
                                keyword_boost_hints=keyword_boost_hints
                            )
                            _rag_status = "SUCCESS" if ranked_results else "NULL_RESULTS"
                        except EmptyCorpusError as ece:
                            _rag_status = "TIMEOUT_ERROR"
                            print(
                                f"\n[WARN]  Literature corpus is empty for {target.gene} {target.variant} \u2014 "
                                "the Europe PMC fetch likely timed out.\n"
                                "   RAG retrieval skipped. Re-run the pipeline once network access is restored.\n"
                                f"   (Detail: {ece})"
                            )
                            ranked_results = []

                        # ── Assemble payload ──────────────────────────────────
                        output_payload_path = os.path.join(DEFAULT_DATA_DIR, f"{target.gene}_{target.variant}_payload.json")
                        payload = phase_4_assemble_payload(
                            query=nlp_query,
                            ranked_results=ranked_results,
                            output_path=output_payload_path,
                            physics_vector=_physics_vec,
                            rag_status=_rag_status,
                            clinical_context=_clinical_ctx,
                        )

                        # ── Print summary ─────────────────────────────────────
                        status = payload["status"]
                        matrix = payload.get("confidence_matrix", {})
                        print(f"[OK] Final payload saved to {output_payload_path}  [status={status}]")
                        print(f"   >> Confidence Matrix:")
                        print(f"      physics_engine:   {matrix.get('physics_engine', '?')}")
                        print(f"      literature_rag:   {matrix.get('literature_rag', '?')}")
                        print(f"      clinical_context: {matrix.get('clinical_context', '?')}")
                        if status in {"STRUCTURAL_DISCOVERY_VUS", "PREDICTED_PATHOGENIC_VUS"}:
                            n = payload.get("physics_violations", {}).get("count", 0)
                            print(f"   >> Physics violations (severe): {n}")
                            print(f"   >> Note: {payload.get('note', '')[:220]}...")
                    except Exception as e:
                        print(f"[WARN]  Orchestrator failed to retrieve and assemble evidence: {e}")

                except Exception as e:
                    print(f"[WARN]  Failed to generate NLP query: {e}")
        except Exception as e:
            failures.append(f"{label}: {e}")
            print(f"[ERROR] Pipeline failed for {label}: {e}")

    if failures:
        print("\nSome targets failed:")
        for item in failures:
            print(f"- {item}")
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
