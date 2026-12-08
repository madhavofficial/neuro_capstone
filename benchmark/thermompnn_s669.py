"""Score the S669 direct set with ThermoMPNN.

ThermoMPNN reads the wild-type PDB and the amino-acid change. It does not
build a mutant structure. The position it expects is an index into the parsed
chain, matched the same way as ``ddgBenchDataset`` in the upstream repo.
That loader compares predictions with the negation of the S669 ΔΔG column,
so this report gives both signs.
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
import csv
from dataclasses import dataclass
import logging
import os
import sys
import threading
from pathlib import Path
from typing import Any

import torch

logger = logging.getLogger(__name__)

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from benchmark.s669_runner import (  # noqa: E402
    DEFAULT_PDB_DIR,
    DEFAULT_VARIANTS,
    load_variants,
    pearson,
    spearman,
    write_first_model,
)

DEFAULT_REPO = ROOT / "third_party" / "ThermoMPNN"
DEFAULT_OUT_DIR = ROOT / "data" / "benchmarks"


def resolve_sequence_index(seq: str, resn_list: list[str], position: int, wildtype: str) -> int | None:
    """Map a PDB residue number onto ThermoMPNN's sequence index.

    ``alt_parse_PDB`` pads missing residues in ``seq`` with ``'-'`` while
    ``resn_list`` contains only present residue numbers. Walk ``seq`` to locate
    the ``k``-th non-gap residue corresponding to ``resn_list.index(str(position))``
    and verify that ``seq[seq_idx] == wildtype`` without shifting onto adjacent
    residues on mismatch.
    """
    try:
        present_target = resn_list.index(str(position))
    except ValueError:
        return None

    present_seen = 0
    for seq_idx, aa in enumerate(seq):
        if aa == "-":
            continue
        if present_seen == present_target:
            return seq_idx if aa == wildtype else None
        present_seen += 1
    return None


class _TorchLoadProxy:
    """Module-scoped proxy for torch that defaults weights_only=False on load.

    Avoids mutating the process-wide ``torch.load`` attribute, which would
    affect concurrent model loads on other threads (e.g. vector_engine).
    """

    def __init__(self, torch_module):
        self._torch = torch_module

    def load(self, *args, **kwargs):
        kwargs.setdefault("weights_only", False)
        return self._torch.load(*args, **kwargs)

    def __getattr__(self, name: str):
        return getattr(self._torch, name)


@contextmanager
def _scoped_transfer_model_torch(transfer_model_module):
    """Temporarily proxy ``transfer_model.torch`` without touching global ``torch.load``."""
    original_torch = getattr(transfer_model_module, "torch", None)
    if original_torch is None:
        yield
        return
    transfer_model_module.torch = _TorchLoadProxy(original_torch)
    try:
        yield
    finally:
        transfer_model_module.torch = original_torch


class _AttrDict(dict):
    """Minimal dict with attribute access so TransferModel runs without omegaconf."""

    def __getattr__(self, key: str) -> Any:
        try:
            return self[key]
        except KeyError as exc:
            raise AttributeError(key) from exc

    def __setattr__(self, key: str, value: Any) -> None:
        self[key] = value


@dataclass
class _Mutation:
    position: int
    wildtype: str
    mutation: str
    ddG: float | None = None
    pdb: str = ""


_MODEL_CACHE: dict[Path, Any] = {}
_THERMOMPNN_LOCK = threading.RLock()


@contextmanager
def _thermompnn_import_path(repo: Path):
    """Temporarily add ThermoMPNN to sys.path only while importing its modules.

    Serialized by ``_THERMOMPNN_LOCK`` so concurrent callers (e.g.
    ``load_thermompnn`` and ``score_structure``) cannot remove the path
    mid-import. Leaving third_party/ThermoMPNN on sys.path causes its local
    datasets.py file to shadow the HuggingFace ``datasets`` package and break
    ``sentence_transformers`` imports in vector_engine.py.
    """
    repo_str = str(repo.resolve())
    with _THERMOMPNN_LOCK:
        added = repo_str not in sys.path
        if added:
            sys.path.insert(0, repo_str)
        try:
            yield
        finally:
            if added:
                try:
                    sys.path.remove(repo_str)
                except ValueError:
                    pass


def load_thermompnn(repo: Path):
    """Load the published ThermoMPNN weights on CPU using pure PyTorch."""
    repo = repo.resolve()
    with _THERMOMPNN_LOCK:
        cached = _MODEL_CACHE.get(repo)
        if cached is not None:
            return cached
        os.environ.setdefault("WANDB_MODE", "disabled")

        with _thermompnn_import_path(repo):
            import transfer_model as _transfer_model_module
            from transfer_model import TransferModel

        config = _AttrDict(
            platform=_AttrDict(thermompnn_dir=str(repo), accel="cpu", cache_dir=str(repo / "cache")),
            training=_AttrDict(
                num_workers=0,
                learn_rate=0.001,
                epochs=100,
                lr_schedule=True,
            ),
            model=_AttrDict(
                hidden_dims=[64, 32],
                subtract_mut=True,
                num_final_layers=2,
                freeze_weights=True,
                load_pretrained=True,
                lightattn=True,
                lr_schedule=True,
            ),
        )
        checkpoint_path = repo / "models" / "thermoMPNN_default.pt"
        if not checkpoint_path.is_file():
            raise FileNotFoundError(f"ThermoMPNN weights not found at {checkpoint_path}")
        checkpoint = torch.load(str(checkpoint_path), map_location="cpu", weights_only=False)
        raw_state = checkpoint.get("state_dict", checkpoint) if isinstance(checkpoint, dict) else checkpoint
        state_dict = {
            (key[len("model."):] if key.startswith("model.") else key): value
            for key, value in raw_state.items()
            if key.startswith("model.") or not any(k.startswith("model.") for k in raw_state)
        }
        with _scoped_transfer_model_torch(_transfer_model_module):
            model = TransferModel(config)
        model.load_state_dict(state_dict, strict=True)
        model = model.eval()
        _MODEL_CACHE[repo] = model
        return model


def score_monomer_ddg(pdb_path: str | Path, variant: str, chain_id: str | None = None) -> dict[str, Any]:
    """Score one substitution with ThermoMPNN and return structured status + error.

    Positive ``monomer_ddg`` means destabilizing, matching the S669 column.
    The raw model output has the opposite sign. Errors (missing dependency,
    missing weights/PDB, residue mismatch) are returned in ``status`` and
    ``error`` instead of being silently swallowed.
    """
    try:
        from analyze_structure import get_chain, load_structure, parse_variant_code

        wildtype, position, mutant, _wt3, _mut3 = parse_variant_code(variant)
        path = Path(pdb_path)
        if not path.is_file():
            error = f"PDB file not found: {path}"
            logger.warning("ThermoMPNN skipped for %s: %s", variant, error)
            return {"monomer_ddg": None, "status": "missing_pdb", "error": error}
        if chain_id is None:
            chain_id = get_chain(load_structure(str(path))[0], None).id
        model = load_thermompnn(DEFAULT_REPO)
        scored = score_structure(
            model,
            path,
            chain_id,
            [{"wt": wildtype, "position": position, "mut": mutant}],
        )
        if not scored:
            error = f"ThermoMPNN returned no score records for {variant} on chain {chain_id}"
            logger.warning(error)
            return {"monomer_ddg": None, "status": "analysis_failed", "error": error}
        status = str(scored[0].get("status") or "analysis_failed")
        raw_score = scored[0].get("score")
        if status != "scored" or raw_score in ("", None):
            error = f"ThermoMPNN {status} for {variant} on chain {chain_id}"
            logger.warning(error)
            return {"monomer_ddg": None, "status": status, "error": error}
        return {
            "monomer_ddg": round(-float(raw_score), 4),
            "status": "scored",
            "error": None,
        }
    except ModuleNotFoundError as exc:
        error = f"{type(exc).__name__}: {exc}"
        logger.warning("ThermoMPNN missing dependency for %s: %s", variant, error)
        return {"monomer_ddg": None, "status": "missing_dependency", "error": error}
    except FileNotFoundError as exc:
        error = f"{type(exc).__name__}: {exc}"
        logger.warning("ThermoMPNN missing file for %s: %s", variant, error)
        return {"monomer_ddg": None, "status": "missing_weights", "error": error}
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
        logger.warning("ThermoMPNN failed for %s: %s", variant, error)
        return {"monomer_ddg": None, "status": "error", "error": error}


def predict_monomer_ddg(pdb_path: str | Path, variant: str, chain_id: str | None = None) -> float | None:
    """ThermoMPNN folding ΔΔG for one substitution, or None if unavailable."""
    return score_monomer_ddg(pdb_path, variant, chain_id)["monomer_ddg"]


def score_structure(model, pdb_path: Path, chain: str, rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    repo = DEFAULT_REPO.resolve()
    with _thermompnn_import_path(repo):
        from protein_mpnn_utils import alt_parse_PDB

    parsed = alt_parse_PDB(str(pdb_path), [chain])
    if not parsed or not isinstance(parsed[0].get("seq"), str):
        failed = []
        for row in rows:
            record = dict(row)
            record["variant"] = f"{row['wt']}{row['position']}{row['mut']}"
            record["score"] = ""
            record["status"] = "parse_failed"
            failed.append(record)
        return failed

    pdb = parsed[0]
    mutations = []
    pending: list[dict[str, Any]] = []
    scored: list[dict[str, Any]] = []
    for row in rows:
        record = dict(row)
        record["variant"] = f"{row['wt']}{row['position']}{row['mut']}"
        index = resolve_sequence_index(pdb["seq"], list(pdb["resn_list"]), int(row["position"]), row["wt"])
        if index is None:
            record["score"] = ""
            record["status"] = "residue_mismatch"
            scored.append(record)
            continue
        mutations.append(
            _Mutation(
                position=index,
                wildtype=pdb["seq"][index],
                mutation=row["mut"],
                ddG=None,
                pdb=pdb.get("name", ""),
            )
        )
        pending.append(record)

    if mutations:
        with torch.no_grad():
            predictions, _ = model([pdb], mutations)
        for record, mutation, prediction in zip(pending, mutations, predictions):
            if prediction is None:
                record["score"] = ""
                record["status"] = "analysis_failed"
            else:
                record["score"] = f"{float(prediction['ddG'].detach().cpu().item()):.6f}"
                record["status"] = "scored"
            scored.append(record)
    return scored


def _write_scores(path: Path, rows: list[dict[str, Any]]) -> None:
    fieldnames = ["pdb", "chain", "variant", "wt", "position", "mut", "ddg", "score", "status"]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _format_r(value: float) -> str:
    if value != value:
        return "undefined"
    return f"{value:.3f}"


def render_report(variants: list[dict[str, Any]], scored: list[dict[str, Any]], raw_r: float, flipped_r: float, raw_s: float, flipped_s: float) -> str:
    counts: dict[str, int] = {}
    for row in scored:
        counts[row["status"]] = counts.get(row["status"], 0) + 1
    skip_line = ", ".join(f"{name} {count}" for name, count in sorted(counts.items()) if name != "scored") or "none"
    return "\n".join(
        [
            "# ThermoMPNN on S669",
            "",
            "ThermoMPNN reads the wild-type PDB and the amino-acid change. No mutant coordinate file is built. "
            "NMR entries use the first model only. Weights are `thermoMPNN_default.pt` from Kuhlman-Lab/ThermoMPNN.",
            "",
            f"Scored {counts.get('scored', 0)} of {len(variants)}. Skipped: {skip_line}.",
            "",
            "The S669 table in this repo uses positive ΔΔG for a destabilizing mutation. "
            "ThermoMPNN's own S669 loader multiplies that column by −1 before scoring, so both correlations are reported.",
            "",
            f"Pearson vs experimental ΔΔG = {_format_r(raw_r)}",
            f"Spearman vs experimental ΔΔG = {_format_r(raw_s)}",
            "",
            f"Pearson vs −ΔΔG (ThermoMPNN S669 convention) = {_format_r(flipped_r)}",
            f"Spearman vs −ΔΔG (ThermoMPNN S669 convention) = {_format_r(flipped_s)}",
            "",
            "Published ThermoMPNN Pearson on S669 is 0.43 (Dieckhaus et al., PNAS 2024). "
            "FoldX is 0.22 and Rosetta is 0.39 on the direct set (Pancotti et al., 2022).",
            "",
        ]
    )


def run(variants_path: Path, pdb_dir: Path, out_dir: Path, repo: Path, *, limit: int | None) -> dict[str, float]:
    variants = load_variants(variants_path)
    if limit is not None:
        variants = variants[:limit]
    model = load_thermompnn(repo)

    groups: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for row in variants:
        groups.setdefault((row["pdb"], row["chain"]), []).append(row)

    scored: list[dict[str, Any]] = []
    for index, ((pdb_id, chain), rows) in enumerate(groups.items(), start=1):
        source = pdb_dir / f"{pdb_id}.pdb"
        model_path = pdb_dir / f"{pdb_id}.model0.pdb"
        if not source.is_file():
            for row in rows:
                record = dict(row)
                record["variant"] = f"{row['wt']}{row['position']}{row['mut']}"
                record["score"] = ""
                record["status"] = "download_failed"
                scored.append(record)
            print(f"[WARN] missing {source}")
            continue
        write_first_model(source, model_path)
        scored.extend(score_structure(model, model_path, chain, rows))
        print(f"[INFO] {index}/{len(groups)} {pdb_id} chain {chain}")

    order = {(row["pdb"], row["chain"], row["position"], row["mut"]): i for i, row in enumerate(variants)}
    scored.sort(key=lambda row: order[(row["pdb"], row["chain"], row["position"], row["mut"])])
    paired = [row for row in scored if row["status"] == "scored"]
    predicted = [float(row["score"]) for row in paired]
    observed = [float(row["ddg"]) for row in paired]
    flipped = [-value for value in observed]
    raw_r, raw_s = pearson(predicted, observed), spearman(predicted, observed)
    flipped_r, flipped_s = pearson(predicted, flipped), spearman(predicted, flipped)

    out_dir.mkdir(parents=True, exist_ok=True)
    _write_scores(out_dir / "thermompnn_s669_scores.csv", scored)
    report = out_dir / "thermompnn_s669_report.md"
    report.write_text(
        render_report(variants, scored, raw_r, flipped_r, raw_s, flipped_s),
        encoding="utf-8",
    )
    print(f"[OK] Pearson {raw_r:.3f} (flipped {flipped_r:.3f})  scored {len(paired)}/{len(variants)}")
    print(f"[OK] {report}")
    return {"pearson": raw_r, "pearson_flipped": flipped_r, "spearman": raw_s, "spearman_flipped": flipped_s}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Score S669 with ThermoMPNN.")
    parser.add_argument("--variants", type=Path, default=DEFAULT_VARIANTS)
    parser.add_argument("--pdb-dir", type=Path, default=DEFAULT_PDB_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--repo", type=Path, default=DEFAULT_REPO)
    parser.add_argument("--limit", type=int, default=None)
    args = parser.parse_args(argv)
    run(args.variants, args.pdb_dir, args.out_dir, args.repo, limit=args.limit)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
