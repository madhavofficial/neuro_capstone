"""Export the leakage-free predictor input for the structure benchmark.

This command deliberately uses the AlphaMissense-only context helper and the
physics stage.  It does *not* run a ClinVar lookup.  ``clinical_label`` in the
result is copied from the already-versioned gold CSV solely as the held-out
evaluation target; it is never nested in ``structure_features``.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any, Callable

from analyze_structure import structure_feature_vector
from benchmark.benchmark import load_gold
from fetch_context import fetch_alphamissense_only


ROOT = Path(__file__).resolve().parents[1]
FEATURE_FIELDS = (
    "variant_id", "gene", "variant", "clinical_label", "alphamissense_score",
    "structure_features", "feature_status", "error",
)


def build_feature_record(
    target: dict[str, str],
    *,
    alphamissense: dict[str, Any] | None,
    physics: dict[str, Any] | None,
    error: str = "",
) -> dict[str, Any]:
    """Make one export row, keeping target labels outside the feature vector."""
    score = alphamissense.get("alphamissense_score") if isinstance(alphamissense, dict) else None
    try:
        vector = structure_feature_vector(physics)
        status = "complete" if score is not None else "missing_alphamissense"
    except (TypeError, ValueError, KeyError) as exc:
        vector = None
        status = "missing_structure"
        error = error or f"{type(exc).__name__}: {exc}"
    return {
        "variant_id": target["variant_id"],
        "gene": target["gene"],
        "variant": target["variant"],
        # This is evaluation metadata, not a feature.
        "clinical_label": target["label"],
        "alphamissense_score": score,
        "structure_features": vector,
        "feature_status": status,
        "error": error,
    }


def export_features(
    gold_path: Path,
    output_path: Path,
    *,
    alphamissense_fetcher: Callable[[str, str], dict[str, Any]] = fetch_alphamissense_only,
    physics_fetcher: Callable[[str, str], dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Create JSON/CSV feature rows without invoking a clinical lookup."""
    if physics_fetcher is None:
        def physics_fetcher(gene: str, variant: str) -> dict[str, Any]:
            from pipeline import run_pipeline
            analysis_dir = output_path.parent / "structure_analysis"
            _pdb, _context, physics_path = run_pipeline(
                gene, variant, run_structure=True, run_context=False,
                run_analysis=True, run_fetch_literature=False,
                run_process_literature=False, analysis_out_dir=str(analysis_dir),
            )
            if not physics_path:
                raise RuntimeError("physics stage produced no output")
            return json.loads(Path(physics_path).read_text(encoding="utf-8"))

    rows: list[dict[str, Any]] = []
    for target in load_gold(gold_path):
        try:
            alpha = alphamissense_fetcher(target["gene"], target["variant"])
            physics = physics_fetcher(target["gene"], target["variant"])
            rows.append(build_feature_record(target, alphamissense=alpha, physics=physics))
        except Exception as exc:  # Preserve an auditable row for every gold target.
            rows.append(build_feature_record(target, alphamissense=None, physics=None, error=f"{type(exc).__name__}: {exc}"))

    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.suffix.lower() == ".json":
        output_path.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    else:
        with output_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=FEATURE_FIELDS)
            writer.writeheader()
            for row in rows:
                serialized = dict(row)
                serialized["structure_features"] = json.dumps(row["structure_features"], sort_keys=True) if row["structure_features"] is not None else ""
                writer.writerow(serialized)
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description="Export AlphaMissense plus structure-only benchmark features")
    parser.add_argument("--gold", type=Path, default=ROOT / "data" / "benchmarks" / "gold_variants.csv")
    parser.add_argument("--output", type=Path, default=ROOT / "data" / "benchmarks" / "structure_features.csv")
    args = parser.parse_args()
    rows = export_features(args.gold, args.output)
    complete = sum(row["feature_status"] == "complete" for row in rows)
    print(f"wrote {len(rows)} feature rows ({complete} complete) to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
