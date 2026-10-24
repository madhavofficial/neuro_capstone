# Benchmark workflow

The checked-in `gold_variants.seed.csv` is a candidate manifest. Resolve it
against ClinVar before calling it a gold set:

```bash
python benchmark/prepare_gold_set.py
python -m benchmark.benchmark --gold data/benchmarks/gold_variants.csv --dry-run
```

Both `python -m benchmark.benchmark` and `python -m benchmark.full_runner` execute the canonical stage-by-stage pipeline (real structure retrieval, biophysics, clinical context, and dual-RAG literature):

```bash
BENCHMARK_OFFLINE=1 python3 -m benchmark.full_runner \
  --gold data/benchmarks/gold_variants.csv
```

Remove `BENCHMARK_OFFLINE=1` and configure `GROQ_API_KEY` and/or
`OPENROUTER_API_KEY` to run model synthesis. The full runner executes the real
structure, physics, clinical, literature, retrieval, and payload stages for
each ablation. It writes per-run payload/synthesis files under
`data/benchmarks/runs/`, plus `results.jsonl`, `metrics.json`,
`model_comparison.csv`, `benchmark_report.md`, `gbenchmark_report.md`, and
`benchmark_report.html`.

The resolver records a ClinVar variation ID, review status, condition, source
URL, and retrieval date. Unresolved candidates are written to an audit file so
an incomplete reference set is visible and cannot silently be mistaken for a
complete benchmark. The generated
`gold_variants_unresolved.csv` is an audit file. The runner excludes those
rows and prints the verified count; do not report the benchmark as complete
until the verified set reaches the planned 40--60 variants and label balance.

## Structure-only / AlphaMissense rescue benchmark

The structure benchmark is separate from the full evidence pipeline. It never
uses ClinVar or another clinical database to generate predictor features.
`clinical_label` in the exported file is evaluation metadata only.

```bash
python -m benchmark.prepare_gold_set --output data/benchmarks/gold_variants.csv
python -m benchmark.export_structure_features \
  --gold data/benchmarks/gold_variants.csv \
  --output data/benchmarks/structure_features.csv
python -m benchmark.benchmark \
  --structure-features data/benchmarks/structure_features.csv
```

The exporter calls `fetch_alphamissense_only` and the physics stage; it does
not call ClinVar. It writes AlphaMissense plus an auditable numerical vector
made only of residue-property, local-structure, and interaction features. The
benchmark fits a leave-one-out L2 logistic model to those features, reports an
AUROC with a stratified percentile-bootstrap 95% confidence interval, and
counts rescues among pathogenic variants whose AlphaMissense score is below
0.564. A rescue is a structure-only probability of at least 0.5. The threshold
and bootstrap count can be changed with CLI options and are written to the
report.

`full_runner` also withholds clinical fields and gold labels from synthesis
inputs. It may retain `clinical_label` in a stored payload for auditing, but
that value is not sent to the model or used by the offline baseline.

The model catalog includes GPT-OSS 120B on Groq, Llama 3.3 70B and Qwen3 235B
on OpenRouter, with DeepSeek R1 available as an opt-in entry. Verify model IDs
and provider availability at run time because hosted model catalogs change.
