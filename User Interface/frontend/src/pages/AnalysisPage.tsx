import { useEffect, useState } from 'react';
import { AlertCircle, Clock, RotateCcw } from 'lucide-react';
import { analyzeVariant } from '../api/client';
import QueryBar from '../components/QueryBar';
import ReportWorkspace from '../components/report/ReportWorkspace';
import { VERDICT_STYLE } from '../components/ui';
import { loadRecent, saveRecent, type RecentAnalysis } from '../lib/recent';
import { buildReport } from '../lib/report';
import { EXAMPLE_QUERIES, type VariantQuery } from '../lib/variantQuery';
import type { AnalyzeResponse } from '../types';

const PIPELINE_STAGES = [
  'AlphaFold wild-type structure & residue verification',
  'ClinVar, AlphaMissense, dbSNP, ClinGen & Open Targets',
  'SASA, physicochemical deltas & ThermoMPNN monomer ΔΔG',
  'PubMed retrieval, cross-encoder reranking & grounded synthesis',
];

export default function AnalysisPage() {
  const [loading, setLoading] = useState(false);
  const [elapsed, setElapsed] = useState(0);
  const [error, setError] = useState<string | null>(null);
  const [data, setData] = useState<AnalyzeResponse | null>(null);
  const [activeQuery, setActiveQuery] = useState<VariantQuery | null>(null);
  const [recent, setRecent] = useState<RecentAnalysis[]>(() => loadRecent());

  useEffect(() => {
    if (!loading) return;
    setElapsed(0);
    const id = window.setInterval(() => setElapsed((s) => s + 1), 1000);
    return () => window.clearInterval(id);
  }, [loading]);

  const runQuery = async (query: VariantQuery) => {
    setActiveQuery(query);
    setLoading(true);
    setError(null);
    setData(null);

    try {
      const result = await analyzeVariant(query);
      setData(result);
      const summary = buildReport(result);
      saveRecent({
        gene: result.gene,
        variant: result.variant,
        verdict: summary.verdict.type,
        headline: summary.verdict.headline,
        at: Date.now(),
      });
      setRecent(loadRecent());
    } catch (err: unknown) {
      setError(err instanceof Error ? err.message : 'Unexpected error while running the pipeline.');
    } finally {
      setLoading(false);
    }
  };

  const resetToHome = () => {
    setData(null);
    setError(null);
    setActiveQuery(null);
  };

  const queryString = activeQuery ? `${activeQuery.gene} ${activeQuery.variant}` : '';

  /* ── Idle / start state ────────────────────────────────────────────────── */
  if (!loading && !data && !error) {
    return (
      <div className="mx-auto max-w-[780px] py-10 sm:py-16">
        <header className="space-y-4 border-b border-line pb-8">
          <p className="kicker">Neurodegenerative Missense Evidence</p>
          <h1 className="font-serif text-[36px] font-medium leading-[1.12] tracking-[-0.02em] text-ink sm:text-[44px]">
            Compile a structural, clinical, and literature dossier for any variant.
          </h1>
          <p className="max-w-[58ch] text-[15px] leading-relaxed text-ink-subtle">
            Query a gene and amino-acid substitution to audit its AlphaFold coordinates, ThermoMPNN folding ΔΔG,
            clinical registry concordance, and cross-encoder reranked PubMed passages.
          </p>
        </header>

        <div className="mt-8">
          <QueryBar onSubmit={runQuery} />
        </div>

        {/* Example queries */}
        <section className="mt-5 flex flex-wrap items-center gap-x-3 gap-y-2" aria-label="Example variants">
          <span className="kicker">Examples</span>
          {EXAMPLE_QUERIES.map((q) => (
            <button
              key={`${q.gene}-${q.variant}`}
              type="button"
              onClick={() => runQuery(q)}
              className="border-b border-line-strong pb-0.5 font-mono text-[12.5px] text-ink-muted transition-colors hover:border-ink hover:text-ink"
            >
              {q.gene} {q.variant}
            </button>
          ))}
        </section>

        {/* Recent runs */}
        {recent.length > 0 && (
          <section className="mt-12 space-y-2.5" aria-label="Recent dossiers">
            <h2 className="kicker">Recent dossiers</h2>
            <ul className="divide-y divide-line border-y border-line">
              {recent.map((item) => (
                <li key={`${item.gene}-${item.variant}`}>
                  <button
                    type="button"
                    onClick={() => runQuery({ gene: item.gene, variant: item.variant })}
                    className="flex w-full items-center justify-between gap-4 py-3 text-left transition-colors hover:bg-tint/50"
                  >
                    <span className="flex items-center gap-2.5">
                      <span
                        aria-hidden
                        className={`h-2 w-2 rounded-full ${VERDICT_STYLE[item.verdict].rule}`}
                      />
                      <span className="font-mono text-[13.5px] font-semibold text-ink">
                        {item.gene} {item.variant}
                      </span>
                    </span>
                    <span className="font-serif text-[14.5px] text-ink-subtle">{item.headline}</span>
                  </button>
                </li>
              ))}
            </ul>
          </section>
        )}
      </div>
    );
  }

  /* ── Active state (loading, error, or results) ─────────────────────────── */
  return (
    <div className="space-y-7">
      <QueryBar
        initialValue={queryString}
        disabled={loading}
        compact
        onSubmit={runQuery}
        onClear={resetToHome}
      />

      {loading && activeQuery && <LoadingView query={activeQuery} elapsed={elapsed} />}

      {error && !loading && (
        <section className="border-y border-path-line bg-path-soft/50 py-6 px-5 space-y-4" role="alert">
          <div className="flex items-start gap-3">
            <AlertCircle aria-hidden className="mt-0.5 h-5 w-5 shrink-0 text-path" />
            <div className="min-w-0 space-y-1">
              <h2 className="font-serif text-[18px] font-medium text-ink">Pipeline execution failed</h2>
              <p className="text-[13.5px] text-ink-subtle">
                The backend returned an error for{' '}
                <span className="font-mono text-ink">{queryString}</span>.
              </p>
            </div>
          </div>

          <pre className="overflow-x-auto border border-line bg-surface p-3.5 font-mono text-[12px] leading-relaxed text-ink-muted whitespace-pre-wrap">
            {error}
          </pre>

          <div className="flex flex-wrap gap-2">
            {activeQuery && (
              <button type="button" onClick={() => runQuery(activeQuery)} className="btn-primary">
                <RotateCcw aria-hidden className="h-3.5 w-3.5" />
                Retry
              </button>
            )}
            <button type="button" onClick={resetToHome} className="btn-secondary">
              Back to search
            </button>
          </div>
        </section>
      )}

      {data && !loading && <ReportWorkspace data={data} />}
    </div>
  );
}

function LoadingView({ query, elapsed }: { query: VariantQuery; elapsed: number }) {
  return (
    <div className="space-y-8" aria-live="polite" aria-busy="true">
      <section className="border-y border-line py-6">
        <div className="flex flex-wrap items-baseline justify-between gap-2">
          <div>
            <p className="kicker">Compiling dossier</p>
            <h2 className="mt-1 font-serif text-[26px] font-medium text-ink">
              {query.gene}{' '}
              <span className="font-mono text-[20px] font-medium text-ink-muted">{query.variant}</span>
            </h2>
          </div>
          <span className="inline-flex items-center gap-1.5 font-mono text-[12.5px] text-ink-subtle tabular">
            <Clock aria-hidden className="h-3.5 w-3.5" />
            {elapsed}s elapsed
          </span>
        </div>

        <p className="mt-2 text-[13.5px] text-ink-subtle">
          All four evidence layers execute server-side and return together once synthesis completes.
        </p>

        <ol className="mt-5 grid gap-3 sm:grid-cols-2">
          {PIPELINE_STAGES.map((stage, i) => (
            <li
              key={stage}
              className="flex items-baseline gap-3 border-l-2 border-line pl-3 text-[13px] text-ink-muted"
            >
              <span className="font-mono text-[11px] text-ink-faint">0{i + 1}</span>
              <span>{stage}</span>
            </li>
          ))}
        </ol>
      </section>

      {/* Dossier layout skeleton */}
      <div className="grid grid-cols-1 gap-10 lg:grid-cols-[minmax(0,1.12fr)_minmax(380px,0.88fr)]" aria-hidden>
        <div className="space-y-4">
          <div className="skeleton h-5 w-48" />
          <div className="skeleton h-24 w-full" />
          <div className="skeleton h-32 w-full" />
        </div>
        <div className="space-y-4">
          <div className="skeleton h-5 w-36" />
          <div className="skeleton h-80 w-full" />
        </div>
      </div>
    </div>
  );
}
