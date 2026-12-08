import { AlertCircle, Clock, History, RotateCcw } from 'lucide-react';
import QueryBar from '../components/QueryBar';
import ReportWorkspace from '../components/report/ReportWorkspace';
import { VERDICT_STYLE } from '../components/ui';
import { useAnalysis } from '../context/AnalysisContext';
import { formatRelativeAge, type CachedAnalysis } from '../lib/cache';
import { EXAMPLE_QUERIES, type VariantQuery } from '../lib/variantQuery';

const PIPELINE_STAGES = [
  'AlphaFold wild-type structure & residue verification',
  'ClinVar, AlphaMissense, dbSNP, ClinGen & Open Targets',
  'SASA, physicochemical deltas & ThermoMPNN monomer ΔΔG',
  'PubMed retrieval, cross-encoder reranking & grounded synthesis',
];

export default function AnalysisPage() {
  const {
    loading,
    elapsed,
    error,
    data,
    activeQuery,
    recent,
    pendingCachePrompt,
    cachedSavedAt,
    runQuery,
    acceptCachedPrompt,
    rerunCachedPrompt,
    dismissCachePrompt,
    resetToHome,
  } = useAnalysis();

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

        <div className="mt-8 space-y-4">
          <QueryBar onSubmit={runQuery} />
          {pendingCachePrompt && (
            <CachePromptBanner
              cached={pendingCachePrompt}
              onUseCached={acceptCachedPrompt}
              onRerun={rerunCachedPrompt}
              onDismiss={dismissCachePrompt}
            />
          )}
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
                    <span className="flex shrink-0 items-center gap-2.5">
                      <span
                        aria-hidden
                        className={`h-2 w-2 rounded-full ${VERDICT_STYLE[item.verdict].rule}`}
                      />
                      <span className="font-mono text-[13.5px] font-semibold text-ink">
                        {item.gene} {item.variant}
                      </span>
                    </span>
                    <span className="truncate font-serif text-[14.5px] text-ink-subtle">{item.headline}</span>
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

      {pendingCachePrompt && (
        <CachePromptBanner
          cached={pendingCachePrompt}
          onUseCached={acceptCachedPrompt}
          onRerun={rerunCachedPrompt}
          onDismiss={dismissCachePrompt}
        />
      )}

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
              <button type="button" onClick={() => runQuery(activeQuery, { force: true })} className="btn-primary">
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

      {data && !loading && (
        <div className="space-y-4">
          {cachedSavedAt !== null && activeQuery && (
            <div className="flex flex-wrap items-center justify-between gap-2 border-y border-line bg-tint/50 px-4 py-2 text-[12.5px] text-ink-muted">
              <span className="inline-flex items-center gap-2">
                <History aria-hidden className="h-3.5 w-3.5 text-ink-subtle" />
                Showing cached dossier saved {formatRelativeAge(cachedSavedAt)}.
              </span>
              <button
                type="button"
                onClick={() => runQuery(activeQuery, { force: true })}
                className="inline-flex items-center gap-1.5 font-mono text-[11.5px] font-medium text-ink underline decoration-line-strong underline-offset-4 hover:decoration-ink"
              >
                <RotateCcw aria-hidden className="h-3 w-3" />
                Re-run live
              </button>
            </div>
          )}
          <ReportWorkspace data={data} />
        </div>
      )}
    </div>
  );
}

function CachePromptBanner({
  cached,
  onUseCached,
  onRerun,
  onDismiss,
}: {
  cached: CachedAnalysis;
  onUseCached: () => void;
  onRerun: () => void;
  onDismiss: () => void;
}) {
  return (
    <section
      role="region"
      aria-label="Cached dossier available"
      className="flex flex-wrap items-center justify-between gap-4 border-y border-line-strong bg-surface px-4 py-3.5"
    >
      <div className="min-w-0 space-y-0.5">
        <p className="kicker text-ink">Cached dossier available</p>
        <p className="text-[13.5px] text-ink-muted">
          <span className="font-mono font-semibold text-ink">
            {cached.query.gene} {cached.query.variant}
          </span>{' '}
          was run {formatRelativeAge(cached.savedAt)}. Reuse the saved result instantly or run the full pipeline again?
        </p>
      </div>
      <div className="flex flex-wrap items-center gap-2">
        <button type="button" onClick={onUseCached} className="btn-primary">
          <History aria-hidden className="h-3.5 w-3.5" />
          Use cached result
        </button>
        <button type="button" onClick={onRerun} className="btn-secondary">
          <RotateCcw aria-hidden className="h-3.5 w-3.5" />
          Re-run pipeline
        </button>
        <button
          type="button"
          onClick={onDismiss}
          className="px-2 py-1 font-mono text-[11.5px] text-ink-faint transition-colors hover:text-ink"
        >
          Cancel
        </button>
      </div>
    </section>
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
