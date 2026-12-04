import { createContext, useCallback, useContext, useEffect, useRef, useState, type ReactNode } from 'react';
import { analyzeVariant } from '../api/client';
import { loadRecent, saveRecent, type RecentAnalysis } from '../lib/recent';
import { buildReport } from '../lib/report';
import type { VariantQuery } from '../lib/variantQuery';
import type { AnalyzeResponse } from '../types';

interface AnalysisContextValue {
  loading: boolean;
  elapsed: number;
  error: string | null;
  data: AnalyzeResponse | null;
  activeQuery: VariantQuery | null;
  recent: RecentAnalysis[];
  runQuery: (query: VariantQuery) => Promise<void>;
  resetToHome: () => void;
}

const AnalysisContext = createContext<AnalysisContextValue | null>(null);

export function AnalysisProvider({ children }: { children: ReactNode }) {
  const [loading, setLoading] = useState(false);
  const [elapsed, setElapsed] = useState(0);
  const [error, setError] = useState<string | null>(null);
  const [data, setData] = useState<AnalyzeResponse | null>(null);
  const [activeQuery, setActiveQuery] = useState<VariantQuery | null>(null);
  const [recent, setRecent] = useState<RecentAnalysis[]>(() => loadRecent());
  const requestIdRef = useRef(0);

  useEffect(() => {
    if (!loading) return;
    setElapsed(0);
    const id = window.setInterval(() => setElapsed((s) => s + 1), 1000);
    return () => window.clearInterval(id);
  }, [loading]);

  const runQuery = useCallback(async (query: VariantQuery) => {
    const reqId = ++requestIdRef.current;
    setActiveQuery(query);
    setLoading(true);
    setError(null);
    setData(null);

    try {
      const result = await analyzeVariant(query);
      if (requestIdRef.current !== reqId) return;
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
      if (requestIdRef.current !== reqId) return;
      setError(err instanceof Error ? err.message : 'Unexpected error while running the pipeline.');
    } finally {
      if (requestIdRef.current === reqId) {
        setLoading(false);
      }
    }
  }, []);

  const resetToHome = useCallback(() => {
    requestIdRef.current += 1;
    setLoading(false);
    setData(null);
    setError(null);
    setActiveQuery(null);
  }, []);

  return (
    <AnalysisContext.Provider
      value={{ loading, elapsed, error, data, activeQuery, recent, runQuery, resetToHome }}
    >
      {children}
    </AnalysisContext.Provider>
  );
}

export function useAnalysis(): AnalysisContextValue {
  const ctx = useContext(AnalysisContext);
  if (!ctx) {
    throw new Error('useAnalysis must be used within an AnalysisProvider');
  }
  return ctx;
}
