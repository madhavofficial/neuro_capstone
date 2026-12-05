import { createContext, useCallback, useContext, useEffect, useRef, useState, type ReactNode } from 'react';
import { analyzeVariant } from '../api/client';
import { getCachedAnalysis, saveCachedAnalysis, type CachedAnalysis } from '../lib/cache';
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
  pendingCachePrompt: CachedAnalysis | null;
  cachedSavedAt: number | null;
  runQuery: (query: VariantQuery, options?: { force?: boolean }) => Promise<void>;
  acceptCachedPrompt: () => void;
  rerunCachedPrompt: () => Promise<void>;
  dismissCachePrompt: () => void;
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
  const [pendingCachePrompt, setPendingCachePrompt] = useState<CachedAnalysis | null>(null);
  const [cachedSavedAt, setCachedSavedAt] = useState<number | null>(null);
  const requestIdRef = useRef(0);

  useEffect(() => {
    if (!loading) return;
    setElapsed(0);
    const id = window.setInterval(() => setElapsed((s) => s + 1), 1000);
    return () => window.clearInterval(id);
  }, [loading]);

  const runQuery = useCallback(async (query: VariantQuery, options?: { force?: boolean }) => {
    if (!options?.force) {
      const cached = getCachedAnalysis(query);
      if (cached) {
        setPendingCachePrompt(cached);
        return;
      }
    }

    const reqId = ++requestIdRef.current;
    setPendingCachePrompt(null);
    setCachedSavedAt(null);
    setActiveQuery(query);
    setLoading(true);
    setError(null);
    setData(null);

    try {
      const result = await analyzeVariant(query);
      if (requestIdRef.current !== reqId) return;
      setData(result);
      saveCachedAnalysis(query, result);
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

  const acceptCachedPrompt = useCallback(() => {
    if (!pendingCachePrompt) return;
    requestIdRef.current += 1;
    setLoading(false);
    setError(null);
    setActiveQuery(pendingCachePrompt.query);
    setData(pendingCachePrompt.data);
    setCachedSavedAt(pendingCachePrompt.savedAt);
    setPendingCachePrompt(null);
  }, [pendingCachePrompt]);

  const rerunCachedPrompt = useCallback(async () => {
    if (!pendingCachePrompt) return;
    const target = pendingCachePrompt.query;
    setPendingCachePrompt(null);
    await runQuery(target, { force: true });
  }, [pendingCachePrompt, runQuery]);

  const dismissCachePrompt = useCallback(() => {
    setPendingCachePrompt(null);
  }, []);

  const resetToHome = useCallback(() => {
    requestIdRef.current += 1;
    setLoading(false);
    setData(null);
    setError(null);
    setActiveQuery(null);
    setPendingCachePrompt(null);
    setCachedSavedAt(null);
  }, []);

  return (
    <AnalysisContext.Provider
      value={{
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
      }}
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
