import type { AnalyzeResponse } from '../types';
import type { VariantQuery } from './variantQuery';

export interface CachedAnalysis {
  query: VariantQuery;
  data: AnalyzeResponse;
  savedAt: number;
}

const STORAGE_KEY = 'neurocapstone:analysis-cache:v1';
const MAX_CACHED = 5;

const memoryCache = new Map<string, CachedAnalysis>();

function cacheKey(query: VariantQuery): string {
  return `${query.gene.trim().toUpperCase()}::${query.variant.trim().toUpperCase()}`;
}

function readStorage(): Record<string, CachedAnalysis> {
  try {
    const raw = localStorage.getItem(STORAGE_KEY);
    if (!raw) return {};
    const parsed = JSON.parse(raw);
    return parsed && typeof parsed === 'object' && !Array.isArray(parsed)
      ? (parsed as Record<string, CachedAnalysis>)
      : {};
  } catch {
    return {};
  }
}

function writeStorage(entries: Record<string, CachedAnalysis>): void {
  const ordered = Object.entries(entries)
    .sort(([, a], [, b]) => b.savedAt - a.savedAt)
    .slice(0, MAX_CACHED);

  // Evict oldest entries if PDB payload exceeds localStorage quota
  for (let count = ordered.length; count >= 1; count -= 1) {
    try {
      const subset = Object.fromEntries(ordered.slice(0, count));
      localStorage.setItem(STORAGE_KEY, JSON.stringify(subset));
      return;
    } catch {
      // QuotaExceededError or private mode: try fewer entries
    }
  }
}

export function getCachedAnalysis(query: VariantQuery): CachedAnalysis | null {
  const key = cacheKey(query);
  const inMemory = memoryCache.get(key);
  if (inMemory) return inMemory;

  const stored = readStorage()[key];
  if (stored && stored.data) {
    memoryCache.set(key, stored);
    return stored;
  }
  return null;
}

export function saveCachedAnalysis(query: VariantQuery, data: AnalyzeResponse): CachedAnalysis {
  const entry: CachedAnalysis = {
    query: { gene: data.gene || query.gene, variant: data.variant || query.variant },
    data,
    savedAt: Date.now(),
  };
  const key = cacheKey(entry.query);
  memoryCache.set(key, entry);

  const stored = readStorage();
  stored[key] = entry;
  writeStorage(stored);
  return entry;
}

export function formatRelativeAge(timestamp: number): string {
  const diffSec = Math.max(0, Math.floor((Date.now() - timestamp) / 1000));
  if (diffSec < 45) return 'just now';
  const diffMin = Math.floor(diffSec / 60);
  if (diffMin < 60) return `${diffMin} min ago`;
  const diffHr = Math.floor(diffMin / 60);
  if (diffHr < 24) return `${diffHr} hr ago`;
  const diffDays = Math.floor(diffHr / 24);
  return `${diffDays}d ago`;
}
