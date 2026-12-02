import type { VerdictType } from './verdictCard';

export interface RecentAnalysis {
  gene: string;
  variant: string;
  verdict: VerdictType;
  headline: string;
  at: number;
}

const KEY = 'neurocapstone:recent';
const LIMIT = 6;

export function loadRecent(): RecentAnalysis[] {
  try {
    const parsed = JSON.parse(localStorage.getItem(KEY) ?? '[]');
    return Array.isArray(parsed) ? parsed.slice(0, LIMIT) : [];
  } catch {
    return [];
  }
}

export function saveRecent(entry: RecentAnalysis): void {
  try {
    const next = [
      entry,
      ...loadRecent().filter((r) => !(r.gene === entry.gene && r.variant === entry.variant)),
    ].slice(0, LIMIT);
    localStorage.setItem(KEY, JSON.stringify(next));
  } catch {
    // Storage may be unavailable (private mode); recents are a convenience only.
  }
}
