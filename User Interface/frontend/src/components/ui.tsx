import type { ReactNode } from 'react';
import { ArrowUpRight } from 'lucide-react';
import type { Lean } from '../lib/report';
import type { VerdictType } from '../lib/verdictCard';

export const LEAN_STYLE: Record<Lean, { dot: string; text: string; label: string }> = {
  pathogenic: { dot: 'bg-path', text: 'text-path', label: 'Pathogenic' },
  benign: { dot: 'bg-benign', text: 'text-benign', label: 'Benign' },
  uncertain: { dot: 'bg-vus', text: 'text-vus', label: 'Neutral / VUS' },
  none: { dot: 'bg-line-strong', text: 'text-ink-faint', label: 'No signal' },
};

export const VERDICT_STYLE: Record<VerdictType, { text: string; soft: string; rule: string; border: string }> = {
  PATHOGENIC: { text: 'text-path', soft: 'bg-path-soft', rule: 'bg-path', border: 'border-path-line' },
  VUS: { text: 'text-vus', soft: 'bg-vus-soft', rule: 'bg-vus', border: 'border-vus-line' },
  BENIGN: { text: 'text-benign', soft: 'bg-benign-soft', rule: 'bg-benign', border: 'border-benign-line' },
};

export function LeanDot({ lean, className = '' }: { lean: Lean; className?: string }) {
  return (
    <span
      aria-hidden
      className={`inline-block h-2 w-2 shrink-0 rounded-full ${LEAN_STYLE[lean].dot} ${className}`}
    />
  );
}

export function Ext({ href, children, className = '' }: { href?: string | null; children: ReactNode; className?: string }) {
  if (!href) return <span className={className}>{children}</span>;
  return (
    <a
      href={href}
      target="_blank"
      rel="noopener noreferrer"
      className={`group inline-flex items-center gap-0.5 transition-colors hover:text-ink ${className}`}
    >
      {children}
      <ArrowUpRight aria-hidden className="h-3 w-3 shrink-0 text-ink-faint transition-colors group-hover:text-ink" />
      <span className="sr-only"> (opens in a new tab)</span>
    </a>
  );
}

export function Stars({ count, max = 4 }: { count: number; max?: number }) {
  return (
    <span className="inline-flex items-center gap-0.5" aria-label={`${count} of ${max} review stars`}>
      {Array.from({ length: max }, (_, i) => (
        <svg key={i} viewBox="0 0 12 12" aria-hidden className={`h-3 w-3 ${i < count ? 'fill-ink' : 'fill-line-strong'}`}>
          <path d="M6 .8l1.6 3.3 3.6.5-2.6 2.5.6 3.6L6 9l-3.2 1.7.6-3.6L.8 4.6l3.6-.5z" />
        </svg>
      ))}
    </span>
  );
}

export function Stat({
  label,
  value,
  sub,
  mono = false,
}: {
  label: string;
  value: ReactNode;
  sub?: ReactNode;
  mono?: boolean;
}) {
  return (
    <div className="min-w-0">
      <dt className="kicker">{label}</dt>
      <dd className={`mt-1 truncate text-[15px] font-semibold text-ink tabular ${mono ? 'font-mono text-[14px]' : ''}`}>
        {value}
      </dd>
      {sub && <dd className="mt-0.5 text-[12px] leading-snug text-ink-subtle">{sub}</dd>}
    </div>
  );
}

export function Empty({ children }: { children: ReactNode }) {
  return (
    <p className="border-l-2 border-line py-2 pl-4 text-[13.5px] italic text-ink-subtle">
      {children}
    </p>
  );
}

export function Bar({ value, className = 'bg-ink' }: { value: number; className?: string }) {
  return (
    <span className="block h-[3px] w-full overflow-hidden bg-line" aria-hidden>
      <span className={`block h-full ${className}`} style={{ width: `${Math.max(0, Math.min(1, value)) * 100}%` }} />
    </span>
  );
}
