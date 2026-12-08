import { useLayoutEffect, useMemo, useRef, type ReactNode } from 'react';
import { buildSequenceDiff, sequenceDiffSubline } from '../lib/sequenceDiff';

interface SequenceTrackProps {
  pdbContent: string;
  variant: string;
  /** Residues to show either side of the site. Omit for the full chain. */
  flank?: number;
}

const CELL = 'flex h-6 w-[18px] shrink-0 items-center justify-center font-mono text-[12px] leading-none';

export default function SequenceTrack({ pdbContent, variant, flank }: SequenceTrackProps) {
  const diff = useMemo(() => buildSequenceDiff(pdbContent, variant), [pdbContent, variant]);
  const scrollerRef = useRef<HTMLDivElement>(null);
  const siteRef = useRef<HTMLSpanElement>(null);

  const site = diff.changeIndex;
  const start = flank !== undefined && site !== null ? Math.max(0, site - flank) : 0;
  const end =
    flank !== undefined
      ? site !== null
        ? Math.min(diff.wildType.length, site + flank + 1)
        : Math.min(diff.wildType.length, flank * 2 + 1)
      : diff.wildType.length;
  const wt = diff.wildType.slice(start, end);
  const mut = diff.variant.slice(start, end);
  const local = site !== null ? site - start : null;

  useLayoutEffect(() => {
    const scroller = scrollerRef.current;
    const target = siteRef.current;
    if (!scroller || !target) return;

    const center = () => {
      if (scroller.clientWidth <= 0) return false;
      scroller.scrollLeft = Math.max(
        0,
        target.offsetLeft - scroller.clientWidth / 2 + target.offsetWidth / 2,
      );
      return true;
    };

    if (center()) return;

    // When mounted inside a closed <dialog>, clientWidth is 0 until showModal() runs.
    const observer = new ResizeObserver(() => {
      if (center()) observer.disconnect();
    });
    observer.observe(scroller);
    return () => observer.disconnect();
  }, [diff]);

  if (diff.wildType.length === 0) {
    return <p className="text-[13px] text-ink-subtle">{diff.notice ?? 'No sequence could be read from this structure.'}</p>;
  }

  const showTick = (resseq: number, i: number) =>
    i === local || (resseq % 10 === 0 && (local === null || Math.abs(i - local) > 2));

  return (
    <div className="space-y-2">
      {flank === undefined && (
        <p className="text-[12.5px] text-ink-subtle">{sequenceDiffSubline(diff)}</p>
      )}
      {diff.notice && (
        <p className="rounded-md border border-line bg-canvas px-3 py-2 text-[12.5px] text-ink-muted">{diff.notice}</p>
      )}

      <div
        ref={scrollerRef}
        tabIndex={0}
        aria-label="Wild-type and variant amino-acid sequence"
        className="overflow-x-auto rounded-[4px] border border-line bg-surface py-2 pr-3"
      >
        <div className="relative w-max">
          <Row label="">
            {wt.map((r, i) => (
              <span key={i} className={`${CELL} h-4 text-[10px] ${i === local ? 'font-semibold text-ink' : 'text-ink-faint'}`}>
                {showTick(r.resseq, i) ? r.resseq : ''}
              </span>
            ))}
          </Row>
          <Row label="WT">
            {wt.map((r, i) => (
              <span
                key={i}
                title={`${r.letter}${r.resseq}${r.icode}`}
                className={`${CELL} ${i === local ? 'font-semibold text-ink' : 'text-ink-subtle'}`}
              >
                {r.letter}
              </span>
            ))}
          </Row>
          {diff.status === 'diff' && (
            <Row label="Variant">
              {mut.map((r, i) => (
                <span
                  key={i}
                  ref={i === local ? siteRef : undefined}
                  title={i === local ? `${diff.wildLetter}${r.resseq} → ${r.letter}` : `${r.letter}${r.resseq}`}
                  className={`${CELL} ${i === local ? 'rounded bg-ink font-semibold text-white' : 'text-ink-faint'}`}
                >
                  {i === local ? r.letter : '·'}
                </span>
              ))}
            </Row>
          )}
        </div>
      </div>

      {diff.status === 'diff' && diff.position !== null && (
        <p className="sr-only">
          Wild type {diff.wildLetter} at residue {diff.position} is changed to {diff.mutantLetter}
          {diff.chainId?.trim() ? ` on chain ${diff.chainId}` : ''}.
        </p>
      )}
    </div>
  );
}

function Row({ label, children }: { label: string; children: ReactNode }) {
  return (
    <div className="flex items-center">
      <span className="sticky left-0 z-10 mr-2 w-16 shrink-0 border-r border-line bg-surface pl-3 pr-2.5 text-[11px] font-medium text-ink-subtle">
        {label}
      </span>
      <div className="flex">{children}</div>
    </div>
  );
}
