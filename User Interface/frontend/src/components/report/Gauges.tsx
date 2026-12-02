/**
 * Calibrated scientific data scales.
 *
 * Replaces raw numeric readouts with threshold-anchored visual instruments
 * so concordance and effect magnitude can be read at a glance.
 */

const clamp = (value: number, min: number, max: number) => Math.max(min, Math.min(max, value));

/**
 * AlphaMissense 0.0 – 1.0 pathogenicity continuum.
 * Standard Cheng et al. (2023) cut-offs:
 *   < 0.34  Likely benign
 *   0.34–0.564  Ambiguous
 *   > 0.564 Likely pathogenic
 */
export function AlphaMissenseGauge({ score }: { score: number | null }) {
  const pct = score !== null ? clamp(score, 0, 1) * 100 : null;
  const markerColor =
    score === null
      ? 'bg-line-strong'
      : score > 0.564
        ? 'bg-path'
        : score < 0.34
          ? 'bg-benign'
          : 'bg-vus';

  return (
    <div className="space-y-1.5" aria-label={score !== null ? `AlphaMissense score ${score.toFixed(3)} on a 0 to 1 scale` : 'AlphaMissense not scored'}>
      <div className="relative h-2.5 w-full overflow-visible">
        {/* Three calibrated zones */}
        <div className="flex h-2 w-full overflow-hidden rounded-[2px] border border-line">
          <div className="h-full bg-benign-soft" style={{ width: '34%' }} />
          <div className="h-full border-x border-line-strong bg-tint" style={{ width: '22.4%' }} />
          <div className="h-full bg-path-soft" style={{ width: '43.6%' }} />
        </div>

        {/* Score needle */}
        {pct !== null && (
          <span
            aria-hidden
            style={{ left: `${pct}%` }}
            className={`absolute -top-0.5 h-3 w-[3px] -translate-x-1/2 rounded-[1px] ring-2 ring-canvas ${markerColor}`}
          />
        )}
      </div>

      {/* Calibrated axis ticks */}
      <div className="relative h-3.5 font-mono text-[10px] text-ink-faint tabular">
        <span className="absolute left-0">0.0</span>
        <span className="absolute -translate-x-1/2" style={{ left: '34%' }}>0.34</span>
        <span className="absolute -translate-x-1/2" style={{ left: '56.4%' }}>0.564</span>
        <span className="absolute right-0">1.0</span>
      </div>
    </div>
  );
}

/**
 * ThermoMPNN monomer folding ΔΔG gauge (−3.0 to +3.0 kcal/mol, S669 sign convention).
 * Positive = destabilising (≥ +1.0 threshold); negative = stabilising.
 */
export function ThermoMpnnGauge({ ddg }: { ddg: number | null }) {
  const MIN = -3;
  const MAX = 3;
  const toPct = (v: number) => ((clamp(v, MIN, MAX) - MIN) / (MAX - MIN)) * 100;
  const pct = ddg !== null ? toPct(ddg) : null;
  const markerColor =
    ddg === null
      ? 'bg-line-strong'
      : ddg >= 1
        ? 'bg-path'
        : ddg <= -1
          ? 'bg-benign'
          : 'bg-ink';

  return (
    <div className="space-y-1.5" aria-label={ddg !== null ? `ThermoMPNN delta-delta-G ${ddg.toFixed(2)} kcal per mol` : 'ThermoMPNN not scored'}>
      <div className="relative h-2.5 w-full overflow-visible">
        <div className="flex h-2 w-full overflow-hidden rounded-[2px] border border-line">
          {/* Stabilising: −3 to −1 (33.3%) */}
          <div className="h-full bg-benign-soft" style={{ width: '33.33%' }} />
          {/* Neutral: −1 to +1 (33.3%) */}
          <div className="h-full border-x border-line-strong bg-tint" style={{ width: '33.34%' }} />
          {/* Destabilising: +1 to +3 (33.3%) */}
          <div className="h-full bg-path-soft" style={{ width: '33.33%' }} />
        </div>

        {/* Center zero hairline */}
        <span aria-hidden className="absolute top-0 left-1/2 h-2 w-px -translate-x-1/2 bg-line-strong" />

        {/* Score needle */}
        {pct !== null && (
          <span
            aria-hidden
            style={{ left: `${pct}%` }}
            className={`absolute -top-0.5 h-3 w-[3px] -translate-x-1/2 rounded-[1px] ring-2 ring-canvas ${markerColor}`}
          />
        )}
      </div>

      <div className="relative h-3.5 font-mono text-[10px] text-ink-faint tabular">
        <span className="absolute left-0">−3</span>
        <span className="absolute -translate-x-1/2" style={{ left: '33.33%' }}>−1</span>
        <span className="absolute left-1/2 -translate-x-1/2">0</span>
        <span className="absolute -translate-x-1/2" style={{ left: '66.67%' }}>+1</span>
        <span className="absolute right-0">+3</span>
      </div>
    </div>
  );
}

/**
 * Zero-centered diverging bar for biophysical residue deltas (ΔV, ΔH, ΔQ).
 */
export function DeltaBar({
  delta,
  maxAbs,
}: {
  delta: number | null;
  maxAbs: number;
}) {
  const ratio = delta !== null ? clamp(Math.abs(delta) / maxAbs, 0, 1) : 0;
  const positive = delta !== null && delta > 0;
  const negative = delta !== null && delta < 0;

  return (
    <div className="relative flex h-2 w-full items-center" aria-hidden>
      {/* Track */}
      <div className="h-1 w-full bg-line/80" />
      {/* Zero tick */}
      <div className="absolute left-1/2 h-2.5 w-px -translate-x-1/2 bg-ink-faint" />
      {/* Directional fill */}
      {positive && ratio > 0 && (
        <div
          className="absolute left-1/2 h-1.5 bg-ink"
          style={{ width: `${ratio * 50}%` }}
        />
      )}
      {negative && ratio > 0 && (
        <div
          className="absolute right-1/2 h-1.5 bg-ink-muted"
          style={{ width: `${ratio * 50}%` }}
        />
      )}
    </div>
  );
}
