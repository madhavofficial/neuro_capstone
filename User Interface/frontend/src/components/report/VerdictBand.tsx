import { AlertTriangle, FlaskConical, SlidersHorizontal } from 'lucide-react';
import type { Report } from '../../lib/report';
import { Ext, LEAN_STYLE, Stars, VERDICT_STYLE } from '../ui';
import { AlphaMissenseGauge, ThermoMpnnGauge } from './Gauges';
import type { InspectorSection } from './Inspector';

export default function VerdictBand({
  report,
  onInspect,
}: {
  report: Report;
  onInspect: (section: InspectorSection) => void;
}) {
  const { verdict, identity, signals, clinvar } = report;
  const tone = VERDICT_STYLE[verdict.type];
  const clinvarSignal = signals.find((s) => s.id === 'clinvar');
  const amSignal = signals.find((s) => s.id === 'alphamissense');
  const ddgSignal = signals.find((s) => s.id === 'ddg');

  return (
    <section aria-labelledby="dossier-heading" className="space-y-0">
      {/* ── Journal-style masthead ────────────────────────────────────────── */}
      <header className="flex flex-col gap-5 border-b-2 border-ink pb-6 lg:flex-row lg:items-end lg:justify-between">
        <div className="min-w-0 space-y-2">
          <div className="flex flex-wrap items-center gap-x-3 gap-y-1">
            <span className="kicker">Variant Evidence Dossier</span>
            {verdict.hypothesis && (
              <span className="inline-flex items-center gap-1 border border-vus-line bg-vus-soft px-2 py-0.5 font-mono text-[11px] font-medium text-vus">
                <FlaskConical aria-hidden className="h-3 w-3" />
                HYPOTHESIS · NO LITERATURE RETRIEVED
              </span>
            )}
          </div>

          <div className="flex flex-wrap items-baseline gap-x-3.5 gap-y-1">
            <h1
              id="dossier-heading"
              className="font-serif text-[34px] font-medium leading-[1.08] tracking-[-0.02em] text-ink sm:text-[42px]"
            >
              {report.gene}{' '}
              <span className="font-mono text-[26px] font-medium tracking-normal text-ink-muted sm:text-[32px]">
                {report.variant}
              </span>
            </h1>
            {identity.proteinHgvs && (
              <span className="font-mono text-[13.5px] text-ink-subtle">
                {identity.proteinHgvs}
              </span>
            )}
          </div>

          {/* Locus & external registry links */}
          <div className="flex flex-wrap items-center gap-x-4 gap-y-1.5 pt-0.5 text-[12.5px] text-ink-subtle">
            {identity.codingHgvs && <span className="font-mono text-ink-muted">{identity.codingHgvs}</span>}
            {identity.genomic && <span className="font-mono">{identity.genomic}</span>}
            {identity.ids.length > 0 && (
              <span className="hidden text-line-strong sm:inline" aria-hidden>|</span>
            )}
            {identity.ids.map((id) => (
              <span key={`${id.label}-${id.value}`} className="inline-flex items-center gap-1">
                <span className="text-ink-faint">{id.label}</span>
                <Ext href={id.href} className="font-mono text-ink-muted">
                  {id.value}
                </Ext>
              </span>
            ))}
          </div>
        </div>

        {/* Verdict stamp + Provenance */}
        <div className="flex shrink-0 flex-wrap items-end justify-between gap-4 lg:flex-col lg:items-end">
          <div className={`border-l-[3px] pl-3.5 ${tone.border}`}>
            <p className="kicker">Integrated call</p>
            <p className={`mt-0.5 font-serif text-[26px] font-semibold leading-none tracking-[-0.015em] ${tone.text}`}>
              {verdict.headline}
            </p>
          </div>

          <button
            type="button"
            onClick={() => onInspect('provenance')}
            className="inline-flex items-center gap-1.5 font-mono text-[11.5px] text-ink-subtle underline decoration-line-strong underline-offset-4 transition-colors hover:text-ink hover:decoration-ink"
          >
            <SlidersHorizontal aria-hidden className="h-3 w-3" />
            Run provenance
          </button>
        </div>
      </header>

      {/* ── Calibrated independent signal strip (3 visual instruments) ──── */}
      <div className="grid grid-cols-1 divide-y divide-line border-b border-line md:grid-cols-3 md:divide-x md:divide-y-0">
        {/* 1. ClinVar */}
        <button
          type="button"
          onClick={() => onInspect('clinical')}
          className="group flex flex-col justify-between gap-3 py-5 text-left transition-colors hover:bg-tint/45 md:pr-6"
        >
          <div className="flex items-baseline justify-between gap-2">
            <span className="kicker">01 · ClinVar Registry</span>
            {clinvarSignal && (
              <span className={`font-mono text-[11px] font-medium ${LEAN_STYLE[clinvarSignal.lean].text}`}>
                {LEAN_STYLE[clinvarSignal.lean].label}
              </span>
            )}
          </div>

          <div className="space-y-1.5">
            <div className="flex items-center justify-between gap-3">
              <span className="font-serif text-[21px] font-medium leading-tight text-ink">
                {clinvarSignal?.value ?? 'No record'}
              </span>
              {clinvar.variantLevel && <Stars count={clinvar.stars} />}
            </div>
            <p className="text-[12.5px] leading-snug text-ink-subtle">
              {clinvar.variantLevel
                ? clinvar.reviewStatus ?? 'Review status not reported'
                : 'No variant-level ClinVar entry'}
            </p>
          </div>
        </button>

        {/* 2. AlphaMissense */}
        <button
          type="button"
          onClick={() => onInspect('clinical')}
          className="group flex flex-col justify-between gap-3 py-5 text-left transition-colors hover:bg-tint/45 md:px-6"
        >
          <div className="flex items-baseline justify-between gap-2">
            <span className="kicker">02 · AlphaMissense</span>
            {amSignal && (
              <span className={`font-mono text-[11px] font-medium ${LEAN_STYLE[amSignal.lean].text}`}>
                {LEAN_STYLE[amSignal.lean].label}
              </span>
            )}
          </div>

          <div className="space-y-2.5">
            <div className="flex items-baseline justify-between gap-2">
              <span className="font-mono text-[21px] font-semibold leading-none tabular text-ink">
                {amSignal?.value ?? 'Not scored'}
              </span>
              <span className="text-[11.5px] text-ink-faint">0–1 pathogenicity</span>
            </div>
            <AlphaMissenseGauge score={amSignal?.numeric ?? null} />
          </div>
        </button>

        {/* 3. ThermoMPNN ΔΔG */}
        <button
          type="button"
          onClick={() => onInspect('biophysics')}
          className="group flex flex-col justify-between gap-3 py-5 text-left transition-colors hover:bg-tint/45 md:pl-6"
        >
          <div className="flex items-baseline justify-between gap-2">
            <span className="kicker">03 · ThermoMPNN ΔΔG</span>
            {ddgSignal && (
              <span className={`font-mono text-[11px] font-medium ${LEAN_STYLE[ddgSignal.lean].text}`}>
                {LEAN_STYLE[ddgSignal.lean].label}
              </span>
            )}
          </div>

          <div className="space-y-2.5">
            <div className="flex items-baseline justify-between gap-2">
              <span className="font-mono text-[21px] font-semibold leading-none tabular text-ink">
                {ddgSignal?.value ?? 'Not scored'}
              </span>
              <span className="text-[11.5px] text-ink-faint">+ destabilising</span>
            </div>
            <ThermoMpnnGauge ddg={ddgSignal?.numeric ?? null} />
          </div>
        </button>
      </div>

      {/* Concordance bar + collapsible warnings */}
      <div className="flex flex-col gap-2 border-b border-line py-3 sm:flex-row sm:items-center sm:justify-between">
        <p className="text-[13px] text-ink-muted">
          <span className="font-medium text-ink">Concordance:</span> {report.concordance}
        </p>

        {report.provenance.warnings.length > 0 && (
          <details className="group">
            <summary className="flex cursor-pointer list-none items-center gap-1.5 font-mono text-[11.5px] font-medium text-vus marker:hidden">
              <AlertTriangle aria-hidden className="h-3.5 w-3.5" />
              {report.provenance.warnings.length} pipeline notice{report.provenance.warnings.length === 1 ? '' : 's'}
            </summary>
            <ul className="mt-2 space-y-1 border-l-2 border-vus-line pl-3 text-[12.5px] text-ink-muted">
              {report.provenance.warnings.map((w) => (
                <li key={w}>{w}</li>
              ))}
            </ul>
          </details>
        )}
      </div>
    </section>
  );
}
