import { useMemo, useState } from 'react';
import { ArrowUpRight } from 'lucide-react';
import type { AnalyzeResponse } from '../../types';
import { buildReport, fixed, plddtBand, signed } from '../../lib/report';
import ProteinViewer from '../ProteinViewer';
import SequenceTrack from '../SequenceTrack';
import { Bar, Empty, Ext, Stars } from '../ui';
import { CitedText } from './Citations';
import { DeltaBar } from './Gauges';
import Inspector, { type InspectorSection } from './Inspector';
import VerdictBand from './VerdictBand';

const DELTA_SCALE: Record<string, number> = {
  'Side-chain volume': 120,
  Hydrophobicity: 9,
  Charge: 2,
};

function formatLostGained(lost: number, gained: number): string {
  const l = lost > 0 ? `−${lost}` : '0';
  const g = gained > 0 ? `+${gained}` : '0';
  return `${l} / ${g}`;
}

export default function ReportWorkspace({ data }: { data: AnalyzeResponse }) {
  const report = useMemo(() => buildReport(data), [data]);
  const [inspector, setInspector] = useState<InspectorSection | null>(null);

  const { verdict, clinvar, physics, papers, reasoning, geneLevel, variantRecords, retrievedPmids } = report;
  const narrativeParagraphs = reasoning.narrative ? reasoning.narrative.split(/\n{2,}/) : [];

  return (
    <>
      <article className="space-y-0">
        {/* Masthead + 3 calibrated predictor instruments */}
        <VerdictBand report={report} onInspect={setInspector} />

        {/* ── Asymmetric two-column dossier ───────────────────────────────── */}
        <div className="grid grid-cols-1 gap-10 pt-8 lg:grid-cols-[minmax(0,1.12fr)_minmax(380px,0.88fr)] lg:gap-0">
          {/* ── LEFT COLUMN: Editorial Research Dossier ───────────────────── */}
          <div className="min-w-0 space-y-10 lg:border-r lg:border-line lg:pr-9">
            {/* § 01 Clinical & Mechanistic Synthesis */}
            <section aria-labelledby="sec-synthesis" className="space-y-5">
              <SectionHeader
                index="01"
                id="sec-synthesis"
                title="Clinical & mechanistic synthesis"
              />

              {/* Editorial serif lead-in */}
              <p className="font-serif text-[20px] leading-[1.48] text-ink">
                <CitedText text={verdict.bottomLine ?? verdict.description} retrieved={retrievedPmids} />
              </p>

              {/* Molecular mechanism inset */}
              {reasoning.mechanism && (
                <div className="border-l-2 border-ink bg-tint/60 px-4 py-3.5 space-y-1.5">
                  <div className="flex flex-wrap items-baseline justify-between gap-2">
                    <span className="kicker text-ink-subtle">Proposed mechanism</span>
                    {reasoning.mechanism.motif && (
                      <span className="font-mono text-[11.5px] text-ink-subtle">
                        {reasoning.mechanism.motif}
                      </span>
                    )}
                  </div>
                  <h3 className="text-[14.5px] font-semibold text-ink">
                    {reasoning.mechanism.title}
                  </h3>
                  {reasoning.mechanism.rationale && (
                    <p className="text-[13.5px] leading-relaxed text-ink-muted">
                      <CitedText text={reasoning.mechanism.rationale} retrieved={retrievedPmids} />
                    </p>
                  )}
                </div>
              )}

              {/* Grounded synthesis prose directly on the dossier */}
              {narrativeParagraphs.length > 0 && (
                <div className="space-y-3.5 text-[14.5px] leading-[1.7] text-ink-muted">
                  <h3 className="kicker text-ink-subtle">Grounded synthesis</h3>
                  {narrativeParagraphs.map((para, i) => (
                    <p key={i}>
                      <CitedText text={para.trim()} retrieved={retrievedPmids} />
                    </p>
                  ))}
                </div>
              )}

              {reasoning.phenotypes.length > 0 && (
                <div className="space-y-2">
                  <h3 className="kicker">Associated phenotypes</h3>
                  <ul className="flex flex-wrap gap-2">
                    {reasoning.phenotypes.map((phenotype) => (
                      <li
                        key={phenotype.disease}
                        className="rounded-md border border-line bg-canvas/50 px-2.5 py-1 text-[12.5px] text-ink-muted"
                      >
                        {phenotype.disease}
                        {phenotype.confidence ? ` · ${phenotype.confidence}` : ''}
                      </li>
                    ))}
                  </ul>
                </div>
              )}

              {reasoning.model && (
                <p className="font-mono text-[11px] text-ink-faint">
                  Synthesis model: {reasoning.model}
                  {reasoning.confidence ? ` · ${reasoning.confidence}` : ''}
                </p>
              )}
            </section>

            {/* § 02 Retrieved Literature */}
            <section aria-labelledby="sec-literature" className="space-y-4 border-t border-line pt-8">
              <SectionHeader
                index="02"
                id="sec-literature"
                title="Retrieved literature"
                meta={
                  papers.length > 0
                    ? `${papers.length} ${papers.length === 1 ? 'publication' : 'publications'}`
                    : report.litvarCount !== null
                      ? `${report.litvarCount.toLocaleString('en-US')} LitVar mentions`
                      : undefined
                }
                action={
                  papers.length > 0
                    ? {
                        label: `All ${papers.length} ${papers.length === 1 ? 'publication' : 'publications'}`,
                        onClick: () => setInspector('literature'),
                      }
                    : undefined
                }
              />

              {papers.length > 0 ? (
                <ol className="divide-y divide-line border-t border-line">
                  {papers.slice(0, 4).map((paper, idx) => (
                    <li key={`${paper.pmid ?? 'paper'}-${idx}`} className="grid grid-cols-[2rem_minmax(0,1fr)] gap-3 py-4">
                      <span className="font-mono text-[12px] text-ink-faint tabular pt-0.5">
                        [{String(idx + 1).padStart(2, '0')}]
                      </span>
                      <div className="min-w-0 space-y-1.5">
                        <div className="flex flex-wrap items-baseline justify-between gap-2">
                          <h3 className="font-serif text-[16px] font-medium leading-snug text-ink">
                            {paper.title}
                          </h3>
                          {paper.pmid && (
                            <Ext
                              href={`https://pubmed.ncbi.nlm.nih.gov/${paper.pmid}/`}
                              className="shrink-0 font-mono text-[11.5px] text-ink-subtle"
                            >
                              PMID {paper.pmid}
                            </Ext>
                          )}
                        </div>
                        {paper.text && (
                          <p className="text-[13.5px] leading-relaxed text-ink-muted line-clamp-2">
                            {paper.text}
                          </p>
                        )}
                      </div>
                    </li>
                  ))}
                </ol>
              ) : (
                <Empty>
                  No matching publications were retrieved for {report.gene} {report.variant}.
                </Empty>
              )}
            </section>

            {/* § 03 Clinical & Gene-Level Context */}
            <section aria-labelledby="sec-clinical" className="space-y-5 border-t border-line pt-8">
              <SectionHeader
                index="03"
                id="sec-clinical"
                title="Clinical & gene-level context"
                action={{ label: 'Full clinical record', onClick: () => setInspector('clinical') }}
              />

              {clinvar.conditions.length > 0 && (
                <div className="space-y-2">
                  <div className="flex items-center justify-between">
                    <span className="kicker">ClinVar reported conditions</span>
                    {clinvar.variantLevel && <Stars count={clinvar.stars} />}
                  </div>
                  <p className="text-[14px] leading-relaxed text-ink">
                    {clinvar.conditions.join(' · ')}
                  </p>
                </div>
              )}

              {/* Variant-specific records (strictly for this variant, never gene-level) */}
              <div className="space-y-3 border-t border-line pt-4">
                <span className="kicker">Variant-specific records · {report.variant} only</span>
                <dl className="grid grid-cols-2 gap-x-6 gap-y-3 sm:grid-cols-3">
                  <div>
                    <dt className="label">LitVar</dt>
                    <dd className="mt-0.5 font-mono text-[14px] font-semibold tabular text-ink">
                      {variantRecords.litvar !== null ? variantRecords.litvar.toLocaleString('en-US') : '—'}
                    </dd>
                    <dd className="text-[11.5px] text-ink-faint">publications</dd>
                  </div>
                  <div>
                    <dt className="label">Ensembl (variant)</dt>
                    <dd className="mt-0.5 font-mono text-[14px] font-semibold tabular text-ink">
                      {variantRecords.ensemblPhenotypes !== null
                        ? variantRecords.ensemblPhenotypes.toLocaleString('en-US')
                        : '—'}
                    </dd>
                    <dd className="text-[11.5px] text-ink-faint">phenotype records</dd>
                  </div>
                  <div>
                    <dt className="label">UniProt (variant)</dt>
                    <dd className="mt-0.5 font-mono text-[14px] font-semibold tabular text-ink">
                      {variantRecords.uniprotAnnotations !== null
                        ? variantRecords.uniprotAnnotations.toLocaleString('en-US')
                        : '—'}
                    </dd>
                    <dd className="text-[11.5px] text-ink-faint">curated annotations</dd>
                  </div>
                  <div>
                    <dt className="label">LOVD</dt>
                    <dd className="mt-0.5 font-mono text-[14px] font-semibold tabular text-ink">
                      {variantRecords.lovdEntries !== null
                        ? variantRecords.lovdEntries.toLocaleString('en-US')
                        : 'Not found'}
                    </dd>
                    <dd className="text-[11.5px] text-ink-faint">
                      {variantRecords.lovdEntries !== null ? 'database entries' : 'no locus record'}
                    </dd>
                  </div>
                  <div>
                    <dt className="label">ClinGen Registry</dt>
                    <dd className="mt-0.5 font-mono text-[13.5px] font-semibold text-ink">
                      {variantRecords.clingenId ? (
                        <Ext href={variantRecords.clingenHref}>{variantRecords.clingenId}</Ext>
                      ) : (
                        'Unregistered'
                      )}
                    </dd>
                    <dd className="text-[11.5px] text-ink-faint">
                      {variantRecords.clingenId ? 'canonical allele ID' : 'no allele ID'}
                    </dd>
                  </div>
                </dl>
              </div>

              {/* Gene-level associations (explicitly separated from variant-specific counts) */}
              {geneLevel.opentargets.length > 0 && (
                <div className="space-y-3 border-t border-line pt-4">
                  <div className="flex items-baseline justify-between gap-2">
                    <span className="kicker">Gene-level · {report.gene} overall (Open Targets)</span>
                    {geneLevel.opentargetsTotal !== null && (
                      <span className="font-mono text-[11.5px] text-ink-faint tabular">
                        {geneLevel.opentargetsTotal} validated
                      </span>
                    )}
                  </div>
                  <ul className="space-y-2.5">
                    {geneLevel.opentargets.slice(0, 4).map((d) => (
                      <li key={d.name} className="space-y-1">
                        <div className="flex items-baseline justify-between gap-3 text-[13.5px]">
                          <span className="text-ink">{d.name}</span>
                          <span className="font-mono text-[12px] text-ink-subtle tabular">{d.display}</span>
                        </div>
                        <Bar value={d.value} />
                      </li>
                    ))}
                  </ul>
                </div>
              )}
            </section>
          </div>

          {/* ── RIGHT COLUMN: Sticky Molecular Specimen ───────────────────── */}
          <aside
            aria-label="Molecular specimen"
            className="min-w-0 lg:pl-9"
          >
            <div className="space-y-4 lg:sticky lg:top-[4.25rem]">
              {/* Specimen header */}
              <div className="flex items-baseline justify-between gap-2 border-b border-line pb-2">
                <span className="kicker text-ink">Molecular Specimen</span>
                <button
                  type="button"
                  onClick={() => setInspector('structure')}
                  className="inline-flex items-center gap-1 font-mono text-[11.5px] text-ink-subtle transition-colors hover:text-ink"
                >
                  Expand 3D & chain
                  <ArrowUpRight aria-hidden className="h-3 w-3" />
                </button>
              </div>

              {/* 3D AlphaFold viewport */}
              {data.pdb_content ? (
                <div className="space-y-3">
                  <ProteinViewer
                    pdbContent={data.pdb_content}
                    variant={report.variant}
                    height={295}
                  />

                  <div className="space-y-1.5">
                    <div className="flex items-baseline justify-between">
                      <span className="kicker">Local sequence window</span>
                      {physics.wtResidue && physics.mutResidue && (
                        <span className="font-mono text-[11.5px] text-ink-muted">
                          {physics.wtResidue} → {physics.mutResidue}
                        </span>
                      )}
                    </div>
                    <SequenceTrack pdbContent={data.pdb_content} variant={report.variant} flank={14} />
                  </div>
                </div>
              ) : (
                <Empty>No 3D coordinates were returned for this variant.</Empty>
              )}

              {/* Biophysical perturbations (diverging shift bars) */}
              {physics.available && (
                <div className="space-y-3 border-t border-line pt-5">
                  <div className="flex items-baseline justify-between gap-2">
                    <span className="kicker">Biophysical perturbations</span>
                    <button
                      type="button"
                      onClick={() => setInspector('biophysics')}
                      className="font-mono text-[11.5px] text-ink-subtle underline decoration-line-strong underline-offset-4 hover:text-ink"
                    >
                      Stability audit
                    </button>
                  </div>

                  <ul className="space-y-3.5">
                    {physics.rows.map((row) => (
                      <li key={row.label} className="space-y-1">
                        <div className="flex items-baseline justify-between gap-2 text-[12.5px]">
                          <span className="font-medium text-ink">
                            {row.label}
                            {row.unit && <span className="ml-1 font-normal text-ink-faint">({row.unit})</span>}
                          </span>
                          <span className="font-mono tabular">
                            <span className="text-ink-faint">{fixed(row.wt)} → {fixed(row.mut)}</span>
                            <span className="ml-2 font-semibold text-ink">{signed(row.delta)}</span>
                          </span>
                        </div>
                        <DeltaBar delta={row.delta} maxAbs={DELTA_SCALE[row.label] ?? 100} />
                      </li>
                    ))}
                    {physics.deltaAggregation !== null && (
                      <li className="space-y-1">
                        <div className="flex items-baseline justify-between gap-2 text-[12.5px]">
                          <span className="font-medium text-ink">
                            Aggregation
                            <span className="ml-1 font-normal text-ink-faint">(AGGRESCAN Δa4v)</span>
                          </span>
                          <span className="font-mono font-semibold tabular text-ink">
                            {signed(physics.deltaAggregation, 3)}
                          </span>
                        </div>
                        <DeltaBar delta={physics.deltaAggregation} maxAbs={0.5} />
                      </li>
                    )}
                  </ul>
                </div>
              )}

              {/* Site context telemetry strip */}
              <dl className="grid grid-cols-3 gap-3 border-t border-line pt-4">
                <div>
                  <dt className="kicker">Site pLDDT</dt>
                  <dd className="mt-0.5 font-mono text-[15px] font-semibold tabular text-ink">
                    {physics.site.plddt !== null ? physics.site.plddt.toFixed(1) : '—'}
                  </dd>
                  <dd className="text-[11.5px] text-ink-subtle">{plddtBand(physics.site.plddt)}</dd>
                </div>
                <div>
                  <dt className="kicker">WT SASA</dt>
                  <dd className="mt-0.5 font-mono text-[15px] font-semibold tabular text-ink">
                    {physics.site.sasa !== null ? `${physics.site.sasa.toFixed(1)} Å²` : '—'}
                  </dd>
                  <dd className="text-[11.5px] text-ink-subtle">{physics.site.exposure ?? '—'}</dd>
                </div>
                <div>
                  <dt className="kicker">H-bonds</dt>
                  <dd className="mt-0.5 font-mono text-[15px] font-semibold tabular text-ink">
                    {physics.audit
                      ? formatLostGained(physics.audit.hBondsLost ?? 0, physics.audit.hBondsGained ?? 0)
                      : '—'}
                  </dd>
                  <dd className="text-[11.5px] text-ink-subtle">
                    {physics.audit ? (physics.audit.backboneStrain ?? 'None detected') : '—'}
                  </dd>
                </div>
              </dl>
            </div>
          </aside>
        </div>
      </article>

      {/* Slide-over inspector sheet for full deep dives */}
      <Inspector
        report={report}
        pdbContent={data.pdb_content ?? null}
        section={inspector}
        onClose={() => setInspector(null)}
      />
    </>
  );
}

function SectionHeader({
  index,
  id,
  title,
  meta,
  action,
}: {
  index: string;
  id: string;
  title: string;
  meta?: string;
  action?: { label: string; onClick: () => void };
}) {
  return (
    <header className="flex flex-wrap items-baseline justify-between gap-2">
      <div className="flex items-baseline gap-2.5">
        <span className="font-mono text-[12px] text-ink-faint">{index}</span>
        <h2 id={id} className="font-serif text-[21px] font-medium tracking-[-0.015em] text-ink">
          {title}
        </h2>
        {meta && <span className="font-mono text-[11.5px] text-ink-faint">· {meta}</span>}
      </div>

      {action && (
        <button
          type="button"
          onClick={action.onClick}
          className="inline-flex items-center gap-1 font-mono text-[11.5px] text-ink-subtle underline decoration-line-strong underline-offset-4 transition-colors hover:text-ink hover:decoration-ink"
        >
          {action.label}
        </button>
      )}
    </header>
  );
}
