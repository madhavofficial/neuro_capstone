import { useEffect, useId, useRef } from 'react';
import { X } from 'lucide-react';
import type { Report } from '../../lib/report';
import { fixed, plddtBand, signed } from '../../lib/report';
import ProteinViewer from '../ProteinViewer';
import SequenceTrack from '../SequenceTrack';
import { Bar, Empty, Ext, LEAN_STYLE, LeanDot, Stars, Stat } from '../ui';
import { CitedText, PmidLink } from './Citations';

export type InspectorSection =
  | 'structure'
  | 'clinical'
  | 'biophysics'
  | 'literature'
  | 'interpretation'
  | 'provenance';

const SECTIONS: { id: InspectorSection; label: string }[] = [
  { id: 'structure', label: 'Structure' },
  { id: 'clinical', label: 'Clinical' },
  { id: 'biophysics', label: 'Biophysics' },
  { id: 'literature', label: 'Literature' },
  { id: 'interpretation', label: 'Reasoning' },
  { id: 'provenance', label: 'Provenance' },
];

interface InspectorProps {
  report: Report;
  pdbContent: string | null;
  section: InspectorSection | null;
  onSelect: (section: InspectorSection) => void;
  onClose: () => void;
}

export default function Inspector({
  report,
  pdbContent,
  section,
  onSelect,
  onClose,
}: InspectorProps) {
  const dialogRef = useRef<HTMLDialogElement>(null);
  const bodyRef = useRef<HTMLDivElement>(null);
  const titleId = useId();
  const open = section !== null;

  // Sync open state with native <dialog>.showModal() / close()
  useEffect(() => {
    const dialog = dialogRef.current;
    if (!dialog) return;

    if (open && !dialog.open) {
      dialog.showModal();
    } else if (!open && dialog.open) {
      dialog.close();
    }
  }, [open]);

  // Reset scroll position when switching sections inside the sheet
  useEffect(() => {
    if (section && bodyRef.current) {
      bodyRef.current.scrollTop = 0;
    }
  }, [section]);

  // Fallback light-dismiss for browsers without native <dialog closedby="any">
  useEffect(() => {
    const dialog = dialogRef.current;
    if (!dialog || 'closedBy' in HTMLDialogElement.prototype) return;

    const isOutside = (e: PointerEvent) => {
      const rect = dialog.getBoundingClientRect();
      return (
        e.clientX < rect.left ||
        e.clientX > rect.right ||
        e.clientY < rect.top ||
        e.clientY > rect.bottom
      );
    };

    let pressedOutside = false;
    const onDown = (e: PointerEvent) => {
      pressedOutside = isOutside(e);
    };
    const onUp = (e: PointerEvent) => {
      if (pressedOutside && isOutside(e)) {
        dialog.close();
      }
      pressedOutside = false;
    };

    dialog.addEventListener('pointerdown', onDown);
    dialog.addEventListener('pointerup', onUp);
    return () => {
      dialog.removeEventListener('pointerdown', onDown);
      dialog.removeEventListener('pointerup', onUp);
    };
  }, []);

  const handleClose = () => {
    if (dialogRef.current) {
      dialogRef.current.returnValue = '';
    }
    onClose();
  };

  return (
    <dialog
      ref={dialogRef}
      {...({ closedby: 'any' } as Record<string, string>)}
      aria-labelledby={titleId}
      onClose={handleClose}
      className="sheet"
    >
      {/* Header */}
      <header className="shrink-0 border-b border-line bg-canvas px-6 pt-5">
        <div className="flex items-start justify-between gap-4">
          <div className="min-w-0">
            <p className="kicker">Evidence inspector</p>
            <h1 id={titleId} className="mt-0.5 truncate font-serif text-[22px] font-medium tracking-[-0.015em] text-ink">
              {report.gene}{' '}
              <span className="font-mono text-[18px] font-medium text-ink-muted">{report.variant}</span>
            </h1>
          </div>

          <button
            type="button"
            onClick={() => dialogRef.current?.close()}
            aria-label="Close inspector"
            className="grid h-8 w-8 shrink-0 place-items-center rounded-[4px] border border-line bg-surface text-ink-muted transition-colors hover:border-ink hover:text-ink"
          >
            <X className="h-4 w-4" />
          </button>
        </div>

        {/* Section switcher */}
        <nav aria-label="Inspector sections" className="-mb-px mt-4 flex gap-1 overflow-x-auto">
          {SECTIONS.map((item) => {
            const active = section === item.id;
            return (
              <button
                key={item.id}
                type="button"
                aria-current={active ? 'page' : undefined}
                onClick={() => onSelect(item.id)}
                className={`shrink-0 border-b-2 px-3 py-2 text-[13px] font-medium transition-colors ${
                  active
                    ? 'border-ink text-ink'
                    : 'border-transparent text-ink-subtle hover:text-ink'
                }`}
              >
                {item.label}
              </button>
            );
          })}
        </nav>
      </header>

      {/* Body */}
      <div ref={bodyRef} className="flex-1 overflow-y-auto px-6 py-6">
        {section === 'structure' && (
          <StructureDetail report={report} pdbContent={pdbContent} />
        )}
        {section === 'clinical' && <ClinicalDetail report={report} />}
        {section === 'biophysics' && <BiophysicsDetail report={report} />}
        {section === 'literature' && <LiteratureDetail report={report} />}
        {section === 'interpretation' && <InterpretationDetail report={report} />}
        {section === 'provenance' && <ProvenanceDetail report={report} />}
      </div>
    </dialog>
  );
}

/* ── Section views ───────────────────────────────────────────────────────── */

function StructureDetail({ report, pdbContent }: { report: Report; pdbContent: string | null }) {
  const { site } = report.physics;

  return (
    <div className="space-y-6">
      {pdbContent ? (
        <ProteinViewer pdbContent={pdbContent} variant={report.variant} height={460} />
      ) : (
        <Empty>No 3D coordinates were returned for this variant.</Empty>
      )}

      <dl className="grid grid-cols-2 gap-4 rounded-lg border border-line bg-canvas/50 p-4 sm:grid-cols-4">
        <Stat
          label="Site pLDDT"
          value={site.plddt !== null ? site.plddt.toFixed(1) : '—'}
          sub={plddtBand(site.plddt)}
        />
        <Stat
          label="Wild-type SASA"
          value={site.sasa !== null ? `${site.sasa.toFixed(1)} Å²` : '—'}
          sub={site.exposure ?? 'Exposure not reported'}
        />
        <Stat label="Secondary structure" value={site.secondary ?? '—'} />
        <Stat
          label="Substitution"
          value={
            report.physics.wtResidue && report.physics.mutResidue
              ? `${report.physics.wtResidue} → ${report.physics.mutResidue}`
              : report.variant
          }
          mono
        />
      </dl>

      {pdbContent && (
        <div className="space-y-2">
          <h2 className="text-[14px] font-semibold text-ink">Full chain sequence</h2>
          <SequenceTrack pdbContent={pdbContent} variant={report.variant} />
        </div>
      )}
    </div>
  );
}

function ClinicalDetail({ report }: { report: Report }) {
  const { clinvar, geneLevel, coverage, lovd, litvarCount, signals } = report;
  const amSignal = signals.find((s) => s.id === 'alphamissense');

  return (
    <div className="space-y-7">
      {/* ClinVar */}
      <section className="space-y-3">
        <div className="flex items-baseline justify-between gap-2">
          <h2 className="text-[14px] font-semibold text-ink">ClinVar</h2>
          {clinvar.accession && (
            <Ext href={clinvar.href} className="font-mono text-[12px] text-ink-subtle">
              {clinvar.accession}
            </Ext>
          )}
        </div>

        <div className="rounded-lg border border-line p-4">
          {clinvar.variantLevel && clinvar.significance ? (
            <div className="space-y-3">
              <div className="flex flex-wrap items-center justify-between gap-2">
                <span className="text-[15px] font-semibold text-ink">{clinvar.significance}</span>
                <Stars count={clinvar.stars} />
              </div>
              {clinvar.reviewStatus && (
                <p className="text-[13px] text-ink-subtle">{clinvar.reviewStatus}</p>
              )}
              {clinvar.conditions.length > 0 && (
                <div className="border-t border-line pt-3">
                  <p className="label">Reported conditions</p>
                  <ul className="mt-1.5 flex flex-wrap gap-1.5">
                    {clinvar.conditions.map((c) => (
                      <li key={c} className="rounded-md border border-line bg-canvas px-2.5 py-1 text-[12.5px] text-ink-muted">
                        {c}
                      </li>
                    ))}
                  </ul>
                </div>
              )}
            </div>
          ) : (
            <p className="text-[13.5px] text-ink-subtle">
              {clinvar.significance
                ? `No exact variant record in ClinVar. Gene-level summary: ${clinvar.significance}.`
                : 'This variant has no record in ClinVar.'}
            </p>
          )}
        </div>
      </section>

      {/* AlphaMissense */}
      {amSignal && (
        <section className="space-y-3">
          <h2 className="text-[14px] font-semibold text-ink">AlphaMissense</h2>
          <div className="flex items-center justify-between rounded-lg border border-line p-4">
            <div className="flex items-center gap-2.5">
              <LeanDot lean={amSignal.lean} />
              <div>
                <p className="text-[15px] font-semibold tabular text-ink">{amSignal.value}</p>
                <p className="text-[12.5px] text-ink-subtle">{amSignal.detail}</p>
              </div>
            </div>
            <span className={`text-[12.5px] font-medium ${LEAN_STYLE[amSignal.lean].text}`}>
              {LEAN_STYLE[amSignal.lean].label}
            </span>
          </div>
        </section>
      )}

      {/* Registry coverage */}
      {(coverage.length > 0 || lovd || litvarCount !== null) && (
        <section className="space-y-3">
          <h2 className="text-[14px] font-semibold text-ink">Database coverage</h2>
          <div className="rounded-lg border border-line p-4 space-y-3">
            {coverage.length > 0 && (
              <div className="flex flex-wrap gap-2">
                {coverage.map((item) => (
                  <span
                    key={item.name}
                    className={`inline-flex items-center gap-1.5 rounded-md border px-2.5 py-1 text-[12.5px] font-medium ${
                      item.found
                        ? 'border-line-strong bg-surface text-ink'
                        : 'border-line bg-canvas text-ink-faint'
                    }`}
                  >
                    <span className={`h-1.5 w-1.5 rounded-full ${item.found ? 'bg-ink' : 'bg-line-strong'}`} />
                    {item.name}
                  </span>
                ))}
              </div>
            )}
            <dl className="grid grid-cols-2 gap-4 pt-1 text-[13px]">
              {litvarCount !== null && (
                <Stat label="LitVar mentions" value={litvarCount.toLocaleString('en-US')} />
              )}
              {lovd?.found !== null && lovd?.found !== undefined && (
                <Stat label="LOVD entries" value={lovd.found.toLocaleString('en-US')} sub={lovd.relevance ?? undefined} />
              )}
            </dl>
          </div>
        </section>
      )}

      {/* Gene-level disease associations */}
      {(geneLevel.opentargets.length > 0 || geneLevel.ensembl.length > 0) && (
        <section className="space-y-4">
          <div>
            <h2 className="text-[14px] font-semibold text-ink">Gene-level disease associations</h2>
            <p className="mt-0.5 text-[12.5px] text-ink-subtle">
              Associations for {report.gene} overall, not specific to {report.variant}.
            </p>
          </div>

          {geneLevel.opentargets.length > 0 && (
            <div className="rounded-lg border border-line p-4 space-y-3">
              <div className="flex items-baseline justify-between">
                <h3 className="text-[13px] font-semibold text-ink-muted">Open Targets</h3>
                {geneLevel.opentargetsTotal !== null && (
                  <span className="text-[12px] text-ink-faint tabular">{geneLevel.opentargetsTotal} validated</span>
                )}
              </div>
              <ul className="space-y-2.5">
                {geneLevel.opentargets.map((d) => (
                  <li key={d.name} className="space-y-1">
                    <div className="flex items-baseline justify-between gap-3 text-[13px]">
                      <span className="text-ink">{d.name}</span>
                      <span className="font-mono text-[12px] text-ink-subtle tabular">{d.display}</span>
                    </div>
                    <Bar value={d.value} />
                  </li>
                ))}
              </ul>
            </div>
          )}

          {geneLevel.ensembl.length > 0 && (
            <div className="rounded-lg border border-line p-4 space-y-2.5">
              <div className="flex items-baseline justify-between">
                <h3 className="text-[13px] font-semibold text-ink-muted">Ensembl phenotype records</h3>
                {geneLevel.ensemblTotal !== null && (
                  <span className="text-[12px] text-ink-faint tabular">{geneLevel.ensemblTotal} total</span>
                )}
              </div>
              <ul className="divide-y divide-line text-[13px]">
                {geneLevel.ensembl.map((d) => (
                  <li key={d.name} className="flex items-baseline justify-between gap-3 py-1.5 first:pt-0 last:pb-0">
                    <span className="text-ink">{d.name}</span>
                    <span className="font-mono text-[12px] text-ink-subtle tabular">{d.display} records</span>
                  </li>
                ))}
              </ul>
            </div>
          )}
        </section>
      )}
    </div>
  );
}

function formatLostGained(lost: number, gained: number): string {
  const l = lost > 0 ? `−${lost}` : '0';
  const g = gained > 0 ? `+${gained}` : '0';
  return `${l} / ${g}`;
}

function BiophysicsDetail({ report }: { report: Report }) {
  const { physics } = report;

  if (!physics.available && physics.ddg === null) {
    return <Empty>No biophysical or structural stability metrics were returned for this variant.</Empty>;
  }

  return (
    <div className="space-y-7">
      {/* ThermoMPNN */}
      <section className="space-y-2">
        <h2 className="text-[14px] font-semibold text-ink">Folding stability (ThermoMPNN)</h2>
        <div className="rounded-lg border border-line p-4">
          <div className="flex flex-wrap items-baseline justify-between gap-2">
            <span className="font-mono text-[18px] font-semibold tabular text-ink">
              {physics.ddg !== null ? `${signed(physics.ddg, 2)} kcal/mol` : 'Not scored'}
            </span>
            <span className="text-[12.5px] text-ink-subtle">
              {physics.ddg !== null
                ? physics.ddg >= 1
                  ? 'Destabilising (≥ +1.0 kcal/mol)'
                  : physics.ddg <= -1
                    ? 'Stabilising (≤ −1.0 kcal/mol)'
                    : 'Neutral range (−1.0 to +1.0 kcal/mol)'
                : physics.ddgStatus ?? 'Unavailable'}
            </span>
          </div>
          <p className="mt-2 text-[12.5px] text-ink-subtle">
            Monomer folding ΔΔG uses the S669 sign convention (positive values indicate destabilisation).
          </p>
        </div>
      </section>

      {/* Amino-acid deltas */}
      {physics.available && (
        <section className="space-y-2">
          <h2 className="text-[14px] font-semibold text-ink">Residue property deltas</h2>
          <div className="overflow-hidden rounded-lg border border-line">
            <table className="w-full border-collapse text-left text-[13px]">
              <thead className="border-b border-line bg-canvas text-[12px] font-medium text-ink-subtle">
                <tr>
                  <th className="px-4 py-2.5">Property</th>
                  <th className="px-4 py-2.5 text-right">Wild type ({physics.wtResidue ?? 'WT'})</th>
                  <th className="px-4 py-2.5 text-right">Variant ({physics.mutResidue ?? 'Mut'})</th>
                  <th className="px-4 py-2.5 text-right">Delta</th>
                </tr>
              </thead>
              <tbody className="divide-y divide-line">
                {physics.rows.map((row) => (
                  <tr key={row.label}>
                    <td className="px-4 py-2.5 font-medium text-ink">
                      {row.label}
                      {row.unit && <span className="ml-1 font-normal text-ink-faint">({row.unit})</span>}
                    </td>
                    <td className="px-4 py-2.5 text-right font-mono tabular text-ink-muted">{fixed(row.wt)}</td>
                    <td className="px-4 py-2.5 text-right font-mono tabular text-ink-muted">{fixed(row.mut)}</td>
                    <td className="px-4 py-2.5 text-right font-mono font-semibold tabular text-ink">
                      {signed(row.delta)}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <p className="text-[12.5px] text-ink-subtle">
            Residue property changes are computed from reference tables against the wild-type AlphaFold model and are descriptive heuristics rather than a mutant relaxation.
          </p>
        </section>
      )}

      {/* Wild-type site context & local interaction audit */}
      {physics.audit && (
        <section className="space-y-2">
          <h2 className="text-[14px] font-semibold text-ink">Local interaction audit</h2>
          <dl className="grid grid-cols-2 gap-4 rounded-lg border border-line p-4 sm:grid-cols-3">
            <Stat
              label="H-bonds (est.)"
              value={formatLostGained(physics.audit.hBondsLost ?? 0, physics.audit.hBondsGained ?? 0)}
              mono
            />
            <Stat
              label="Salt bridges"
              value={formatLostGained(physics.audit.saltBridgesLost, physics.audit.saltBridgesGained)}
              mono
            />
            <Stat
              label="Disulfides"
              value={formatLostGained(physics.audit.disulfidesLost, physics.audit.disulfidesGained)}
              mono
            />
            <Stat label="Backbone strain" value={physics.audit.backboneStrain ?? 'None detected'} />
            <Stat
              label="Wild-type SASA"
              value={physics.site.sasa !== null ? `${physics.site.sasa.toFixed(2)} Å²` : '—'}
              sub={physics.site.exposure ?? undefined}
              mono
            />
            <Stat
              label="AlphaFold pLDDT"
              value={physics.site.plddt !== null ? physics.site.plddt.toFixed(2) : '—'}
              sub={plddtBand(physics.site.plddt)}
              mono
            />
          </dl>
        </section>
      )}
    </div>
  );
}

function LiteratureDetail({ report }: { report: Report }) {
  if (report.papers.length === 0) {
    return (
      <Empty>
        No ranked literature passages were retrieved for {report.gene} {report.variant}.
        {report.literatureStatus ? ` Retrieval status: ${report.literatureStatus}.` : ''}
      </Empty>
    );
  }

  return (
    <div className="space-y-4">
      <p className="text-[13px] text-ink-subtle">
        Showing {report.papers.length} cross-encoder reranked passage{report.papers.length === 1 ? '' : 's'} returned by the pipeline.
      </p>

      <ol className="space-y-4">
        {report.papers.map((paper, idx) => (
          <li key={`${paper.pmid ?? 'paper'}-${idx}`} className="rounded-lg border border-line p-4 space-y-2.5">
            <div className="flex flex-wrap items-baseline justify-between gap-2">
              <div className="flex items-center gap-2 text-[12px] text-ink-subtle">
                <span className="font-mono font-semibold text-ink">#{idx + 1}</span>
                {paper.pmid && (
                  <Ext href={`https://pubmed.ncbi.nlm.nih.gov/${paper.pmid}/`} className="font-mono text-ink-muted">
                    PMID {paper.pmid}
                  </Ext>
                )}
              </div>
              {paper.score !== null && (
                <span className="font-mono text-[12px] text-ink-subtle tabular">
                  Score {paper.score.toFixed(3)}
                </span>
              )}
            </div>

            <h3 className="text-[14.5px] font-semibold leading-snug text-ink">{paper.title}</h3>
            {paper.text && (
              <p className="text-[13.5px] leading-relaxed text-ink-muted">{paper.text}</p>
            )}
          </li>
        ))}
      </ol>
    </div>
  );
}

function InterpretationDetail({ report }: { report: Report }) {
  const { reasoning, retrievedPmids } = report;
  const hasAny =
    reasoning.narrative ||
    reasoning.mechanism ||
    reasoning.phenotypes.length > 0 ||
    reasoning.highlights.length > 0;

  if (!hasAny) {
    return <Empty>No synthesis narrative was returned for this run.</Empty>;
  }

  return (
    <div className="space-y-6">
      {reasoning.mechanism && (
        <section className="rounded-lg border border-line bg-canvas/50 p-4 space-y-2">
          <p className="label">Proposed molecular mechanism</p>
          <h2 className="text-[15px] font-semibold text-ink">{reasoning.mechanism.title}</h2>
          {reasoning.mechanism.rationale && (
            <p className="text-[13.5px] leading-relaxed text-ink-muted">{reasoning.mechanism.rationale}</p>
          )}
          {reasoning.mechanism.motif && (
            <p className="text-[12.5px] text-ink-subtle">
              Affected region: <span className="font-mono font-medium text-ink">{reasoning.mechanism.motif}</span>
            </p>
          )}
        </section>
      )}

      {reasoning.narrative && (
        <section className="space-y-3">
          <div className="flex flex-wrap items-baseline justify-between gap-2">
            <h2 className="text-[14px] font-semibold text-ink">Grounded synthesis</h2>
            {reasoning.confidence && (
              <span className="text-[12px] text-ink-subtle">{reasoning.confidence}</span>
            )}
          </div>
          <div className="space-y-3.5 text-[14px] leading-relaxed text-ink-muted">
            {reasoning.narrative.split(/\n{2,}/).map((para, i) => (
              <p key={i}>
                <CitedText text={para.trim()} retrieved={retrievedPmids} />
              </p>
            ))}
          </div>
        </section>
      )}

      {reasoning.highlights.length > 0 && (
        <section className="space-y-2.5">
          <h2 className="text-[14px] font-semibold text-ink">Experimental findings cited</h2>
          <ul className="divide-y divide-line rounded-lg border border-line">
            {reasoning.highlights.map((h, i) => (
              <li key={i} className="p-3.5 space-y-1">
                <div className="flex items-baseline justify-between gap-2">
                  <span className="text-[13px] font-semibold text-ink">{h.system}</span>
                  <PmidLink pmid={h.pmid} retrieved={retrievedPmids} />
                </div>
                <p className="text-[13px] leading-relaxed text-ink-muted">{h.finding}</p>
              </li>
            ))}
          </ul>
        </section>
      )}

      {reasoning.phenotypes.length > 0 && (
        <section className="space-y-2.5">
          <h2 className="text-[14px] font-semibold text-ink">Associated phenotypes</h2>
          <ul className="divide-y divide-line rounded-lg border border-line text-[13px]">
            {reasoning.phenotypes.map((p, i) => (
              <li key={i} className="flex items-baseline justify-between gap-3 px-4 py-2.5">
                <span className="font-medium text-ink">{p.disease}</span>
                {p.confidence && <span className="text-[12px] text-ink-subtle">{p.confidence}</span>}
              </li>
            ))}
          </ul>
        </section>
      )}

      {reasoning.model && (
        <p className="border-t border-line pt-4 text-[12px] text-ink-faint">
          Generated with <span className="font-mono">{reasoning.model}</span>. Citations are verified against the retrieved passage list.
        </p>
      )}
    </div>
  );
}

function ProvenanceDetail({ report }: { report: Report }) {
  const { provenance, reasoning } = report;

  return (
    <div className="space-y-6">
      <section className="space-y-2">
        <h2 className="text-[14px] font-semibold text-ink">Pipeline run status</h2>
        <dl className="grid grid-cols-1 gap-3 rounded-lg border border-line p-4 sm:grid-cols-2">
          <Stat label="Global gate status" value={provenance.status ?? 'Not reported'} mono />
          <Stat label="Reasoning model" value={reasoning.model ?? 'Deterministic fallback'} mono />
        </dl>
      </section>

      {provenance.matrix.length > 0 && (
        <section className="space-y-2">
          <h2 className="text-[14px] font-semibold text-ink">Engine confidence matrix</h2>
          <div className="overflow-hidden rounded-lg border border-line">
            <table className="w-full border-collapse text-left text-[13px]">
              <tbody className="divide-y divide-line">
                {provenance.matrix.map(([key, value]) => (
                  <tr key={key}>
                    <td className="px-4 py-2.5 font-mono text-[12px] text-ink-subtle">{key}</td>
                    <td className="px-4 py-2.5 text-right font-mono text-[12px] font-medium text-ink">{value}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </section>
      )}

      {provenance.warnings.length > 0 && (
        <section className="space-y-2">
          <h2 className="text-[14px] font-semibold text-ink">Warnings</h2>
          <ul className="space-y-1.5 rounded-lg border border-line p-4 text-[13px] text-ink-muted">
            {provenance.warnings.map((w) => (
              <li key={w} className="list-inside list-disc">{w}</li>
            ))}
          </ul>
        </section>
      )}
    </div>
  );
}
