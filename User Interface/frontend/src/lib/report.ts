/**
 * Pure view-model derivation for the variant report.
 *
 * Every value shown in the UI is read from the /analyze response here,
 * so components stay presentational and nothing is invented client-side.
 */
import type { AnalyzeResponse, EvidenceLean, RelatedVariantRow, RelatedVariantTier } from '../types/index.ts';
import { resolveVerdictHero, type VerdictType } from './verdictCard.ts';

type Dict = Record<string, unknown>;

export type Lean = 'pathogenic' | 'benign' | 'uncertain' | 'none';

export interface Signal {
  id: 'clinvar' | 'alphamissense' | 'ddg';
  source: string;
  value: string;
  detail: string;
  lean: Lean;
  numeric?: number | null;
}

export interface ExternalId {
  label: string;
  value: string;
  href?: string;
}

export interface PropertyRow {
  label: string;
  unit?: string;
  wt: number | null;
  mut: number | null;
  delta: number | null;
}

export interface Paper {
  pmid: string | null;
  title: string;
  text: string;
  score: number | null;
  relative: number; // 0..1, relative to best-scored paper in this result
}

export interface DiseaseScore {
  name: string;
  value: number;
  display: string;
}

export interface Report {
  gene: string;
  variant: string;
  position: number | null;

  verdict: {
    type: VerdictType;
    headline: string;
    description: string;
    bottomLine: string | null;
    hypothesis: boolean;
  };

  signals: Signal[];
  concordance: string;

  identity: {
    proteinHgvs: string | null;
    codingHgvs: string | null;
    genomic: string | null;
    ids: ExternalId[];
  };

  clinvar: {
    significance: string | null;
    variantLevel: boolean;
    reviewStatus: string | null;
    stars: number;
    conditions: string[];
    accession: string | null;
    href: string | null;
  };

  geneLevel: {
    opentargets: DiseaseScore[];
    ensembl: DiseaseScore[];
    opentargetsTotal: number | null;
    ensemblTotal: number | null;
  };

  coverage: { name: string; found: boolean }[];
  variantRecords: {
    litvar: number | null;
    ensemblPhenotypes: number | null;
    uniprotAnnotations: number | null;
    lovdEntries: number | null;
    clingenId: string | null;
    clingenHref: string | null;
  };
  litvarCount: number | null;
  lovd: { found: number | null; relevance: string | null } | null;

  physics: {
    available: boolean;
    wtResidue: string | null;
    mutResidue: string | null;
    rows: PropertyRow[];
    ddg: number | null;
    ddgStatus: string | null;
    ddgError: string | null;
    deltaAggregation: number | null;
    site: {
      plddt: number | null;
      sasa: number | null;
      exposure: string | null;
      secondary: string | null;
    };
    audit: {
      hBondsLost: number | null;
      hBondsGained: number | null;
      saltBridgesLost: number;
      saltBridgesGained: number;
      disulfidesLost: number;
      disulfidesGained: number;
      backboneStrain: string | null;
    } | null;
  };

  papers: Paper[];
  retrievedPmids: Set<string>;
  literatureStatus: string | null;

  reasoning: {
    narrative: string | null;
    mechanism: { title: string; rationale: string | null; motif: string | null } | null;
    phenotypes: { disease: string; confidence: string | null }[];
    highlights: { system: string; finding: string; pmid: string | null }[];
    confidence: string | null;
    model: string | null;
  };

  provenance: {
    status: string | null;
    matrix: [string, string][];
    warnings: string[];
  };

  evidenceLean: {
    lean: EvidenceLean['lean'];
    pillLabel: string;
    basis: EvidenceLean['basis'];
    basisLabel: string;
    clinicalRecord: EvidenceLean['clinical_record'];
    clinicalRecordLabel: string;
    statement: string;
    structuralGuess: {
      lean: EvidenceLean['lean'];
      pillLabel: string;
      shortLabel: string;
      signalsUsed: string[];
      disagreeingSignals: string[];
      statement: string;
    };
    closestVariantGuess: {
      lean: EvidenceLean['lean'];
      pillLabel: string;
      shortLabel: string;
      referenceVariant: string | null;
      referenceClassification: string | null;
      tier: 'same_position' | 'spatial_neighbor' | null;
      distanceAngstrom: number | null;
      sameChangeClass: boolean | null;
      statement: string;
    };
    groups: Array<{
      tier: RelatedVariantTier;
      title: string;
      subtitle: string;
      rows: RelatedVariantRow[];
      omitted: number;
    }>;
    totalRelated: number;
  } | null;

  hasStructure: boolean;
}

/* ── small readers ───────────────────────────────────────────────────────── */

const asDict = (value: unknown): Dict | null =>
  value && typeof value === 'object' && !Array.isArray(value) ? (value as Dict) : null;

const asList = (value: unknown): unknown[] => (Array.isArray(value) ? value : []);

export const num = (value: unknown): number | null => {
  const n =
    typeof value === 'number'
      ? value
      : typeof value === 'string' && value.trim() !== ''
        ? Number(value)
        : Number.NaN;
  return Number.isFinite(n) ? n : null;
};

const str = (value: unknown): string | null => {
  if (typeof value === 'string' && value.trim()) return value.trim();
  if (typeof value === 'number' && Number.isFinite(value)) return String(value);
  return null;
};

const isPlaceholder = (value: string | null | undefined) =>
  !value || /^(n\/?a|none|unknown|unavailable|data unavailable|not available)\.?$/i.test(value.trim());

export const normalizePmid = (value: unknown): string | null =>
  String(value ?? '').match(/\b(\d{4,9})\b/)?.[1] ?? null;

const sentenceCase = (value: string) => {
  const lower = value.replace(/_/g, ' ').replace(/\s+/g, ' ').trim().toLowerCase();
  return lower.charAt(0).toUpperCase() + lower.slice(1);
};

const THREE_LETTER: Record<string, string> = {
  A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly',
  H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser',
  T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val',
};

/* ── formatting helpers used by components ───────────────────────────────── */

export function signed(value: number | null, digits = 1): string {
  if (value === null) return '—';
  const fixed = value.toFixed(digits);
  if (Number(fixed) === 0) return (0).toFixed(digits);
  return value > 0 ? `+${fixed}` : fixed.replace('-', '−');
}

export function fixed(value: number | null, digits = 1): string {
  if (value === null) return '—';
  return value.toFixed(digits).replace('-', '−');
}

export function plddtBand(value: number | null): string {
  if (value === null) return 'Unavailable';
  if (value >= 90) return 'Very high';
  if (value >= 70) return 'Confident';
  if (value >= 50) return 'Low';
  return 'Very low';
}

/* ── verdict wording ─────────────────────────────────────────────────────── */

function verdictHeadline(title: string, type: VerdictType): string {
  const cleaned = title
    .replace(/^HYPOTHESIS:\s*/i, '')
    .replace(/^(CLINVAR|ALPHAMISSENSE)_/i, '')
    .trim();

  if (/uncertain|conflicting|\bVUS\b|insufficient/i.test(cleaned) || (type === 'VUS' && !/pathogenic|benign/i.test(cleaned))) {
    return 'Uncertain significance';
  }

  return sentenceCase(cleaned.replace(/\s*\/\s*/g, ' / '));
}

/* ── signals ─────────────────────────────────────────────────────────────── */

function clinvarStars(reviewStatus: string | null): number {
  const s = (reviewStatus ?? '').toLowerCase();
  if (s.includes('practice guideline')) return 4;
  if (s.includes('expert panel')) return 3;
  if (s.includes('multiple submitters') && s.includes('no conflicts')) return 2;
  if (s.includes('single submitter') || s.includes('conflicting')) return 1;
  return 0;
}

function leanFromText(text: string): Lean {
  const t = text.toLowerCase();
  if (t.includes('conflicting') || t.includes('uncertain') || t.includes('ambiguous')) return 'uncertain';
  if (t.includes('pathogenic')) return 'pathogenic';
  if (t.includes('benign')) return 'benign';
  return 'none';
}

const LEAN_WORD: Record<Exclude<Lean, 'none'>, string> = {
  pathogenic: 'pathogenic',
  benign: 'benign',
  uncertain: 'uncertain',
};

function summarizeConcordance(signals: Signal[]): string {
  const voting = signals.filter((s) => s.lean !== 'none');
  if (voting.length === 0) return 'No independent predictor or registry returned a signal for this variant.';

  const counts = voting.reduce<Record<string, number>>((acc, s) => {
    acc[s.lean] = (acc[s.lean] ?? 0) + 1;
    return acc;
  }, {});
  const [topLean, topCount] = Object.entries(counts).sort((a, b) => b[1] - a[1])[0];
  const missing = signals.length - voting.length;
  const tail = missing > 0 ? ` ${missing} returned no signal.` : '';

  if (topCount === voting.length && voting.length > 1) {
    return `All ${voting.length} reporting signals agree: ${LEAN_WORD[topLean as Exclude<Lean, 'none'>]}.${tail}`;
  }
  if (voting.length === 1) {
    return `Only one signal reported (${LEAN_WORD[topLean as Exclude<Lean, 'none'>]}).${tail}`;
  }
  return `Signals disagree: ${topCount} of ${voting.length} lean ${LEAN_WORD[topLean as Exclude<Lean, 'none'>]}.${tail}`;
}

/* ── main builder ────────────────────────────────────────────────────────── */

export function buildReport(data: AnalyzeResponse): Report {
  const context = asDict(data.context_data) ?? {};
  const physics = asDict(data.physics_data) ?? {};
  const structured = asDict(data.structured_reasoning);
  const hero = resolveVerdictHero(data);

  const position = num(data.variant.match(/\d+/)?.[0]);

  /* ClinVar */
  const clinvarRaw = asDict(context.clinvar) ?? {};
  const significance = str(clinvarRaw.clinical_significance);
  const variantLevel =
    clinvarRaw.variant_match !== false &&
    String(clinvarRaw.scope ?? '').toLowerCase() !== 'gene_level' &&
    !/^gene has /i.test(significance ?? '') &&
    Boolean(significance);
  const reviewStatus = str(clinvarRaw.review_status);
  const variationId = str(clinvarRaw.variation_id);
  const conditions = Array.from(
    new Set(
      asList(clinvarRaw.conditions)
        .map((c) => (typeof c === 'string' ? c : str(asDict(c)?.name) ?? str(asDict(c)?.condition) ?? str(asDict(c)?.trait)))
        .filter((c): c is string => Boolean(c && !/^not (provided|specified)$/i.test(c.trim())))
        .map((c) => c.trim()),
    ),
  );

  /* AlphaMissense */
  const am = asDict(context.alphamissense_sniper) ?? asDict(context.alphamissense);
  const amScore = num(am?.score);
  const amVerdict = str(am?.verdict);

  /* ThermoMPNN */
  const ddg = num(physics.monomer_ddg);
  const ddgStatus =
    str(physics.thermompnn_status) ?? str(asDict(data.confidence_matrix)?.thermompnn_status);

  const signals: Signal[] = [
    {
      id: 'clinvar',
      source: 'ClinVar',
      value: variantLevel && significance ? significance : 'No variant record',
      detail: variantLevel
        ? `${clinvarStars(reviewStatus)}★ · ${reviewStatus ?? 'review status not reported'}`
        : significance
          ? 'Only gene-level data available'
          : 'Not found in ClinVar',
      lean: variantLevel && significance ? leanFromText(significance) : 'none',
    },
    {
      id: 'alphamissense',
      source: 'AlphaMissense',
      value: amScore !== null ? amScore.toFixed(3) : 'Not scored',
      detail: amVerdict ? `${sentenceCase(amVerdict)} · cut-offs 0.34 / 0.564` : 'No precomputed score',
      lean: amVerdict
        ? leanFromText(amVerdict)
        : amScore === null
          ? 'none'
          : amScore > 0.564
            ? 'pathogenic'
            : amScore < 0.34
              ? 'benign'
              : 'uncertain',
      numeric: amScore,
    },
    {
      id: 'ddg',
      source: 'ThermoMPNN ΔΔG',
      value: ddg !== null ? `${signed(ddg, 2)} kcal/mol` : 'Not scored',
      detail:
        ddg !== null
          ? ddg >= 1
            ? 'Destabilising (≥ +1.0)'
            : ddg <= -1
              ? 'Stabilising (≤ −1.0)'
              : 'Within ±1.0 · neutral'
          : ddgStatus
            ? `Status: ${sentenceCase(ddgStatus)}`
            : 'Unavailable for this run',
      lean: ddg === null ? 'none' : ddg >= 1 ? 'pathogenic' : 'uncertain',
      numeric: ddg,
    },
  ];

  /* Identity */
  const clingen = asDict(context.clingenreg) ?? asDict(context.clingen);
  const dbsnp = asDict(context.dbsnp);
  const rawAllele = asDict(asList(asDict(clingen?.raw_data)?.aminoAcidAlleles)[0]);
  const codingHgvs = str(asDict(asList(rawAllele?.matchingRegisteredTranscripts)[0])?.hgvs);
  const uniprot = str(context.uniprot_id);
  const rsid = str(dbsnp?.rsid);
  const chromosome = str(dbsnp?.chromosome);
  const genomicPos = num(dbsnp?.position);
  const rawClingenUrl = str(clingen?.allele_id);
  const clingenUrl =
    rawClingenUrl && !rawClingenUrl.startsWith('_:') && /(?:CA|PA)\d+/.test(rawClingenUrl)
      ? rawClingenUrl
      : null;

  const wtLetter = data.variant.match(/^[A-Za-z]/)?.[0]?.toUpperCase();
  const mutLetter = data.variant.match(/[A-Za-z]$/)?.[0]?.toUpperCase();
  const fallbackProtein =
    wtLetter && mutLetter && position !== null && THREE_LETTER[wtLetter] && THREE_LETTER[mutLetter]
      ? `p.${THREE_LETTER[wtLetter]}${position}${THREE_LETTER[mutLetter]}`
      : null;
  const proteinHgvs = str(clingen?.hgvs_used) ?? fallbackProtein;

  const ids: ExternalId[] = [];
  if (uniprot) ids.push({ label: 'UniProt', value: uniprot, href: `https://www.uniprot.org/uniprotkb/${uniprot}/entry` });
  if (rsid) ids.push({ label: 'dbSNP', value: rsid, href: `https://www.ncbi.nlm.nih.gov/snp/${rsid}` });
  if (variationId)
    ids.push({ label: 'ClinVar', value: variationId, href: `https://www.ncbi.nlm.nih.gov/clinvar/variation/${variationId}/` });
  if (clingenUrl)
    ids.push({ label: 'ClinGen', value: clingenUrl.split('/').pop() ?? clingenUrl, href: clingenUrl.startsWith('http') ? clingenUrl : undefined });
  if (uniprot) ids.push({ label: 'AlphaFold', value: uniprot, href: `https://alphafold.ebi.ac.uk/entry/${uniprot}` });

  /* Gene level */
  const geneCtx = asDict(context.gene_level_context) ?? {};
  const ot = asDict(geneCtx.precision_layer_opentargets);
  const ens = asDict(geneCtx.recall_layer_ensembl);
  const opentargets: DiseaseScore[] = asList(ot?.top_diseases)
    .map((d) => {
      const name = str(asDict(d)?.disease);
      const value = num(asDict(d)?.overall_score);
      return name && value !== null ? { name, value, display: value.toFixed(2) } : null;
    })
    .filter((d): d is DiseaseScore => d !== null);
  const ensembl: DiseaseScore[] = asList(ens?.top_diseases)
    .map((d) => {
      const name = str(asDict(d)?.disease);
      const value = num(asDict(d)?.count);
      return name && value !== null ? { name, value, display: `${value}` } : null;
    })
    .filter((d): d is DiseaseScore => d !== null);

  /* Coverage (clinical registries only — AlphaMissense & dbSNP are surfaced elsewhere) */
  const summary = asDict(context.evidence_summary) ?? {};
  const coverageMap: [string, string][] = [
    ['ClinVar', 'variant_in_clinvar'],
    ['ClinGen', 'variant_in_clingenreg'],
    ['LOVD', 'variant_in_lovd'],
  ];
  const coverage = coverageMap
    .filter(([, key]) => key in summary)
    .map(([name, key]) => ({ name, found: summary[key] === true }));
  const variantCtx = asDict(context.variant_specific_context);
  const litvarCount = num(variantCtx?.litvar_publications) ?? num(summary.variant_literature_count);
  const ensemblVariantCount =
    num(variantCtx?.ensembl_variant_phenotypes) ?? num(summary.variant_ensembl_phenotypes);
  const uniprotVariantCount =
    num(variantCtx?.uniprot_variant_annotations) ?? num(summary.variant_uniprot_annotations);
  const lovdRaw = asDict(context.lovd);
  const lovd = lovdRaw
    ? { found: num(lovdRaw.variants_found), relevance: str(lovdRaw.clinical_relevance) }
    : null;
  const clingenId = clingenUrl ? clingenUrl.split('/').pop() ?? clingenUrl : null;
  const clingenHref = clingenUrl && clingenUrl.startsWith('http') ? clingenUrl : null;

  /* Physics */
  const wt = asDict(physics.wild_type) ?? {};
  const mut = asDict(physics.mutant_properties) ?? {};
  const deltas = asDict(physics.deltas) ?? {};
  const site = asDict(physics.structural_context_wt) ?? {};
  const auditRaw = asDict(physics.stability_audit);
  const rows: PropertyRow[] = [
    { label: 'Side-chain volume', unit: 'Å³', wt: num(wt.volume), mut: num(mut.volume), delta: num(deltas.delta_volume) },
    { label: 'Hydrophobicity', unit: 'KD', wt: num(wt.hydrophobicity), mut: num(mut.hydrophobicity), delta: num(deltas.delta_hydrophobicity) },
    { label: 'Charge', wt: num(wt.charge), mut: num(mut.charge), delta: num(deltas.delta_charge) },
  ];

  /* Literature */
  const rawPapers = (data.evidence ?? []).map((item) => ({
    pmid: normalizePmid(item.pmid ?? item.PMID),
    title: str(item.title) ?? 'Untitled publication',
    text: str(item.text) ?? str(item.chunk) ?? str(item.abstract) ?? str(item.snippet) ?? '',
    score: num(item.score ?? item.relevance),
  }));
  const scores = rawPapers.map((p) => p.score).filter((s): s is number => s !== null);
  const maxScore = scores.length ? Math.max(...scores) : null;
  const minScore = scores.length ? Math.min(...scores) : null;
  const papers: Paper[] = rawPapers.map((p) => ({
    ...p,
    relative:
      p.score === null || maxScore === null || minScore === null
        ? 0
        : maxScore === minScore
          ? 1
          : 0.25 + (0.75 * (p.score - minScore)) / (maxScore - minScore),
  }));
  const retrievedPmids = new Set(papers.map((p) => p.pmid).filter((p): p is string => Boolean(p)));

  /* Reasoning */
  const mechanismRaw = asDict(structured?.molecular_mechanism);
  const mechTitle = str(mechanismRaw?.key_disruption);
  const mechanism =
    mechanismRaw && mechTitle && !isPlaceholder(mechTitle)
      ? {
          title: mechTitle,
          rationale: isPlaceholder(str(mechanismRaw.biophysical_rationale)) ? null : str(mechanismRaw.biophysical_rationale),
          motif: isPlaceholder(str(mechanismRaw.affected_motif)) ? null : str(mechanismRaw.affected_motif),
        }
      : null;
  const phenotypes = asList(structured?.clinical_phenotypes)
    .map((p) => ({ disease: str(asDict(p)?.disease), confidence: str(asDict(p)?.confidence) }))
    .filter((p): p is { disease: string; confidence: string | null } => Boolean(p.disease && !isPlaceholder(p.disease)));
  const highlights = asList(structured?.experimental_highlights)
    .map((h) => ({
      system: str(asDict(h)?.system) ?? 'Experimental model',
      finding: str(asDict(h)?.finding) ?? '',
      pmid: normalizePmid(asDict(h)?.pmid),
    }))
    .filter((h) => h.finding && !isPlaceholder(h.finding));

  const bottomLine = str(structured?.executive_bottom_line);

  /* Evidence-based computational hypothesis (true blank variants only) */
  const rawEvidenceLean = data.evidence_lean ?? null;
  const formatLeanWord = (v: EvidenceLean['lean']) =>
    v === 'lean_pathogenic' ? 'LEAN PATHOGENIC' : v === 'lean_benign' ? 'LEAN BENIGN' : 'ABSTAIN';

  const evidenceLean: Report['evidenceLean'] = rawEvidenceLean
    ? (() => {
        const lean = rawEvidenceLean.lean;
        const pillLabel = `HYPOTHESIS · ${formatLeanWord(lean)}`;
        const basisLabel =
          rawEvidenceLean.basis === 'related_substitution'
            ? 'Same-position related substitution'
            : rawEvidenceLean.basis === 'computational'
              ? 'Computational predictor only'
              : 'No directional basis';
        const clinicalRecordLabel =
          rawEvidenceLean.clinical_record === 'not_found'
            ? 'Not found'
            : rawEvidenceLean.clinical_record === 'conflicting'
              ? 'Conflicting'
              : 'VUS';

        const rawStruct = rawEvidenceLean.structural_computational_guess;
        const structLean: EvidenceLean['lean'] = rawStruct?.lean ?? 'abstain';
        const structuralGuess = {
          lean: structLean,
          pillLabel: `STRUCTURE & COMPUTATIONAL · ${formatLeanWord(structLean)}`,
          shortLabel: formatLeanWord(structLean),
          signalsUsed: Array.isArray(rawStruct?.signals_used) ? rawStruct.signals_used : [],
          disagreeingSignals: Array.isArray(rawStruct?.disagreeing_signals)
            ? rawStruct.disagreeing_signals
            : [],
          statement: rawStruct?.statement ?? rawEvidenceLean.statement,
        };

        const rawClosest = rawEvidenceLean.closest_known_variant_guess;
        const closestLean: EvidenceLean['lean'] = rawClosest?.lean ?? lean;
        const closestVariantGuess = {
          lean: closestLean,
          pillLabel: `CLOSEST KNOWN VARIANT · ${formatLeanWord(closestLean)}`,
          shortLabel: formatLeanWord(closestLean),
          referenceVariant: rawClosest?.reference_variant ?? null,
          referenceClassification: rawClosest?.reference_classification ?? null,
          tier: rawClosest?.tier ?? null,
          distanceAngstrom:
            typeof rawClosest?.distance_angstrom === 'number' ? rawClosest.distance_angstrom : null,
          sameChangeClass:
            typeof rawClosest?.same_change_class === 'boolean' ? rawClosest.same_change_class : null,
          statement: rawClosest?.statement ?? rawEvidenceLean.statement,
        };

        const allRows = Array.isArray(rawEvidenceLean.related_variants)
          ? rawEvidenceLean.related_variants
          : [];
        const omitted = rawEvidenceLean.omitted_counts ?? {};
        const tierDefs: Array<{ tier: RelatedVariantTier; title: string; subtitle: string }> = [
          {
            tier: 'same_position',
            title: 'Same position',
            subtitle: 'Other amino-acid substitutions at this residue',
          },
          {
            tier: 'same_domain',
            title: 'Same domain',
            subtitle: 'Catalogued missense variants in the same UniProt domain or region (display only)',
          },
          {
            tier: 'spatial_neighbor',
            title: 'Spatial neighbors (≤ 8 Å)',
            subtitle: 'Catalogued variants on residues within 8 Å Cα on the wild-type structure',
          },
        ];
        const groups = tierDefs.map((def) => ({
          ...def,
          rows: allRows.filter((r) => r.tier === def.tier),
          omitted: Number(omitted[def.tier] ?? 0) || 0,
        }));
        return {
          lean,
          pillLabel,
          basis: rawEvidenceLean.basis,
          basisLabel,
          clinicalRecord: rawEvidenceLean.clinical_record,
          clinicalRecordLabel,
          statement: rawEvidenceLean.statement,
          structuralGuess,
          closestVariantGuess,
          groups,
          totalRelated: allRows.length,
        };
      })()
    : null;

  /* Provenance */
  const matrix = Object.entries(asDict(data.confidence_matrix) ?? {})
    .map(([k, v]) => [k, str(v) ?? JSON.stringify(v)] as [string, string]);

  // For true blank variants, the Integrated call stays VUS (Uncertain significance)
  // while the two non-diagnostic hypotheses are shown separately alongside it.
  const resolvedVerdictType = evidenceLean ? 'VUS' : hero.verdictType;
  const resolvedHeadline = evidenceLean
    ? 'VUS (Uncertain significance)'
    : verdictHeadline(hero.verdictTitle, hero.verdictType);

  return {
    gene: data.gene,
    variant: data.variant,
    position,
    verdict: {
      type: resolvedVerdictType,
      headline: resolvedHeadline,
      description: hero.verdictDescription,
      bottomLine: bottomLine && bottomLine !== hero.verdictDescription ? bottomLine : null,
      hypothesis: hero.hypothesisLiteratureGap,
    },
    signals,
    concordance: summarizeConcordance(signals),
    identity: {
      proteinHgvs,
      codingHgvs,
      genomic: chromosome && genomicPos !== null ? `chr${chromosome}:${genomicPos.toLocaleString('en-US')}` : null,
      ids,
    },
    clinvar: {
      significance,
      variantLevel,
      reviewStatus,
      stars: variantLevel ? clinvarStars(reviewStatus) : 0,
      conditions,
      accession: str(clinvarRaw.accession),
      href: variationId ? `https://www.ncbi.nlm.nih.gov/clinvar/variation/${variationId}/` : null,
    },
    geneLevel: {
      opentargets,
      ensembl,
      opentargetsTotal: num(ot?.total_validated),
      ensemblTotal: num(ens?.total_associations),
    },
    coverage,
    variantRecords: {
      litvar: litvarCount,
      ensemblPhenotypes: ensemblVariantCount,
      uniprotAnnotations: uniprotVariantCount,
      lovdEntries: lovd?.found ?? null,
      clingenId,
      clingenHref,
    },
    litvarCount,
    lovd,
    physics: {
      available: Object.keys(deltas).length > 0,
      wtResidue: str(wt.residue),
      mutResidue: str(mut.residue),
      rows,
      ddg,
      ddgStatus,
      ddgError: str(physics.thermompnn_error),
      deltaAggregation: num(physics.delta_aggregation),
      site: {
        plddt: num(site.plddt_confidence),
        sasa: num(site.sasa),
        exposure: isPlaceholder(str(site.exposure)) ? null : str(site.exposure),
        secondary: isPlaceholder(str(site.secondary_structure)) ? null : str(site.secondary_structure),
      },
      audit: auditRaw
        ? {
            hBondsLost: num(auditRaw.h_bonds_lost_est),
            hBondsGained: num(auditRaw.h_bonds_gained_est),
            saltBridgesLost: asList(auditRaw.salt_bridges_lost).length,
            saltBridgesGained: asList(auditRaw.salt_bridges_gained).length,
            disulfidesLost: asList(auditRaw.disulfides_lost).length,
            disulfidesGained: asList(auditRaw.disulfides_gained).length,
            backboneStrain: isPlaceholder(str(auditRaw.backbone_strain)) ? null : str(auditRaw.backbone_strain),
          }
        : null,
    },
    papers,
    retrievedPmids,
    literatureStatus: str(asDict(data.confidence_matrix)?.literature_rag),
    reasoning: {
      narrative: str(data.clinical_narrative),
      mechanism,
      phenotypes,
      highlights,
      confidence: isPlaceholder(str(structured?.confidence_assessment)) ? null : str(structured?.confidence_assessment),
      model: str(data.reasoning_model),
    },
    provenance: {
      status: str(data.status),
      matrix,
      warnings: Object.values(data.warnings ?? {}).filter((w): w is string => Boolean(w)),
    },
    evidenceLean,
    hasStructure: Boolean(data.pdb_content),
  };
}
