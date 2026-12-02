const STAGES = [
  {
    step: '01',
    name: 'Structure resolution',
    sources: 'AlphaFold DB · UniProt',
    summary:
      'Resolves the gene symbol to its canonical UniProt accession, downloads the AlphaFold wild-type coordinates, and verifies that the stated wild-type residue matches the structure at the requested position.',
  },
  {
    step: '02',
    name: 'Biophysical & stability audit',
    sources: 'BioPython · ThermoMPNN',
    summary:
      'Computes wild-type solvent accessibility (SASA), AlphaFold pLDDT confidence, residue property deltas (volume, hydrophobicity, charge), local interaction counts, and monomer folding ΔΔG via ThermoMPNN.',
  },
  {
    step: '03',
    name: 'Clinical & gene context',
    sources: 'ClinVar · AlphaMissense · dbSNP · ClinGen · LOVD · Open Targets · Ensembl',
    summary:
      'Queries variant-level pathogenicity registries separately from gene-level disease associations, preserving the distinction so gene-level data is never presented as variant proof.',
  },
  {
    step: '04',
    name: 'Literature retrieval & synthesis',
    sources: 'PubMed / LitVar · BioBERT FAISS · Cross-encoder · Grounded LLM',
    summary:
      'Retrieves candidate passages, reranks them with a cross-encoder, applies a confidence gate to detect literature gaps, and generates a synthesis whose PMID citations are verified server-side against the retrieved set.',
  },
];

const GATES = [
  ['SUCCESS', 'Retrieved literature cleared the cross-encoder threshold alongside structural and clinical layers.'],
  ['STRUCTURAL_DISCOVERY_VUS', 'Structural heuristics and clinical context are present, but no literature was retrieved. Labelled as a hypothesis.'],
  ['PREDICTED_PATHOGENIC_VUS', 'Strong destabilising physics (ThermoMPNN ΔΔG ≥ +1.0 kcal/mol) without clinical or literature confirmation.'],
  ['LOW_CONFIDENCE', 'Retrieved passages fell below threshold or supporting layers were incomplete.'],
];

export default function MethodologyPage() {
  return (
    <div className="mx-auto max-w-[860px] space-y-12 py-4">
      <header className="space-y-3 border-b-2 border-ink pb-6">
        <p className="kicker">Methodology</p>
        <h1 className="font-serif text-[34px] font-medium leading-tight tracking-[-0.02em] text-ink">
          Separating deterministic evidence from model synthesis.
        </h1>
        <p className="max-w-[64ch] text-[15px] leading-relaxed text-ink-subtle">
          Each variant dossier runs four independent stages and passes through an explicit confidence gate before
          producing a classification. When literature is absent, the interface marks the call as a hypothesis rather
          than a supported conclusion.
        </p>
      </header>

      <section className="space-y-4">
        <h2 className="font-serif text-[22px] font-medium text-ink">Pipeline stages</h2>
        <ol className="divide-y divide-line border-y border-line">
          {STAGES.map((stage) => (
            <li key={stage.step} className="grid gap-3 py-5 sm:grid-cols-[3rem_minmax(0,1fr)]">
              <span className="font-mono text-[12px] text-ink-faint pt-1">{stage.step}</span>
              <div className="space-y-1.5">
                <div className="flex flex-wrap items-baseline justify-between gap-2">
                  <h3 className="font-serif text-[18px] font-medium text-ink">{stage.name}</h3>
                  <span className="font-mono text-[11.5px] text-ink-faint">{stage.sources}</span>
                </div>
                <p className="text-[14px] leading-relaxed text-ink-muted">{stage.summary}</p>
              </div>
            </li>
          ))}
        </ol>
      </section>

      <section className="space-y-4">
        <h2 className="font-serif text-[22px] font-medium text-ink">Confidence gate statuses</h2>
        <table className="w-full border-collapse border-y border-line text-left text-[13.5px]">
          <thead className="border-b border-line text-[11.5px] font-mono uppercase tracking-[0.06em] text-ink-faint">
            <tr>
              <th className="py-2.5 pr-4 font-medium">Status</th>
              <th className="py-2.5 font-medium">Meaning</th>
            </tr>
          </thead>
          <tbody className="divide-y divide-line">
            {GATES.map(([code, meaning]) => (
              <tr key={code}>
                <td className="py-3 pr-4 align-top font-mono text-[12.5px] font-medium text-ink whitespace-nowrap">
                  {code}
                </td>
                <td className="py-3 text-ink-muted">{meaning}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </section>

      <section className="border-l-2 border-ink bg-tint/60 px-5 py-4 space-y-1.5">
        <h2 className="kicker text-ink">Scope & guardrails</h2>
        <p className="text-[13.5px] leading-relaxed text-ink-muted">
          Amino-acid property deltas (volume, hydrophobicity, charge) are reference-table heuristics computed on the
          wild-type AlphaFold model, not mutant energy minimisations. Only ThermoMPNN monomer ΔΔG (positive =
          destabilising) is used as a folding-stability predictor. Every PMID rendered as a link is verified against
          the retrieved evidence list returned by the API.
        </p>
      </section>
    </div>
  );
}
