const DISORDERS = [
  { name: "Parkinson's disease", genes: 'SNCA, LRRK2, PARK7, PINK1, PRKN, GBA1' },
  { name: "Alzheimer's disease", genes: 'APP, PSEN1, PSEN2, MAPT' },
  { name: 'Amyotrophic lateral sclerosis & FTD', genes: 'TARDBP, FUS, GRN' },
  { name: 'Hereditary amyloidosis', genes: 'TTR' },
];

export default function AboutPage() {
  return (
    <div className="mx-auto max-w-[860px] space-y-12 py-4">
      <header className="space-y-3 border-b-2 border-ink pb-6">
        <p className="kicker">About</p>
        <h1 className="font-serif text-[34px] font-medium leading-tight tracking-[-0.02em] text-ink">
          AI for Predicting Protein–Disease Associations in Neurodegenerative Disorders
        </h1>
        <p className="max-w-[64ch] text-[15px] leading-relaxed text-ink-subtle">
          NeuroCapstone is a research instrument that unites structural biophysics, clinical registries, and
          biomedical literature so researchers can audit why a missense variant is classified as pathogenic,
          benign, or uncertain.
        </p>
      </header>

      <section className="grid gap-8 border-b border-line pb-10 sm:grid-cols-3">
        {[
          {
            num: '01',
            title: 'Evidence first',
            body: 'Independent signals (ClinVar, AlphaMissense, ThermoMPNN) are plotted side-by-side so agreement or conflict is visible immediately.',
          },
          {
            num: '02',
            title: 'Honest uncertainty',
            body: 'When no literature is retrieved or only gene-level data exists, the dossier explicitly flags the result as a hypothesis.',
          },
          {
            num: '03',
            title: 'Verifiable citations',
            body: 'Every clickable PMID is checked against the passages returned by the retrieval layer; unverified references are struck through.',
          },
        ].map((item) => (
          <div key={item.title} className="space-y-2">
            <span className="font-mono text-[11px] text-ink-faint">{item.num}</span>
            <h2 className="font-serif text-[18px] font-medium text-ink">{item.title}</h2>
            <p className="text-[13.5px] leading-relaxed text-ink-muted">{item.body}</p>
          </div>
        ))}
      </section>

      <section className="space-y-3">
        <h2 className="font-serif text-[22px] font-medium text-ink">Primary neurodegenerative focus</h2>
        <table className="w-full border-collapse border-y border-line text-left text-[13.5px]">
          <thead className="border-b border-line font-mono text-[11.5px] uppercase tracking-[0.06em] text-ink-faint">
            <tr>
              <th className="py-2.5 pr-4 font-medium">Disorder group</th>
              <th className="py-2.5 font-medium">Representative genes</th>
            </tr>
          </thead>
          <tbody className="divide-y divide-line">
            {DISORDERS.map((d) => (
              <tr key={d.name}>
                <td className="py-3 pr-4 font-medium text-ink">{d.name}</td>
                <td className="py-3 font-mono text-[12.5px] text-ink-muted">{d.genes}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </section>
    </div>
  );
}
