/** Parse free-text variant queries such as "SNCA A53T", "SNCA:p.Ala53Thr" or "snca p.(A53T)". */

const THREE_TO_ONE: Record<string, string> = {
  ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G',
  HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P', SER: 'S',
  THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V',
};

const ONE_LETTER = new Set(Object.values(THREE_TO_ONE));

function toOneLetter(code: string): string | null {
  const upper = code.toUpperCase();
  if (upper.length === 1) return ONE_LETTER.has(upper) ? upper : null;
  if (upper.length === 3) return THREE_TO_ONE[upper] ?? null;
  return null;
}

export interface VariantQuery {
  gene: string;
  variant: string;
}

export function parseVariantQuery(input: string): VariantQuery | null {
  const match = input
    .trim()
    .match(/^([A-Za-z][A-Za-z0-9-]*)[\s:]+(?:p\.)?\(?([A-Za-z]{1,3}?)(\d{1,5})([A-Za-z]{1,3})\)?$/);
  if (!match) return null;

  const [, gene, wt, pos, mut] = match;
  const wtLetter = toOneLetter(wt);
  const mutLetter = toOneLetter(mut);
  if (!wtLetter || !mutLetter || wtLetter === mutLetter) return null;

  return { gene: gene.toUpperCase(), variant: `${wtLetter}${Number(pos)}${mutLetter}` };
}

export const EXAMPLE_QUERIES: VariantQuery[] = [
  { gene: 'SNCA', variant: 'A53T' },
  { gene: 'LRRK2', variant: 'L119P' },
  { gene: 'PSEN2', variant: 'N141I' },
  { gene: 'PARK7', variant: 'R48C' },
  { gene: 'TTR', variant: 'G26S' },
];
