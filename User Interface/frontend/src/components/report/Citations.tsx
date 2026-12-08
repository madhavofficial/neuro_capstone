import { Fragment } from 'react';
import { Ext } from '../ui';

const CITATION = /(\[(?:Unverified\s+)?PMID:?\s*\d{4,9}\]|\bUnverified\s+PMID:?\s*\d{4,9}\b|\bPMID:?\s*\d{4,9}\b)/gi;

/**
 * Renders text with PMID citations. Only PMIDs present in the retrieved
 * evidence become links; anything else is visibly marked as unverified.
 */
export function CitedText({ text, retrieved }: { text: string; retrieved: Set<string> }) {
  const parts = text.split(CITATION);

  return (
    <>
      {parts.map((part, index) => {
        const pmid = part.match(/(\d{4,9})/)?.[1];
        const isCitation = /^\[?(?:Unverified\s+)?PMID:?\s*\d{4,9}\]?$/i.test(part);
        if (!isCitation || !pmid) return <Fragment key={index}>{part}</Fragment>;

        const verified = !/unverified/i.test(part) && retrieved.has(pmid);
        return verified ? (
          <Ext
            key={index}
            href={`https://pubmed.ncbi.nlm.nih.gov/${pmid}/`}
            className="mx-0.5 rounded border border-line bg-canvas px-1 font-mono text-[12px] text-ink-muted no-underline"
          >
            {pmid}
          </Ext>
        ) : (
          <span
            key={index}
            title="This PMID was not among the retrieved papers and has not been verified."
            className="mx-0.5 rounded border border-dashed border-line-strong px-1 font-mono text-[12px] text-ink-faint line-through decoration-ink-faint/60"
          >
            {pmid}
          </span>
        );
      })}
    </>
  );
}

export function PmidLink({ pmid, retrieved }: { pmid: string | null; retrieved: Set<string> }) {
  if (!pmid) return null;
  if (!retrieved.has(pmid)) {
    return (
      <span className="font-mono text-[12px] text-ink-faint" title="Not among the retrieved papers; unverified.">
        PMID {pmid} · unverified
      </span>
    );
  }
  return (
    <Ext href={`https://pubmed.ncbi.nlm.nih.gov/${pmid}/`} className="font-mono text-[12px] text-ink-muted">
      PMID {pmid}
    </Ext>
  );
}
