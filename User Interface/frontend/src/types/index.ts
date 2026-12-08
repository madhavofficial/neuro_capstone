export interface AnalyzeRequest {
  gene: string;
  variant: string;
}

export interface LiteratureEvidence {
  title?: string;
  text?: string;
  abstract?: string;
  chunk?: string;
  snippet?: string;
  pmid?: string;
  PMID?: string;
  score?: number;
  relevance?: number;
  score_type?: string;
  [key: string]: unknown;
}

export type RelatedVariantTier = 'same_position' | 'same_domain' | 'spatial_neighbor';

export interface RelatedVariantRow {
  gene: string;
  variant: string;
  tier: RelatedVariantTier;
  why: string;
  distance_angstrom: number | null;
  their_classification: string;
  same_change_class: boolean | null;
}

export type EvidenceLeanValue = 'lean_pathogenic' | 'lean_benign' | 'abstain';

export interface StructuralComputationalGuess {
  lean: EvidenceLeanValue;
  signals_used: string[];
  disagreeing_signals?: string[];
  statement: string;
}

export interface ClosestKnownVariantGuess {
  lean: EvidenceLeanValue;
  reference_variant: string | null;
  reference_classification: string | null;
  tier: 'same_position' | 'spatial_neighbor' | null;
  distance_angstrom: number | null;
  same_change_class: boolean | null;
  statement: string;
}

export interface EvidenceLean {
  lean: EvidenceLeanValue;
  basis: 'none' | 'computational' | 'related_substitution';
  clinical_record: 'not_found' | 'vus' | 'conflicting';
  statement: string;
  structural_computational_guess?: StructuralComputationalGuess;
  closest_known_variant_guess?: ClosestKnownVariantGuess;
  related_variants: RelatedVariantRow[];
  omitted_counts?: {
    same_position?: number;
    same_domain?: number;
    spatial_neighbor?: number;
  };
}

export interface AnalyzeResponse {
  gene: string;
  variant: string;

  /**
   * Actual global status returned by assemble_payload.
   *
   * Examples:
   * SUCCESS
   * LOW_CONFIDENCE
   * STRUCTURAL_DISCOVERY_VUS
   * PREDICTED_PATHOGENIC_VUS
   */
  status?: string | null;

  /**
   * Actual per-engine confidence matrix.
   */
  confidence_matrix?: {
    physics_engine?: string;
    literature_rag?: string;
    clinical_context?: string;
    clinical_context_scope?: string;
    physics_evidence_scope?: string;
    [key: string]: unknown;
  } | null;

  context_data?: Record<string, unknown> | null;

  physics_data?: Record<string, unknown> | null;

  pdb_content?: string | null;

  warnings?: Record<string, string> | null;

  evidence?: LiteratureEvidence[];

  clinical_narrative?: string | null;

  structured_reasoning?: {
    executive_bottom_line?: string;
    molecular_mechanism?: {
      key_disruption?: string;
      biophysical_rationale?: string;
      affected_motif?: string;
    };
    clinical_phenotypes?: Array<{ disease?: string; confidence?: string }>;
    experimental_highlights?: Array<{ system?: string; finding?: string; pmid?: string }>;
    verdict_badge?: string;
    confidence_assessment?: string;
    cited_pmids?: string[];
    [key: string]: unknown;
  } | null;

  reasoning_model?: string | null;

  evidence_lean?: EvidenceLean | null;
}