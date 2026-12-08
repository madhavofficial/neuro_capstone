NeuroCapstone — Verified Runtime
================================

NeuroCapstone accepts a gene and variant, combines variant/clinical context,
structure-derived physics, and literature evidence, and returns a grounded
analysis through a React UI and FastAPI backend.

Implemented runtime
-------------------

1. Browser UI
   - AnalyzeForm submits {gene, variant} to POST /analyze.
   - ResultsDashboard renders PDB, clinical context, physics, evidence,
     narrative reasoning, and structured status.
   - Progress and 3D structure views are rendered locally in the browser.

2. FastAPI backend
   - GET /health provides liveness.
   - POST /analyze validates the request and runs pipeline.run_pipeline in a
     thread pool.
   - The backend returns one synchronous AnalyzeResponse JSON object.

3. Scientific preparation
   - fetch_structure: resolves UniProt and retrieves the canonical WT PDB.
   - fetch_context: aggregates Ensembl/VEP, MyVariant, ClinVar, LOVD, LitVar,
     ClinGen, OpenTargets, and other configured clinical sources.
   - analyze_structure: calculates structure-derived metrics and, when
     available, optional ThermoMPNN monomer ΔΔG.
   - pipeline.run_pipeline writes PDB and JSON artifacts under data/.

Important: a WT PDB is downloaded; the system does not build or relax a
mutant PDB. Physics values are heuristic unless a separate validated model
produces an explicit result.

4. Literature RAG
   - fetch_literature: searches Europe PMC and adds explicit dbSNP PMIDs.
   - process_literature: writes 400-token chunks with 80-token overlap.
   - nlp_formation: constructs the physics/context-aware retrieval query.
   - vector_engine:
     * S-PubMedBert-MS-MARCO bi-encodes the query and chunks.
     * FAISS IndexFlatIP retrieves 100 nearest candidates.
     * ms-marco-TinyBERT-L-2-v2 cross-encodes and reranks them.
     * Optional exact-variant-alias boost: +2.0.
     * Up to 5 chunks are retained, selecting the highest-ranked passage from
       each distinct paper and excluding duplicate text.
   - assemble_payload:
     * confidence threshold >= 0.7
     * maximum 1 chunk per PMID
     * deterministic rerank sorting
     * confidence_matrix and global status
     * writes data/context_payload.json

5. Reasoning
   - reasoning_engine receives physics, clinical context, and top evidence.
   - OpenRouter is used with API-key/model rotation.
   - Server-side PMID validation sanitizes returned evidence.
   - A deterministic local fallback is used when no usable provider response
     exists.

Duplicate-pass behavior
-----------------------
pipeline.run_pipeline performs a default literature fetch/chunk pass.
orchestration.run_full_pipeline performs the RAG fetch/chunk pass again.
setup_pipeline rebuilds or refreshes FAISS artifacts. These are implementation
duplicate passes, not cache hits.

Local artifacts
---------------
data/
  context/       clinical and variant context JSON
  literature/    raw corpus and chunked corpus JSON
  structure/     WT PDB and physics JSON
  faiss/         FAISS index, embeddings, and metadata
  context_payload.json

Setup
-----
From the project root:

    python3 -m venv .venv
    source .venv/bin/activate
    pip install -r requirements.txt

Run the web application:

    cd "User Interface/backend"
    uvicorn api:app --host 0.0.0.0 --port 8000

    cd "../frontend"
    npm install
    npm run dev

CLI examples:

    python pipeline.py SNCA --variant A53T
    python pipeline.py --batch targets.txt
    python app.py SNCA A53T

Tests
-----
The project includes focused tests for payload assembly, dbSNP citations,
clinical context, structure retrieval, and NLP formation:

    pytest

Offline benchmarks are stored under data/benchmarks/.
