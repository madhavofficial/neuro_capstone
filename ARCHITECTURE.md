# NeuroCapstone Architecture

These diagrams are derived from the current source implementation. They describe the implemented runtime, not intended or documented integrations.
Scope: user interaction starts in the dashboard and proceeds through the web API; command-line entry points are excluded.

## High level — system context

```mermaid
flowchart LR
    analyst[Researcher / panelist]
    ui[React analysis UI]
    api[FastAPI service]
    science[Variant evidence preparation<br/>structure + clinical context + physics]
    rag[Literature evidence pipeline<br/>query + retrieval + assembly]
    synthesis[Clinical reasoning<br/>provider-backed with fallback]
    files[(Local artifacts<br/>PDB · JSON · FAISS)]
    services[External sources and models<br/>UniProt · AlphaFold DB · clinical APIs<br/>Europe PMC · Hugging Face models · OpenRouter]
    analyst --> ui
    ui -->|POST /analyze| api
    api --> science
    science --> rag
    rag --> synthesis
    synthesis -->|analysis response| api
    api --> ui
    science <--> files
    rag <--> files
    science <--> services
    rag <--> services
    synthesis <--> services
```

The web request is synchronous: the browser receives the assembled result after the backend work completes. The UI's stage progress indicator is simulated in the frontend; it is not streamed from the backend.

## Medium level — modules and dependencies

```mermaid
flowchart LR
    subgraph Browser["Browser — React / TypeScript"]
        form[AnalyzeForm]
        page[AnalysisPage]
        client[API client]
        dashboard[ResultsDashboard]
        viewer[ProteinViewer · Literature]
        form --> page --> client
        dashboard --> viewer
    end

    subgraph WebService["Web service — FastAPI"]
        routes["api.py<br/>GET /health · POST /analyze"]
        model["Pydantic request / response models"]
        routes --> model
    end

    subgraph Preparation["Scientific preparation — pipeline.run_pipeline"]
        structure["fetch_structure.py<br/>UniProt lookup · AlphaFold PDB"]
        context["fetch_context.py<br/>clinical / variant evidence"]
        physics["analyze_structure.py<br/>structure-derived features"]
        thermo["ThermoMPNN scorer<br/>optional when available"]
        litPrep["pipeline.py<br/>default literature fetch + chunk"]
        structure --> context --> physics --> litPrep
        physics -. optional score .-> thermo
    end

    subgraph Evidence["Literature evidence — orchestration.run_full_pipeline"]
        orchestrator["orchestration.py<br/>run_full_pipeline"]
        query["nlp_formation.py<br/>retrieval query + aliases"]
        literature["pipeline.py functions<br/>fetch / process corpus again"]
        vector["vector_engine.py<br/>embeddings · FAISS · reranking"]
        payload["assemble_payload.py<br/>evidence filtering · confidence / status"]
        orchestrator --> query
        orchestrator -->|"Phase 1 fetch using gene / variant"| literature
        literature --> vector --> payload
        query --> vector
    end

    subgraph Reasoning["Optional narrative synthesis"]
        reasoning["reasoning_engine.py<br/>OpenRouter adapter · deterministic fallback"]
    end

    disk[(Local PDB / JSON / FAISS artifacts)]
    external[External APIs and model downloads]
    client -->|"POST /analyze {gene, variant}"| routes
    routes -->|"run_pipeline(gene, variant)"| structure
    litPrep -->|"PDB + context + physics JSON; corpus cached"| routes
    routes -->|"run_full_pipeline(...)"| orchestrator
    context -. clinical signals .-> query
    physics -. physics signals .-> query
    payload --> reasoning
    reasoning --> routes
    routes -->|"result JSON"| client
    client --> dashboard

    structure <--> external
    context <--> external
    literature <--> external
    vector <--> external
    reasoning <--> external
    structure <--> disk
    context <--> disk
    physics <--> disk
    literature <--> disk
    vector <--> disk
    payload <--> disk
```

**Dependency groups (from imports and package manifests):** the UI uses React, React Router, TypeScript/Vite, and 3Dmol; the API uses FastAPI/Pydantic; scientific preparation uses Requests, NumPy, Biopython and the external DSSP executable; retrieval uses PyTorch, Transformers/Sentence Transformers and FAISS; reasoning uses HTTPX. ThermoMPNN depends on a local upstream checkout and model weights.

## Low level — `/analyze` request sequence

```mermaid
sequenceDiagram
    participant Researcher
    participant UI
    participant API
    participant Prep
    participant Struct
    participant Clinical
    participant Physics
    participant RAG
    participant Literature
    participant Query
    participant Vector
    participant Assemble
    participant LLM

    Researcher->>UI: Enter gene and variant
    UI->>API: Submit gene and variant to analyze endpoint
    API->>API: Validate request and start preparation in thread pool
    API->>Prep: Run scientific preparation
    Prep->>Struct: Resolve protein and obtain wild-type PDB
    Struct-->>Prep: Return PDB path
    Prep->>Clinical: Fetch clinical and variant context
    Clinical-->>Prep: Return context and write JSON artifact
    Prep->>Physics: Calculate structure-derived variant metrics
    Physics-->>Prep: Write physics JSON artifact
    opt ThermoMPNN is available
        Prep->>Prep: Add model score to physics result
    end
    Prep->>Literature: Default fetch and chunk stage
    Literature-->>Prep: Write corpus artifacts
    Prep-->>API: Return PDB path, context, and physics path
    API->>RAG: Run evidence retrieval with context and physics
    RAG->>Query: Form retrieval query from context and physics
    Query-->>RAG: Return query and variant aliases
    RAG->>Literature: Fetch or load corpus, then process again
    Literature-->>RAG: Return literature chunks
    RAG->>Vector: Retrieve and rerank candidate evidence
    Vector-->>RAG: Return ranked evidence
    RAG->>Assemble: Filter evidence and calculate status and confidence
    Assemble-->>RAG: Return evidence payload
    RAG-->>API: Return assembled payload
    API->>LLM: Generate structured and narrative reasoning
    LLM-->>API: Return reasoning or deterministic fallback
    API-->>UI: Return context, physics, PDB, evidence, and reasoning
    UI-->>Researcher: Render analysis and protein visualization
```

`pipeline.run_pipeline()` runs its literature fetch/chunk stage by default before returning. The API then calls `orchestration.run_full_pipeline()`, which forms a physics/context query and invokes the fetch/process stages again before retrieval; the fetch layer reuses the local corpus cache. The stages exchange PDB and JSON artifacts on the filesystem, with FAISS index/metadata cached for retrieval.
