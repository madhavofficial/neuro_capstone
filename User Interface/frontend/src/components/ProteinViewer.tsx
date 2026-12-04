import { useEffect, useRef, useState, type ReactNode } from 'react';
import { Crosshair, Maximize, Pause, Play } from 'lucide-react';

type ColorMode = 'plddt' | 'rainbow';

interface ProteinViewerProps {
  pdbContent: string;
  variant: string;
  height?: number;
}

// AlphaFold DB confidence palette, read from the B-factor column.
const PLDDT_BANDS = [
  { min: 90, color: '#0053D6', label: '≥ 90' },
  { min: 70, color: '#65CBF3', label: '70–90' },
  { min: 50, color: '#FFDB13', label: '50–70' },
  { min: -Infinity, color: '#FF7D45', label: '< 50' },
];

const plddtColor = (b: number) => PLDDT_BANDS.find((band) => b >= band.min)!.color;

export default function ProteinViewer({ pdbContent, variant, height = 360 }: ProteinViewerProps) {
  const hostRef = useRef<HTMLDivElement>(null);
  const viewerRef = useRef<any>(null);
  const [ready, setReady] = useState(false);
  const [failed, setFailed] = useState(false);
  const [mode, setMode] = useState<ColorMode>('plddt');
  const [spinning, setSpinning] = useState(false);

  const position = Number(variant.match(/\d+/)?.[0] ?? Number.NaN);
  const hasSite = Number.isFinite(position);

  // Create viewer once per structure and clean up WebGL resources on unmount/change.
  useEffect(() => {
    let cancelled = false;
    let observer: ResizeObserver | null = null;
    const host = hostRef.current;

    setFailed(false);
    setReady(false);

    (async () => {
      try {
        const $3Dmol: any = await import('3dmol');
        if (cancelled || !host) return;
        const viewer = $3Dmol.createViewer(host, { backgroundColor: '#FFFFFF', antialias: true });
        viewer.addModel(pdbContent, 'pdb');
        viewerRef.current = viewer;
        observer = new ResizeObserver(() => {
          viewer.resize();
          viewer.render();
        });
        observer.observe(host);
        setReady(true);
      } catch {
        if (!cancelled) setFailed(true);
      }
    })();

    return () => {
      cancelled = true;
      observer?.disconnect();
      if (viewerRef.current) {
        try {
          viewerRef.current.spin(false);
          viewerRef.current.clear();
        } catch {
          // Ignore teardown errors from 3Dmol.
        }
        viewerRef.current = null;
      }
      if (host) {
        const canvas = host.querySelector('canvas');
        if (canvas) {
          const gl = canvas.getContext('webgl2') || canvas.getContext('webgl');
          gl?.getExtension('WEBGL_lose_context')?.loseContext();
        }
        host.innerHTML = '';
      }
      setReady(false);
    };
  }, [pdbContent]);

  // Apply styling whenever the colour mode or variant changes without resetting user camera.
  useEffect(() => {
    const viewer = viewerRef.current;
    if (!ready || !viewer) return;

    const cartoon =
      mode === 'plddt'
        ? { colorfunc: (atom: any) => plddtColor(Number(atom.b)) }
        : { color: 'spectrum' };

    viewer.removeAllLabels();
    viewer.setStyle({}, { cartoon });

    if (hasSite) {
      viewer.setStyle(
        { resi: position },
        { cartoon, stick: { color: '#0F1729', radius: 0.32 }, sphere: { color: '#0F1729', scale: 0.32 } },
      );
      viewer.addLabel(
        variant,
        {
          backgroundColor: '#0F1729',
          backgroundOpacity: 0.92,
          fontColor: '#FFFFFF',
          fontSize: 12,
          borderRadius: 4,
          padding: 3,
          inFront: true,
        },
        { resi: position, atom: 'CA' },
      );
    }

    viewer.render();
  }, [ready, mode, hasSite, position, variant]);

  // Frame the structure once per newly loaded model.
  useEffect(() => {
    const viewer = viewerRef.current;
    if (!ready || !viewer) return;
    viewer.zoomTo();
    viewer.zoom(1.3);
    viewer.render();
  }, [ready]);

  useEffect(() => {
    const viewer = viewerRef.current;
    if (!ready || !viewer) return;
    viewer.spin(spinning ? 'y' : false);
  }, [ready, spinning]);

  const focusSite = () => {
    if (!hasSite) return;
    viewerRef.current?.zoomTo({ resi: position }, 600);
  };

  const resetView = () => {
    viewerRef.current?.zoomTo({}, 600);
  };

  return (
    <div className="flex flex-col gap-2">
      <div className="relative overflow-hidden rounded-[4px] border border-line bg-white" style={{ height }}>
        <div
          ref={hostRef}
          className="mol-host absolute inset-0"
          role="img"
          aria-label={`3D structure with residue ${variant} highlighted`}
        />
        {!ready && !failed && <div className="skeleton absolute inset-3" />}
        {failed && (
          <p className="absolute inset-0 grid place-items-center text-[13px] text-ink-subtle">
            The 3D viewer could not be loaded.
          </p>
        )}

        <div className="absolute right-2 top-2 flex gap-1">
          {hasSite && (
            <IconButton label={`Focus on residue ${position}`} onClick={focusSite}>
              <Crosshair className="h-3.5 w-3.5" />
            </IconButton>
          )}
          <IconButton label="Reset view" onClick={resetView}>
            <Maximize className="h-3.5 w-3.5" />
          </IconButton>
          <IconButton label={spinning ? 'Stop rotation' : 'Rotate'} onClick={() => setSpinning((s) => !s)}>
            {spinning ? <Pause className="h-3.5 w-3.5" /> : <Play className="h-3.5 w-3.5" />}
          </IconButton>
        </div>
      </div>

      <div className="flex flex-wrap items-center justify-between gap-x-4 gap-y-2 text-[12px] text-ink-subtle">
        {mode === 'plddt' ? (
          <div className="flex flex-wrap items-center gap-x-3 gap-y-1">
            <span className="font-medium text-ink-muted">pLDDT</span>
            {PLDDT_BANDS.map((band) => (
              <span key={band.label} className="inline-flex items-center gap-1.5 tabular">
                <span className="h-2.5 w-2.5 rounded-sm" style={{ background: band.color }} aria-hidden />
                {band.label}
              </span>
            ))}
          </div>
        ) : (
          <span>N-terminus → C-terminus</span>
        )}

        <div className="inline-flex rounded-md border border-line p-0.5" role="group" aria-label="Colour scheme">
          {(['plddt', 'rainbow'] as const).map((m) => (
            <button
              key={m}
              type="button"
              aria-pressed={mode === m}
              onClick={() => setMode(m)}
              className={`rounded px-2 py-0.5 text-[12px] font-medium transition-colors ${
                mode === m ? 'bg-ink text-white' : 'text-ink-subtle hover:text-ink'
              }`}
            >
              {m === 'plddt' ? 'Confidence' : 'Chain position'}
            </button>
          ))}
        </div>
      </div>
    </div>
  );
}

function IconButton({ label, onClick, children }: { label: string; onClick: () => void; children: ReactNode }) {
  return (
    <button
      type="button"
      onClick={onClick}
      title={label}
      aria-label={label}
      className="grid h-7 w-7 place-items-center rounded-md border border-line bg-white/90 text-ink-muted shadow-card backdrop-blur transition-colors hover:text-ink"
    >
      {children}
    </button>
  );
}
