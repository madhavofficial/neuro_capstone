import type { ReactNode } from 'react';
import { Link, useLocation } from 'react-router-dom';

const NAV = [
  { to: '/', label: 'Analysis' },
  { to: '/methodology', label: 'Methodology' },
  { to: '/about', label: 'About' },
];

export default function Layout({ children }: { children: ReactNode }) {
  const { pathname } = useLocation();

  return (
    <div className="flex min-h-dvh flex-col bg-canvas text-ink">
      <header className="sticky top-0 z-30 border-b border-line bg-canvas/95 backdrop-blur">
        <div className="mx-auto flex h-13 max-w-page items-center justify-between gap-4 px-5 sm:px-8">
          <Link to="/" className="flex items-baseline gap-2.5">
            <span className="font-serif text-[18px] font-semibold tracking-[-0.015em] text-ink">
              NeuroCapstone
            </span>
            <span className="hidden font-mono text-[11px] uppercase tracking-[0.08em] text-ink-faint sm:inline">
              Variant Evidence
            </span>
          </Link>

          <nav aria-label="Primary" className="flex items-center gap-5">
            {NAV.map((item) => {
              const active = pathname === item.to;
              return (
                <Link
                  key={item.to}
                  to={item.to}
                  aria-current={active ? 'page' : undefined}
                  className={`border-b-2 py-3.5 text-[13px] font-medium transition-colors ${
                    active
                      ? 'border-ink text-ink'
                      : 'border-transparent text-ink-subtle hover:text-ink'
                  }`}
                >
                  {item.label}
                </Link>
              );
            })}
          </nav>
        </div>
      </header>

      <main className="mx-auto w-full max-w-page flex-1 px-5 py-7 sm:px-8 sm:py-9">
        {children}
      </main>

      <footer className="border-t border-line bg-canvas">
        <div className="mx-auto flex max-w-page flex-col gap-1 px-5 py-4 font-mono text-[11px] text-ink-faint sm:flex-row sm:items-center sm:justify-between sm:px-8">
          <span>NeuroCapstone · Computational evidence dossier for neurodegenerative missense variants</span>
          <span>Research instrument — not a clinical diagnosis.</span>
        </div>
      </footer>
    </div>
  );
}
