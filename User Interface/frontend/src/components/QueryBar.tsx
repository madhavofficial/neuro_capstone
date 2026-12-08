import { useEffect, useState, type FormEvent } from 'react';
import { ArrowRight, Loader2, Search, X } from 'lucide-react';
import { parseVariantQuery, type VariantQuery } from '../lib/variantQuery';

interface QueryBarProps {
  initialValue?: string;
  disabled?: boolean;
  compact?: boolean;
  onSubmit: (query: VariantQuery) => void;
  onClear?: () => void;
}

export default function QueryBar({
  initialValue = '',
  disabled = false,
  compact = false,
  onSubmit,
  onClear,
}: QueryBarProps) {
  const [value, setValue] = useState(initialValue);
  const [touched, setTouched] = useState(false);

  useEffect(() => {
    setValue(initialValue);
  }, [initialValue]);

  const parsed = parseVariantQuery(value);
  const invalid = touched && value.trim().length > 0 && !parsed;

  const handleSubmit = (e: FormEvent) => {
    e.preventDefault();
    setTouched(true);
    if (!parsed || disabled) return;
    onSubmit(parsed);
  };

  return (
    <form onSubmit={handleSubmit} className="w-full" noValidate>
      <div
        className={`flex items-center gap-2.5 border bg-surface transition-colors focus-within:border-ink ${
          invalid ? 'border-path' : 'border-line-strong'
        } ${compact ? 'h-10 rounded-[6px] px-3' : 'h-12 rounded-[6px] px-4'}`}
      >
        <Search aria-hidden className="h-4 w-4 shrink-0 text-ink-faint" />
        <label htmlFor="variant-query" className="sr-only">
          Gene and missense variant
        </label>
        <input
          id="variant-query"
          type="text"
          value={value}
          onChange={(e) => {
            setValue(e.target.value);
            if (touched) setTouched(false);
          }}
          disabled={disabled}
          autoComplete="off"
          spellCheck={false}
          placeholder="Gene and missense variant — e.g. SNCA A53T or SNCA:p.Ala53Thr"
          className={`min-w-0 flex-1 border-0 bg-transparent font-mono text-ink outline-none placeholder:font-sans placeholder:text-ink-faint focus-visible:outline-none disabled:opacity-60 ${
            compact ? 'text-[13px]' : 'text-[14px]'
          }`}
        />

        {parsed && !compact && (
          <span className="hidden shrink-0 border border-line bg-canvas px-2 py-0.5 font-mono text-[11.5px] text-ink-muted sm:inline">
            {parsed.gene} · {parsed.variant}
          </span>
        )}

        {value && !disabled && (
          <button
            type="button"
            onClick={() => {
              setValue('');
              setTouched(false);
              onClear?.();
            }}
            aria-label="Clear query"
            className="grid h-7 w-7 shrink-0 place-items-center text-ink-faint transition-colors hover:text-ink"
          >
            <X className="h-3.5 w-3.5" />
          </button>
        )}

        <button
          type="submit"
          disabled={disabled || !value.trim()}
          className="btn-primary h-7 shrink-0 px-3 text-[12.5px]"
        >
          {disabled ? (
            <>
              <Loader2 aria-hidden className="h-3.5 w-3.5 animate-spin" />
              Running
            </>
          ) : (
            <>
              Analyze
              <ArrowRight aria-hidden className="h-3.5 w-3.5" />
            </>
          )}
        </button>
      </div>

      {invalid && (
        <p role="alert" className="mt-1.5 text-[12.5px] text-path">
          Enter a gene symbol and missense substitution, such as <span className="font-mono">SNCA A53T</span> or{' '}
          <span className="font-mono">SNCA:p.Ala53Thr</span>.
        </p>
      )}
    </form>
  );
}
