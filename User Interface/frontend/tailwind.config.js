/** @type {import('tailwindcss').Config} */
export default {
  content: ['./index.html', './src/**/*.{ts,tsx}'],
  theme: {
    extend: {
      colors: {
        // Warm archival paper & carbon ink — scientific publication palette
        canvas: '#F8F7F4',
        tint: '#F1EFEA',
        surface: '#FFFFFF',
        line: {
          DEFAULT: '#E2DFD7',
          strong: '#C9C4B8',
        },
        ink: {
          DEFAULT: '#18181B',
          muted: '#3F3F46',
          subtle: '#63625D',
          faint: '#8E8B82',
        },
        // Semantic clinical palette — reserved strictly for evidence signals
        path: {
          DEFAULT: '#A61B1B',
          soft: '#FDF2F2',
          line: '#EAB5B5',
        },
        vus: {
          DEFAULT: '#9A4D08',
          soft: '#FEF8EC',
          line: '#E9CA8A',
        },
        benign: {
          DEFAULT: '#146C43',
          soft: '#EFFAF3',
          line: '#A2D9BA',
        },
      },
      fontFamily: {
        serif: ['Newsreader', 'Georgia', 'Cambria', 'serif'],
        sans: ['Inter', 'system-ui', '-apple-system', 'Segoe UI', 'sans-serif'],
        mono: ['"JetBrains Mono"', 'ui-monospace', 'SFMono-Regular', 'Menlo', 'monospace'],
      },
      boxShadow: {
        sheet: '-20px 0 44px -16px rgb(24 24 27 / 0.18)',
      },
      maxWidth: {
        page: '1320px',
      },
    },
  },
  plugins: [],
};
