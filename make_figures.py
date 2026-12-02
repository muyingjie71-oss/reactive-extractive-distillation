"""Draw the figures of the paper into figures/.

    python make_figures.py              all figures
    python make_figures.py fig2 fig4    only these
"""
import runpy
import sys
from pathlib import Path

CODE = Path(__file__).resolve().parent / 'code'
FIGURES = ['fig1', 'fig2', 'fig3', 'fig4', 'fig5', 'fig6'] + \
          [f'extended_data_fig{i}' for i in range(1, 8)] + ['supplementary_fig1']

sys.path.insert(0, str(CODE))
for name in sys.argv[1:] or FIGURES:
    if name not in FIGURES:
        sys.exit(f'unknown figure {name}; choose from {", ".join(FIGURES)}')
    runpy.run_path(str(CODE / f'{name}.py'), run_name='__main__')
    print(f'figures/{name}.pdf')
