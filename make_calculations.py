"""Run the calculations behind the paper. Each script writes into output/, mirroring data/.

    python make_calculations.py

The files in output/ should match the ones of the same name in data/. dry_feed_phase_check.py needs the
thermo package and runs only when it is installed. The screen itself has its own script, make_screening.py.
"""
import importlib.util
import runpy
from pathlib import Path

CODE = Path(__file__).resolve().parent / 'code'
ORDER = ['calculations/selectivity_bound', 'calculations/industrial_reactions', 'calculations/acetylene_and_methanation',
         'calculations/fig2_elements', 'calculations/total_annual_cost', 'calculations/tac_dmso_5pct', 'calculations/dryer',
         'calculations/nitrile_loss', 'calculations/payback_period', 'calculations/regeneration_heat',
         'screening/water_phase_groups', 'calculations/dry_feed_phase_check']

for name in ORDER:
    if name.endswith('dry_feed_phase_check') and importlib.util.find_spec('thermo') is None:
        print(f'----- {name}: skipped, needs the thermo package')
        continue
    print(f'----- {name}')
    runpy.run_path(str(CODE / f'{name}.py'), run_name='__main__')
