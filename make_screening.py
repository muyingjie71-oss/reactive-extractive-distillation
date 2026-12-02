"""Run the screen of amides and conventional entrainers (Fig. 5, Extended Data Figs. 4 and 5).

    python make_screening.py

Needs the packages of requirements-screening.txt. Results go to output/screening/, which must be empty or not
exist yet. The steps take about 20 minutes, four at a time where they can. At the end the two result tables are
compared with those in data/screening/.
"""
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCREEN = ROOT / 'code' / 'screening' / 'screen_amides.py'
OUT = ROOT / 'output' / 'screening'
if OUT.exists() and any(OUT.iterdir()):
    sys.exit(f'{OUT} is not empty. The steps add to the files already there, so empty it first.')


def run(*steps):
    """run the steps side by side and wait for all of them"""
    procs = [subprocess.Popen([sys.executable, str(SCREEN), *step]) for step in steps]
    if any(p.wait() for p in procs):
        sys.exit('a step failed')


run(['prescreen'])
run(['amount', 'do2016'], ['amount', 'mu2'], ['conventional', 'do2016'], ['conventional', 'mu2'])
run(['best_conventional'], ['best_conventional', 'both'])
run(['final'])

for name in ('amide_mixture_pairs.csv', 'mixtures.csv'):
    rerun, saved = (list(csv.reader(open(p, newline='', encoding='utf-8'))) for p in (OUT / name, ROOT / 'data' / 'screening' / name))
    print(f'{name}: {"same as" if rerun == saved else "differs from"} data/screening/{name}')
