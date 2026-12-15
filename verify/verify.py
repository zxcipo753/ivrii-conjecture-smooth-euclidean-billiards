"""Run all local arithmetic and combinatorial checks, offline, under -O -I -W error -B.

These tests cover finite calculations in the manuscript. They do not
certify its theorems. Each file also runs separately with the same flags.
"""
from pathlib import Path
from subprocess import run
import sys


def main():
    base = Path(__file__).resolve().parent
    required = set(('action active commutation descent directions double ends flex grazing higher_signs '
                    'jets norm prolongation quadric section small_degrees switch symmetry trace transfer '
                    'transport web').split())
    names = {q.stem[7:] for q in base.glob('verify_*.py')}
    if not required.issubset(names):
        raise FileNotFoundError('missing checks '+str(sorted(required-names)))
    for task in sorted(required):
        p = base/('verify_'+task+'.py')
        print(p.name, flush=True)
        run([sys.executable, '-O', '-I', '-W', 'error', '-B', str(p)],
            check=True, cwd=str(base))
    print('PASS',len(required),'standalone check files. See the written proof for the theorem.')


if __name__ == '__main__':
    main()
