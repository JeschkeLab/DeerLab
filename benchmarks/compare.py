"""
Compare the performance of the current working tree against another git revision.

The base revision is checked out into a temporary git worktree and benchmarked by
putting it first on PYTHONPATH. Both runs use the benchmark code of the current
working tree, such that the exact same analyses are timed.

Usage (from anywhere in the repository):

    python benchmarks/compare.py                    # compare against main
    python benchmarks/compare.py v1.1.0             # compare against any branch, tag or commit
    python benchmarks/compare.py main --fail 5      # fail if any mean time regresses by more than 5%
    python benchmarks/compare.py main -- -k 4pdeer  # pass extra arguments on to pytest
"""
import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path

root = Path(subprocess.check_output(['git', 'rev-parse', '--show-toplevel'], text=True).strip())
storage = root/'.benchmarks'


def run_benchmarks(pytest_args, pythonpath=None):
    env = dict(os.environ)
    if pythonpath is not None:
        env['PYTHONPATH'] = os.pathsep.join(filter(None, [str(pythonpath), env.get('PYTHONPATH')]))
    command = [sys.executable, '-m', 'pytest', str(root/'benchmarks'), f'--benchmark-storage={storage}', *pytest_args]
    # `python -m` puts the working directory first on sys.path, ahead of PYTHONPATH: run from the
    # checkout being benchmarked, otherwise the base run would import the working tree's deerlab
    cwd = pythonpath if pythonpath is not None else root
    return subprocess.run(command, cwd=cwd, env=env).returncode


def latest_run():
    "Run number of the most recently saved benchmark run"
    runs = sorted(storage.glob('*/[0-9][0-9][0-9][0-9]_*.json'), key=os.path.getmtime)
    return runs[-1].name.split('_')[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('base', nargs='?', default='main', help='git revision to compare against (default: main)')
    parser.add_argument('--fail', type=float, default=10, metavar='PERCENT',
                        help='exit with an error if any mean time regresses by more than PERCENT (default: 10)')
    parser.add_argument('pytest_args', nargs=argparse.REMAINDER, help='extra arguments for pytest, after --')
    args = parser.parse_args()
    pytest_args = [arg for arg in args.pytest_args if arg != '--']
    label = args.base.replace('/', '-')

    with tempfile.TemporaryDirectory() as tmp:
        worktree = Path(tmp)/'base'
        subprocess.run(['git', 'worktree', 'add', '--detach', '--quiet', str(worktree), args.base], cwd=root, check=True)
        try:
            print(f'\n=== Benchmarking base revision: {args.base}\n', flush=True)
            if run_benchmarks([f'--benchmark-save=base-{label}', *pytest_args], pythonpath=worktree) != 0:
                sys.exit(f'Benchmarks failed on the base revision {args.base}')
        finally:
            subprocess.run(['git', 'worktree', 'remove', '--force', str(worktree)], cwd=root, check=True)

    print('\n=== Benchmarking current working tree\n', flush=True)
    sys.exit(run_benchmarks(['--benchmark-save=head', f'--benchmark-compare={latest_run()}',
                             f'--benchmark-compare-fail=mean:{args.fail:g}%', *pytest_args]))


if __name__ == '__main__':
    main()
