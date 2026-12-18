"""Selected exact checks for the estimates in the paper. See VERIFIER-INDEX.md."""
import argparse
import csv
from pathlib import Path
from collections import Counter
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Run Python without -O. The checks require assertions.")
root = Path(__file__).resolve().parent
def run(script, *args, from_root=False):
    file = root / script
    subprocess.run([sys.executable, "-B", str(file), *args], cwd=root if from_root else file.parent, check=True)
    print("PASS", script, flush=True)

def coverage():
    with (root / "contact-ledger.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    cases = {(int(item['k']), int(item['effective_n'])): item for item in rows}
    assert len(rows) == len(cases) == 284
    assert set(cases) == {(k,n) for k in range(9,17) for n in range(k+1,49)}
    routes = Counter()
    for (k,n), item in cases.items():
        assert int(item['tangent_d']) == n-1 and int(item['k+1']) == k+1
        assert (root / item['report']).is_file()
        assert (n > 4*k-2) == (item['selected'] == 'cap')
        assert (k == 16 and n >= 28) == (item['selected'] == 'regression16')
        assert item['selected'] not in ('R294','B237')
        routes['cap' if n > 4*k-2 else 12 if k <= 13 else 14 if k == 16 and n >= 28 else 13] += 1
    assert routes == {'cap':32,12:153,13:78,14:21}
    assert sum(int(r['trace_term_restored']) for r in rows) == 36
    assert cases[9,10]['selected'] == 'R143-shifted'
    print('PASS 284 pairs: 32 initial exclusions, 153 in §12, 78 in §13, 21 in §14.',flush=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--last', action='store_true', help='only the ledger and the two §14 checks')
    opts = parser.parse_args()
    coverage()
    run('gap.py')
    run('iterate.py')
    if not opts.last:
        run('illustration.py')
        run('revision/check-table.py')
        run('release/checks/windows.py')
        run('replays/medium/certify_terminals.py')
        run('replays/quarter/independent_exact.py')
        run('release/checks/cap/cap_verify.py')
        run('release/checks/cap/trace_verify.py',str(root/'src'))
        run('direct-ten.py')
        run('release/checks/high/domains.py', from_root=True)
    print("Selected checks passed. See the verification index for the other computations.")
