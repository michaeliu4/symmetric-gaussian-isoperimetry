#!/usr/bin/env python3
"""Read-only V207/V209 replay from the primary .py files and proposed trees."""
import ast
import gzip
import hashlib
import json
import math
import sys
from collections import Counter
from fractions import Fraction
if "--gmp" in sys.argv:
    from gmpy2 import mpq as Q
    sys.argv.remove("--gmp")
else:
    Q = Fraction
from functools import lru_cache
from pathlib import Path

PINS = {
    "V207": "206d51a2106a382b9d78b59cce6c4619219d692a90862401de16e44840cb2b77",
    "V209": "e70d6af560962f4e31b997c1d83834688b9f86c4d0df075fadb3f99124ecf6eb",
}
EPS = Q(1, 100000)


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def upward(x):
    # Strict even on square inputs. Verify both endpoints by squaring.
    require(x >= 0, "negative radical")
    scaled = x * 10**24
    n = math.isqrt(scaled.numerator // scaled.denominator)
    require(n*n <= scaled < (n+1)**2, "isqrt")
    return Q(n+1, 10**12)


def exact_div(x, y):
    # In particular max(0, ...) can produce literal zero before /2.
    require(isinstance(x, (int, Q)) and isinstance(y, (int, Q)), "inexact operand")
    return Q(x, y)


class Rationalize(ast.NodeTransformer):
    """Replace decimal tokens by exact constants before evaluating expressions."""
    def __init__(self, source, env):
        self.lines = source.splitlines()
        self.env = env

    def visit_Constant(self, node):
        if isinstance(node.value, float):
            token = self.lines[node.lineno-1][node.col_offset:node.end_col_offset]
            name = f"_decimal_{node.lineno}_{node.col_offset}"
            self.env[name] = Q(Fraction(token))
            return ast.Name(name, ast.Load())
        return node

    def visit_BinOp(self, node):
        self.generic_visit(node)
        if isinstance(node.op, ast.Div):
            return ast.Call(ast.Name("div", ast.Load()), [node.left, node.right], [])
        if isinstance(node.op, ast.Pow):
            require(isinstance(node.right, ast.Constant) and type(node.right.value) is int
                    and node.right.value >= 0, "unexpected power")
        return node


def extract(source):
    env = dict(div=exact_div, q=lambda x: Q(x) if type(x) is int else x, sqrup=upward)
    module = Rationalize(source, env).visit(ast.parse(source))
    funcs = {n.name: n for n in module.body if isinstance(n, ast.FunctionDef)}
    check, run = funcs["check"], funcs["run"]
    # Keep the original admissibility rules up to the parameter search loop.
    stop = next(i for i, stmt in enumerate(run.body) if isinstance(stmt, ast.For))
    require(run.body[stop].iter.id == "params", "choice loop")
    run.body[stop:] = [ast.Return(ast.Name("params", ast.Load()))]
    # Annotate successful returns so a vacuous box cannot mask the minimum
    # on a physical box. The last return is the linked Schur improvement.
    for ret in ast.walk(check):
        if isinstance(ret, ast.Return) and isinstance(ret.value, ast.Tuple):
            a, h = ret.value.elts
            label = ("empty" if isinstance(a, ast.Constant) else
                     "ordinary" if isinstance(h, ast.Name) else "linked")
            ret.value.elts.append(ast.Constant(label))
    rows = next(n for n in module.body if isinstance(n, ast.Assign))
    band_loop = next(n for n in module.body[-1].body if isinstance(n, ast.For))
    bands = ast.Assign([ast.Name("bands", ast.Store())], band_loop.iter)
    module.body = [check, run, rows, bands]
    exec(compile(ast.fix_missing_locations(module), "primary-sign-test", "exec"), env)
    require(len(env["rows"]) == 37 and len(env["bands"]) == 10, "base table")
    bases = []
    for row in env["rows"]:
        a, b, p, t, *default = row
        for m, B in env["bands"]:
            require(a < b and 0 < p < t and 0 < m < B, "root intervals")
            bases.append(tuple(map(Q, (a, b, p, t, m, B, *default))))
    return bases, env["run"], env["check"]


@lru_cache(None)
def parameter(strings):
    require(len(strings) in (4, 5) and all(type(x) is str for x in strings), strings)
    return tuple(Q(Fraction(x)) for x in strings)


def verify_tree(tree, base, choices, check):
    a, b, p, t, m, B, *default = base
    todo = [(tree, a, b, p, t, "")]
    counts = Counter()
    low_a = low_h = None
    depth = splits = 0
    while todo:
        branch, a, b, p, t, path = todo.pop()
        require(type(branch) is list and len(path) <= 31, path)
        if len(branch) == 3:
            axis, left, right = branch
            require(type(axis) is int and axis in (0, 1), path)
            splits += 1
            if axis == 0:
                z = (a+b)/2
                todo.extend([(right, z, b, p, t, path+"1"), (left, a, z, p, t, path+"0")])
            else:
                z = (p+t)/2
                todo.extend([(right, a, b, z, t, path+"1"), (left, a, b, p, z, path+"0")])
            continue
        require(len(branch) == 1 and type(branch[0]) is list, path)
        param = parameter(tuple(branch[0]))
        args = (a, b, p, t, m, B)
        require(param in choices(*args, *default, len(path)), ("choice", path, param))
        A, H, label = check(*args, *param)
        require(type(A) in (int, Q) and type(H) in (int, Q)
                and A > EPS and H > EPS, ("sign", path, A, H))
        counts[label] += 1
        depth = max(depth, len(path))
        if label != "empty":
            if low_a is None or A < low_a[0]:
                low_a = (A, path)
            if low_h is None or H < low_h[0]:
                low_h = (H, path)
    require(sum(counts.values()) == splits + 1, "binary tree")
    return counts, depth, low_a, low_h


def verify(directory, name):
    src = (directory / (name + ".py")).read_bytes()
    require(hashlib.sha256(src).hexdigest() == PINS[name], "primary source digest")
    bases, choices, check = extract(src.decode())
    folder = directory / (name + "-partitions")
    require(len(list(folder.glob("*.json.gz"))) == len(bases), "tree count")
    print(name, "source", PINS[name], flush=True)
    counts = Counter()
    max_depth = 0
    low_a, low_h, records, hashes = [], [], [], []
    digest = hashlib.sha256()
    for i, base in enumerate(bases):
        data = (folder / f"{i:03d}.json.gz").read_bytes()
        hashes.append(dict(index=i, sha256=hashlib.sha256(data).hexdigest()))
        doc = json.loads(gzip.decompress(data))
        require(doc["source"] == name and doc["index"] == i
                and tuple(Q(Fraction(x)) for x in doc["base"]) == base, ("root", i))
        try:
            c, depth, A, H = verify_tree(doc["tree"], base, choices, check)
        except Exception as e:
            raise ValueError((name, i)) from e
        counts += c
        max_depth = max(max_depth, depth)
        if A is not None:
            low_a.append((A[0], i, A[1]))
            low_h.append((H[0], i, H[1]))
        # Historical records use (1,1) for an empty box.
        def old_min(value):
            if value is None:
                return 1
            return min(1, value[0]) if c["empty"] else value[0]
        records.append(dict(index=i, leaves=sum(c.values()), depth=depth,
                            minimum_A_exact=str(old_min(A)), minimum_H_exact=str(old_min(H)),
                            fallbacks=0))
        digest.update((json.dumps(records[-1], sort_keys=True)+"\n").encode())
        if (i+1) % 25 == 0:
            print(name, "roots", i+1, "leaves", sum(counts.values()), flush=True)
    print(name, "roots", len(records), "leaves", sum(counts.values()),
          "max_depth", max_depth, dict(counts))
    for key, lows in (("A", low_a), ("H", low_h)):
        x, i, path = min(lows)
        n = x.numerator * 10**16 // x.denominator
        print(name, key, "minimum on non-discarded boxes in",
              f"[{n},{n+1}) / 10^16", "root", i, "path", path)
    print(name, "recomputed records sha256", digest.hexdigest(), flush=True)
    # Only now read previous outputs for agreement. They never direct traversal.
    require(hashes == json.loads((folder / "proposal-hashes.json").read_text()), "hash list")
    previous = list(map(json.loads, (folder / "verified.jsonl").read_text().splitlines()))
    require(len(records) == len(previous), "old log length")
    for rec, old in zip(records, previous):
        require(rec == old, ("archival comparison", name, rec["index"]))
    print(name, "PASS including every per-root minimum, depth, leaf count and tree hash", flush=True)


if __name__ == "__main__":
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[3] / "replays/tie16"
    for name in PINS:
        verify(root, name)
