"""Exact checks for two-message prefix codes. Run with python -B verify.py."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from heapq import heapify, heappop, heappush
from itertools import accumulate
import json
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are required. Remove -O, -OO and PYTHONOPTIMIZE.")

HERE = Path(__file__).resolve().parent
SELECTED = (4, 5, 6, 8, 10, 12, 16, 24, 32)


def read_data(name):
    def unique(pairs):
        fields = dict(pairs)
        assert len(fields) == len(pairs), "Duplicate JSON key"
        return fields

    return json.loads((HERE / name).read_bytes(), object_pairs_hook=unique)


def rational(text):
    assert isinstance(text, str)
    return F(text)


def canonical(b, m):
    if min(b, m) < 2:
        raise ValueError("Use zero directly in degenerate cases")
    out = []
    k = 2
    while len(out) < b:
        out.extend([k] * min(m, k-1))
        k += 1
    return out[:b]


def huffman(p):
    """Compute weighted length, keeping all legal zero-weight symbols."""
    q = list(p)
    assert q and min(q) >= 0
    heapify(q)
    ans = 0
    while len(q) > 1:
        w = heappop(q) + heappop(q)
        heappush(q, w)
        ans += w
    return ans


def check_pair(b, m, cert):
    c = canonical(b, m)
    p = [rational(a) for a in cert["p"]]
    assert len(p) == b and sorted(p, reverse=True) == p and min(p) >= 0 and sum(p) == 1
    primal = 1 + huffman(p) - sum(a*x for a, x in zip(c, p))
    # Check the supplied edges directly, independently of graph enumeration.
    balance = defaultdict(F)
    expected = [F(0)] * b
    for i, j, h, t, amount in cert["flow"]:
        assert all(type(v) is int for v in (i, j, h, t))
        assert i >= 0 and j >= 1 and i + 2*j <= b
        assert h >= i and t >= 0 and h-i+t == 2*j
        assert h + 2*t <= b and (t or h == b)
        w = rational(amount)
        assert w > 0
        balance[i, j] += w
        balance[h, t] -= w
        for r in range(i, b):
            expected[r] += w
    # All arcs increase i+j, so a nonnegative unit flow decomposes into paths.
    assert {k: v for k, v in balance.items() if v} == {(0, 1): 1, (b, 0): -1}
    # Prefix sums are sufficient: decreasing p is a mixture of uniform prefixes.
    sums = accumulate(z - d for z, d in zip(expected, c))
    dual = 1 + max(part/k for k, part in enumerate(sums, 1))
    assert primal == dual == rational(cert["value"]), (b, m, primal, dual)
    return max(F(0), primal)


def weights(m):
    """The queue starts after lifting a bottom leaf and pairing the rest."""
    Q = [1] + [2]*(m-1)
    w = {m: 1}
    for k in range(m-1, 1, -1):
        assert len(Q) == k+1 and Q == sorted(Q) and Q[-1] <= 2*Q[0]
        w[k] = Q[0] + Q[1]
        assert Q[-1] <= w[k]
        Q.extend([w[k]]*(k-1))
        Q = [x+y for x, y in zip(Q[::2], Q[1::2])]
    assert len(Q) == 2
    return sum(Q), w


def check_queues():
    W = []
    for m in range(2, 129):
        total, w = weights(m)
        p = [1]*(2*m-1)
        cost = m*len(p)
        for k in range(m-1, 1, -1):
            p.extend([w[k]]*(k-1))
            cost += k*(k-1)*w[k]
        assert len(p) == m*(m+1)//2 and total == sum(p)
        assert cost - huffman(p) == 1
        W.append(total)
        # Replace m unit leaves by uniform subtrees of height r. Extend
        # one leaf in each to create a reserve. Scale all masses by 2^r.
        if m <= 25:
            for r in (0, 1, 3, 6):
                n = 1 << r
                pp = [n*a for a in p[m:]] + [1]*(m*n)
                newcost = n*cost + m*n*r + m
                assert sum(pp) == n*total and newcost - huffman(pp) == n+m
                assert len(pp) == m*(m+1)//2 + m*(n-1)
    assert W[:8] == [3, 8, 20, 50, 122, 292, 692, 1646]
    print("Integer queues: m = 2..128. Reserve repairs: 96/96.")
    return dict(enumerate(W, 2))


def check_canonical(totals):
    data = read_data("canonical.json")
    pairs = [(b, m) for b in range(2, 11) for m in range(2, b+1)]
    pairs += [(b, m) for b in (11, 12, 16, 20, 24, 32, 48, 64) for m in (2, 3, 4, b)]
    assert len(pairs) == 77 and set(data) == {f"{b},{m}" for b, m in pairs}
    values = {}
    for b, m in pairs:
        value = check_pair(b, m, data[f"{b},{m}"])
        assert 0 <= value <= 1 - F(1, totals[m])
        values[b, m] = value
    print("Canonical certificates: 77/77 matching lower and upper bounds.")
    return values


# Independent two-layer enumeration on small alphabets.
@cache
def full(n):
    """Sorted depths of leaves of full binary trees, unordered children."""
    if n == 1:
        return ((0,),)
    return tuple(sorted({tuple(sorted(x+1 for x in a+b))
                         for j in range(1, n//2+1)
                         for a in full(j) for b in full(n-j)}))


@cache
def spare(n):
    """A nonempty unused prefix is necessary. Reserve one deepest leaf."""
    return tuple(sorted({a[:-1] for a in full(n+1)}))


@cache
def assigned(b, offsets):
    """Partition b actions into nonempty groups; keep one witness per cost."""
    tail = len(offsets)-1
    if tail == 0:
        return {tuple(offsets[0]+d for d in v): ((offsets[0], v),) for v in spare(b)}
    out = {}
    for count in range(1, b-tail+1):
        for x in spare(count):
            add = tuple(offsets[0]+d for d in x)
            for rest, witness in assigned(b-count, offsets[1:]).items():
                e = tuple(sorted(add+rest))
                out.setdefault(e, ((offsets[0], x),)+witness)
    return out


def profiles(b, m):
    out = {}
    # Subtracting one from each first depth absorbs the additive bit.
    for up in spare(m):
        r = tuple(depth-1 for depth in up)
        for e, w in assigned(b, r).items():
            out.setdefault(e, w)
    return out


def prefix_sums(e):
    return tuple(accumulate(e))


def dominates(x, y):
    return all(u <= v for u, v in zip(x, y))


def payoff(e, d):
    return tuple(F(x-y, i) for i, (x,y) in
                 enumerate(zip(prefix_sums(d),prefix_sums(e)),1))


def check_game(e, cert):
    """A mixture of uniform initial segments gives a decreasing probability law.
    A mixture of full trees bounds the payoff for every such law.
    """
    b = len(e)
    paid = [payoff(e, d) for d in full(b)]
    x = [rational(a) for a in cert['column']]
    y = [rational(a) for a in cert['row']]
    assert len(x) == b and len(y) == len(paid)
    assert min(x+y) >= 0 and sum(x) == sum(y) == 1
    lower = min(sum(a*t for a,t in zip(r,x)) for r in paid)
    upper = max(sum(a*t for a,t in zip(c,y)) for c in zip(*paid))
    assert lower == upper == rational(cert['value']), (e, lower, upper)
    return lower


def family(b, saved):
    witnesses, games, rows = {}, {}, []
    frontier = {d:prefix_sums(d) for d in full(b)}
    best, winner = F(0), None
    for m in range(2,b+1):
        candidates = profiles(b,m)
        # A cheaper feasible e' with <=m groups and no larger prefix sums
        # has at least this gain against every decreasing probability law.
        count = 0
        for e in sorted(candidates, key=lambda u: (sum(prefix_sums(u)), u)):
            cost = prefix_sums(e)
            if any(dominates(v,cost) for v in frontier.values()):
                continue
            key = ','.join(map(str,e))
            cert = saved['games'][key]
            gain = check_game(e,cert)
            assert gain < 1
            games[key] = cert
            witnesses[key] = [[r,list(v)] for r,v in candidates[e]]
            frontier[e] = cost
            count += 1
            if gain > best:
                best,winner = gain,key
        # Explicitly check complete coverage even after pruning.
        assert all(any(dominates(v,prefix_sums(e)) for v in frontier.values())
                   for e in candidates)
        rows.append(dict(max_rows=m,profiles=len(candidates),new_games=count,
                         supremum=str(best),winner=winner))
    return dict(answers=rows,witnesses=witnesses,games=games)


def check_enumeration(values):
    data = read_data("enumeration.json")
    assert set(data) == {str(b) for b in range(2, 11)}
    cases = games = 0
    for b in range(2, 11):
        raw = data[str(b)]
        result = family(b, raw)
        assert result == raw
        for entry in result["answers"]:
            m = entry["max_rows"]
            assert rational(entry["supremum"]) == values[b, m]
            cases += 1
            games += entry["new_games"]
        assigned.cache_clear()
    assert (cases, games) == (45, 32)
    print("Two-layer enumeration: 45/45 matching optima, 32 matrix games checked.")


def check_example(values):
    """Boundary weights for the five-output example in the introduction."""
    a = (4, 2, 0, 1, 0)
    b = (0, 0, 2, 0, 1)
    coarse = (huffman([10, 0]), huffman(x+y for x, y in zip(a, b)))
    split = (huffman([7, 3, 0]), huffman(a) + huffman(b))
    assert coarse == (10, 22) and split == (13, 15)
    assert F(sum(coarse) - sum(split), 10) == values[5, 2]
    print("Five outputs: limiting costs 32/10 and 28/10 bits.")


def separation():
    """Masks 1, 2, 4, 8 select X, Z, G, Y. Cell weights sum to 140."""
    laws = (((1, 7, 1, 11), (3, 1, 9, 1)), ((3, 7, 9, 1), (1, 1, 1, 11)))

    def projected(rows, mask):
        out = Counter()
        for x, line in enumerate((*rows, (1, 1, 1, 1))):
            for z, w in enumerate(line, 1):
                code = (x, z, int(x == 2), 0 if x == 2 else z)
                key = tuple(v for j, v in enumerate(code) if mask & (1 << j))
                out[key] += w if x == 2 else 4*w
        assert sum(out.values()) == 140 and min(out.values()) > 0
        return out

    for mask in range(1, 16):
        p, q = (projected(rows, mask) for rows in laws)
        assert sorted(p.values()) == sorted(q.values())
        if not (mask & 1):
            assert p == q
    for rows, expected, want in zip(laws, ((31, 21, 0), (35, 19, 0)), (102, 104)):
        totals = []
        for first, cost, replies in ((4, 35, (68, 0)), (1, 50, expected)):
            up = projected(rows, first)
            joint = projected(rows, first | 8)
            left = huffman(up.values())
            right = [huffman(w for (j, _), w in joint.items() if i == j)
                     for (i,) in sorted(up)]
            assert left == 4*cost and right == [4*v for v in replies]
            totals.append(F(left + sum(right), 140))
        assert totals == [F(103, 35), F(want, 35)]
        assert totals[0] - min(totals) == (F(1, 35) if want == 102 else 0)
    print("Two laws: 15/15 matching spectra. Costs (coarse, split) in bits:")
    print("  P = (103/35, 102/35), Q = (103/35, 104/35).")


def check_common_prefix():
    """All integer costs below are in thousandths of a bit."""
    rows = [[9, F(1, 8)*8], [1, F(9, 8)*8], [580] + [50]*8]
    merged = [[sum(pair) for pair in zip(*rows[:2])], rows[2]]
    for parts, expected in ((merged, (1000, 2230, 2200)), (rows, (1020, 2206, 2200))):
        first = huffman(list(map(sum, parts)))
        ordered = [sorted(row, reverse=True) + [0]*(9-len(row)) for row in parts]
        v = list(map(sum, zip(*ordered)))
        assert sum(v) == 1000 and v[2:] == [50]*7
        common = huffman(v)
        separate = sum(huffman(row) for row in parts)
        assert (first, common, separate) == expected
        assert v[0] + 4*sum(v[1:]) == common
    print("Common prefix set: 3.230 to 3.226. Separate sets: 3.200 to 3.220.")


def table_tex(values):
    lines = [r"\begin{tabular}{@{}rrrrr@{}}", r"\toprule",
             r"$b$ & $m=2$ & $m=3$ & $m=4$ & $m=b$ \\", r"\midrule"]
    for b in SELECTED:
        cells = ["$" + str(values[b, m]) + "$" for m in (2, 3, 4, b)]
        lines.append(" & ".join([str(b)] + cells) + r" \\")
    return "\n".join(lines + [r"\bottomrule", r"\end{tabular}", ""])


def values_csv(values):
    return "b,m,loss_bits_exact\n" + "".join(
        f"{b},{m},{v}\n" for (b, m), v in sorted(values.items()))


def main():
    totals = check_queues()
    values = check_canonical(totals)
    check_enumeration(values)
    check_example(values)
    separation()
    check_common_prefix()
    assert (HERE / "table.tex").read_text(encoding="ascii") == table_tex(values)
    assert (HERE / "values.csv").read_text(encoding="ascii") == values_csv(values)
    print("Checked table.tex and values.csv against the exact optima.")
    print("b          m=2          m=3          m=4          m=b")
    for b in SELECTED:
        print(f"{b:<2}" + "".join(f"{str(values[b, m]):>13}" for m in (2, 3, 4, b)))
    print("All checks passed.")


if __name__ == "__main__":
    main()


