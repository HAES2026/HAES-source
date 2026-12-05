import sys
import time


# --------------------------------------------------------------------------
# Loading (SPMF utility format; identical filtering rules to the samplers
# and the oracle: items absent from the investment table are dropped)
# --------------------------------------------------------------------------
def load_spmf(dataset_file, investments, delim=":"):
    transactions = []
    with open(dataset_file) as f:
        for line in f:
            parts = line.strip().split(delim)
            if len(parts) < 3 or not parts[0]:
                continue
            items = parts[0].split()
            utils = parts[2].split()
            trans = {}
            for k, it in enumerate(items):
                if it in investments:
                    trans[it] = trans.get(it, 0.0) + float(utils[k])
            if trans:
                transactions.append(trans)
    return transactions


def _item_key(it):
    try:
        return (0, int(it), it)
    except ValueError:
        return (1, 0, it)


# --------------------------------------------------------------------------
# First scan: mu(Tj), single-item aeub, Pruning Strategy 1
# --------------------------------------------------------------------------
def first_scan(transactions, investments):
    mu_sum = {}
    for trans in transactions:
        mu = max(trans.values())
        for it in trans:
            mu_sum[it] = mu_sum.get(it, 0.0) + mu
    return {it: mu_sum[it] / investments[it] for it in mu_sum}


# --------------------------------------------------------------------------
# AE-List container
# --------------------------------------------------------------------------
class AEList(object):
    __slots__ = ("items", "inv", "entries")

    def __init__(self, items, inv, entries):
        self.items = items  # tuple, in aeub (processing) order
        self.inv = inv  # inv(X) = sum of global item investments
        self.entries = entries  # list of (tid, u, mru, minrinv, rn),

    def utility(self):
        return sum(e[1] for e in self.entries)

    def ae(self):
        return self.utility() / (self.inv * len(self.items))


# --------------------------------------------------------------------------
# Second scan: 1-item AE-Lists + EAECS (Algorithm 1, lines 5-10)
# --------------------------------------------------------------------------
def second_scan(transactions, investments, kept, order_index, minae,
                build_eaecs=True):
    entries = {it: [] for it in kept}
    pair_mu = {} if build_eaecs else None

    for tid, trans in enumerate(transactions):
        t_items = [it for it in trans if it in kept]  # Alg 1, line 6
        if not t_items:
            continue
        t_items.sort(key=lambda it: order_index[it])  # Alg 1, line 7
        n = len(t_items)
        mru = [0.0] * n
        mrinv = [0.0] * n
        run_mru, run_minv = 0.0, 0.0
        for p in range(n - 1, -1, -1):
            mru[p], mrinv[p] = run_mru, run_minv
            u_p = trans[t_items[p]]
            inv_p = investments[t_items[p]]
            run_mru = u_p if u_p > run_mru else run_mru
            run_minv = inv_p if (run_minv == 0.0 or inv_p < run_minv) \
                else run_minv
        for p, it in enumerate(t_items):
            entries[it].append((tid, trans[it], mru[p], mrinv[p],
                                n - 1 - p))
        if build_eaecs and n >= 2:
            mu = max(trans[it] for it in t_items)
            for p in range(n - 1):
                x = t_items[p]
                for q in range(p + 1, n):
                    key = (x, t_items[q])
                    pair_mu[key] = pair_mu.get(key, 0.0) + mu

    lists = {it: AEList((it,), investments[it], entries[it])
             for it in kept if entries[it]}
    eaecs = None
    if build_eaecs:
        eaecs = {k: s / (investments[k[0]] + investments[k[1]])
                 for k, s in pair_mu.items()}
    return lists, eaecs


def mae_of(ae_list):
    inv, L = ae_list.inv, len(ae_list.items)
    total = 0.0
    for (_tid, u, mru, minrinv, rn) in ae_list.entries:
        if mru == 0.0:
            continue  # case 3
        if mru > u / L:  # case 1
            total += (u + mru * rn) / ((inv + minrinv) * (L + rn))
        else:  # case 2
            total += (u + mru) / ((inv + minrinv) * (L + 1))
    return total


def construct(p_ae, px_ae, py_ae, stats=None):
    if stats is not None:
        stats["joins"] += 1
    if p_ae is None:
        inv = px_ae.inv + py_ae.inv
    else:
        inv = px_ae.inv + py_ae.inv - p_ae.inv
    ex, ey = px_ae.entries, py_ae.entries
    ep = p_ae.entries if p_ae is not None else None
    out = []
    i = j = k = 0
    while i < len(ex) and j < len(ey):
        tx, ty = ex[i][0], ey[j][0]
        if tx == ty:
            u = ex[i][1] + ey[j][1]
            if ep is not None:
                while ep[k][0] != tx:  # tids(Pxy) subset
                    k += 1  # of tids(P)
                u -= ep[k][1]
            _t, _u, mru, minrinv, rn = ey[j]
            out.append((tx, u, mru, minrinv, rn))
            i += 1
            j += 1
        elif tx < ty:
            i += 1
        else:
            j += 1
    return AEList(px_ae.items + (py_ae.items[-1],), inv, out)


# --------------------------------------------------------------------------
# Mining (Algorithm 2) -- iterative DFS, identical visit order
# --------------------------------------------------------------------------
def _mine(prefix_ae, extensions, minae, eaecs, out, stats, m, M,
          use_ps2, use_ps3):
    for idx, px_ae in enumerate(extensions):
        stats["candidates"] += 1
        L = len(px_ae.items)
        ae_val = px_ae.ae()
        if ae_val >= minae and m <= L <= M:  # Alg 2, lines 2-4
            out[tuple(sorted(px_ae.items, key=_item_key))] = ae_val
        if L >= M:
            continue
        if use_ps2 and mae_of(px_ae) < minae:  # Alg 2, line 6
            stats["ps2_pruned"] += 1
            continue
        x = px_ae.items[-1]
        child_exts = []
        for py_ae in extensions[idx + 1:]:  # Alg 2, line 8
            y = py_ae.items[-1]
            if use_ps3 and eaecs is not None:
                c = eaecs.get((x, y))
                if c is None or c < minae:  # Alg 2, line 9
                    stats["ps3_pruned"] += 1
                    continue
            child = construct(prefix_ae, px_ae, py_ae, stats)
            if child.entries:
                child_exts.append(child)
        if child_exts:
            _mine(px_ae, child_exts, minae, eaecs, out, stats, m, M,
                  use_ps2, use_ps3)


def maei(dataset_file=None, investments=None, minae=0.0, delim=":",
         m=1, M=None, transactions=None,
         use_ps1=True, use_ps2=True, use_ps3=True):
    assert investments is not None and minae >= 0.0
    if transactions is None:
        transactions = load_spmf(dataset_file, investments, delim)
    for it, v in investments.items():
        if v <= 0:
            raise ValueError(f"non-positive investment for item {it!r}")
    if M is None:
        M = max((len(t) for t in transactions), default=0)

    t0 = time.time()
    aeub1 = first_scan(transactions, investments)  # Alg 1, line 2
    kept = set(aeub1)
    if use_ps1:
        kept = {it for it in kept if aeub1[it] >= minae}  # PS1, line 3
    order = sorted(kept, key=lambda it: (aeub1[it], _item_key(it)))
    order_index = {it: p for p, it in enumerate(order)}  # line 4
    lists, eaecs = second_scan(transactions, investments, kept,
                               order_index, minae,
                               build_eaecs=use_ps3)  # lines 5-10
    t_scan = time.time() - t0

    stats = {"joins": 0, "candidates": 0, "ps2_pruned": 0,
             "ps3_pruned": 0}
    out = {}
    t0 = time.time()
    sys.setrecursionlimit(10000 + 10 * len(order))
    extensions = [lists[it] for it in order if it in lists]
    _mine(None, extensions, minae, eaecs, out, stats, m, M,
          use_ps2, use_ps3)  # line 11
    stats["scan_secs"] = t_scan
    stats["mine_secs"] = time.time() - t0
    return {"patterns": out, "order": order, "aeub1": aeub1,
            "stats": stats, "M": M, "m": m, "minae": minae}


# --------------------------------------------------------------------------
# The paper's worked example (Tables 1-3)
# --------------------------------------------------------------------------
PAPER_EUTIL = {"a": 2, "b": 4, "c": 2, "d": 1, "e": 4, "f": 5, "g": 2}
PAPER_INV = {"a": 77.0, "b": 64.0, "c": 84.0, "d": 108.0, "e": 90.0,
             "f": 55.0, "g": 160.0}
PAPER_QTY = [
    {"a": 2, "b": 1, "c": 5, "e": 5, "f": 1},
    {"b": 4, "c": 3, "d": 3, "e": 1},
    {"a": 1, "d": 3, "e": 1, "g": 5},
    {"b": 1, "c": 2, "e": 2, "f": 1, "g": 2},
    {"a": 2, "b": 1, "d": 1, "e": 2},
    {"a": 2, "c": 4, "d": 2, "f": 3, "g": 1},
]


def paper_transactions():
    return [{i: q * PAPER_EUTIL[i] for i, q in t.items()} for t in PAPER_QTY]


def run_paper_example(verbose=True):
    trans = paper_transactions()
    aeub1 = first_scan(trans, PAPER_INV)

    assert abs(aeub1["g"] - 33.0 / 160.0) < 1e-12

    r = maei(investments=PAPER_INV, minae=0.25, transactions=trans)
    assert r["order"] == ["d", "a", "e", "c", "f", "b"], r["order"]

    kept = set(r["order"])
    oi = {it: p for p, it in enumerate(r["order"])}
    lists, eaecs = second_scan(trans, PAPER_INV, kept, oi, 0.25)
    for it, frac in [("d", 49 / 108), ("a", 53 / 77), ("e", 62 / 90),
                     ("c", 59 / 84), ("f", 43 / 55), ("b", 52 / 64),
                     ("g", 33 / 160)]:
        assert abs(aeub1[it] - frac) < 1e-12, (it, aeub1[it], frac)

    FIG3_CONSISTENT = {
        "d": [(2, 3, 16, 64, 3), (3, 3, 4, 77, 2), (5, 1, 8, 64, 3),
              (6, 2, 15, 55, 3)],
        "b": [(1, 4, 0, 0, 0), (2, 16, 0, 0, 0), (4, 4, 0, 0, 0),
              (5, 4, 0, 0, 0)],
        "f": [(1, 5, 4, 64, 1), (4, 5, 4, 64, 1), (6, 15, 0, 0, 0)],
    }
    for it, rows in FIG3_CONSISTENT.items():
        got = [(t + 1, float(u), float(mru), float(mi), int(rn))
               for (t, u, mru, mi, rn) in lists[it].entries][:len(rows)]
        want = [(t, float(u), float(mru), float(mi), int(rn))
                for (t, u, mru, mi, rn) in rows]
        assert got == want, (it, got, want)
    FIG3_U = {
        "d": {2: 3, 3: 3, 5: 1, 6: 2}, "b": {1: 4, 2: 16, 4: 4, 5: 4},
        "c": {1: 10, 2: 6, 4: 4, 6: 8}, "a": {1: 4, 3: 2, 5: 4, 6: 4},
        "e": {1: 20, 2: 4, 3: 4, 4: 8, 5: 8},
        "f": {1: 5, 4: 5, 6: 15},
    }
    for it, umap in FIG3_U.items():
        got = {t + 1: u for (t, u, *_rest) in lists[it].entries}
        assert got == {k: float(v) for k, v in umap.items()}, (it, got)
        assert lists[it].inv == PAPER_INV[it]

    assert abs(lists["d"].ae() - 9.0 / 108.0) < 1e-12
    assert abs(lists["a"].ae() - 14.0 / 77.0) < 1e-12
    assert abs(lists["e"].ae() - 44.0 / 90.0) < 1e-12
    assert abs(mae_of(lists["d"]) - 0.2023708) < 1e-6

    da = construct(None, lists["d"], lists["a"])
    assert dict((t, u) for t, u, *_ in da.entries)[2] == 5.0
    dc = construct(None, lists["d"], lists["c"])
    dac = construct(lists["d"], da, dc)
    assert dict((t, u) for t, u, *_ in dac.entries)[5] == 14.0

    CONSISTENT = {("d", "c"): 0.1614, ("d", "e"): 0.1414,
                  ("d", "a"): 0.1459, ("d", "f"): 0.0920,
                  ("d", "b"): 0.1395, ("a", "e"): 0.1916,
                  ("a", "c"): 0.2173, ("a", "f"): 0.2651,
                  ("a", "b"): 0.1985}
    for (x, y), val in CONSISTENT.items():
        key = (x, y) if oi[x] < oi[y] else (y, x)
        trunc = int(eaecs[key] * 10000) / 10000.0  # paper truncates
        assert abs(trunc - val) < 1e-9, (key, eaecs[key], val)
    if verbose:
        print("maei.py: paper-example assertions passed (first-scan aeub "
              "fractions, derived order, order-robust Fig-3 rows, all "
              "order-independent fields, singleton ae on the printed "
              "tables, mae(d) per Def 4.5, both Construct anchors, "
              "9 EAECS cells by 4-decimal truncation).")
    return True


if __name__ == "__main__":
    run_paper_example(verbose=True)
