"""Mozafari, De Micheli & Yang, 'Efficient Deterministic Preparation of Quantum States Using
Decision Diagrams', PRA 106, 022617 (2022), arXiv:2206.08588 -- reimplementation.

* ROADD (Sec. II.A): ordered decision diagram over the qubits in a chosen variable order,
  zero terminals removed, equal terminals merged, isomorphic sub-graphs merged (hash-consing),
  nodes whose two edges point to the same child eliminated (skipped levels -> G(1/2)).
* Post-order traversal (Eq. 4): p0 = t0/(t0+t1), with t weighted by 2^e for e eliminated levels.
* Pre-order traversal = Algorithm 1: branching node -> 2-controlled G(p0) (controls qA and
  'last |1> on the path'); one-child-only node -> 2-controlled NOT; eliminated levels ->
  2-controlled G(1/2); terminal -> phase (sign) + MCX on qA controlled by the branching nodes.
* qA starts in |1> (=|no>) and marked paths go to |0> (=|yes>).

FIX (documented): Algorithm 1 / Fig. 3 skip the ancilla computation for the last path p_k.
That leaves qA=|1> on p_k and |0> on all others (qA entangled, residual state not |0>).
We therefore DO compute the ancilla for p_k as well (one extra MCX).

Phase: the paper's '2-controlled phase gate on q' is realised as a CZ(qA, last1) (or Z on the
single remaining control), which acts exactly on the current-path mass (same isolation argument
as Sec. II.D).  Amplitudes in the benchmark are real so only a sign (pi phase) is needed.

Variants
  'paper' : controls exactly as in Algorithm 1 (qA dropped only while preparing p1, as stated
            in the text); MCX on qA with all branching nodes as controls.
  'poda'  : same circuit skeleton, but each control set is pruned to a minimal subset that still
            isolates the intended part of the (classically tracked) support -- free choice allowed
            by the task ('choose to minimise CNOT'); not in the paper.
Cost: shared model (Cost class of the reference code) for k-controlled Ry and k>=3 controlled X;
a 2-controlled X is an unpaired Toffoli = 6 CNOT.  'anc' = qA + clean ancillas needed by the
largest multi-controlled gate (k-1).  tcount = 4 per AND in compute/uncompute pairs (mcry, mcx k>=3)
+ 7 per unpaired Toffoli (ancilla-free Toffoli), rotations not counted in T.
depth = depth of the abstract gate sequence (each multi-controlled gate = 1 layer on its qubits).
"""
import importlib.util, math, sys, time
import numpy as np

import _bootstrap  # [port 2026-11-13] sys.path for atlaslib
from _bootstrap import REF_PATH  # [port 2026-11-13]
REF = REF_PATH  # [port 2026-11-13] was a hard-coded Windows path to v4051b8ac_sparse_sp_benchmark.py (not in package)
_spec = importlib.util.spec_from_file_location("ssb", REF); ssb = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ssb)
Cost, apply_xor_cond, apply_ry_cond, fidelity = ssb.Cost, ssb.apply_xor_cond, ssb.apply_ry_cond, ssb.fidelity

TERM = 'T'

# ---------------------------------------------------------------- ROADD construction
def build_dd(keys, amps, order, digits=12):
    """keys: python ints; order[l] = data qubit tested at DD level l (l=0 top).
    Returns (root, nodes, terms). Node id>=0: nodes[id]=(level, lo, hi) with lo/hi child ids or None.
    Terminal ids are encoded as ('T', value). Edges skip levels (eliminated nodes)."""
    n = len(order)
    uniq = {}; nodes = []
    def mk(level, lo, hi):
        if lo == hi:                 # reduction rule 2 (both edges to same child) -> eliminate
            return lo
        k = (level, lo, hi)          # reduction rule 1 (merge isomorphic sub-graphs)
        if k not in uniq:
            uniq[k] = len(nodes); nodes.append(k)
        return uniq[k]
    # bits of each key in DD order
    items = [(tuple((k >> order[l]) & 1 for l in range(n)), (TERM, round(float(a), digits))) for k, a in zip(keys, amps)]
    def rec(level, its):
        if not its: return None
        if level == n:
            assert len(its) == 1; return its[0][1]
        lo = [it for it in its if it[0][level] == 0]; hi = [it for it in its if it[0][level] == 1]
        return mk(level, rec(level + 1, lo), rec(level + 1, hi))
    sys.setrecursionlimit(10000)
    root = rec(0, items)
    return root, nodes

def lvl(c, nodes, n):
    return n if (isinstance(c, tuple)) else nodes[c][0]

def weights(root, nodes, n):
    """post-order: W(node)= total probability below the node (Eq. 4, with 2^e factors)."""
    W = {}
    def w(c):
        if c is None: return 0.0
        if isinstance(c, tuple): return c[1] ** 2
        if c in W: return W[c]
        L, lo, hi = nodes[c]
        t0 = 0.0 if lo is None else w(lo) * 2 ** (lvl(lo, nodes, n) - L - 1)
        t1 = 0.0 if hi is None else w(hi) * 2 ** (lvl(hi, nodes, n) - L - 1)
        W[c] = t0 + t1; return W[c]
    w(root); return W

def count_paths(root, nodes):
    memo = {}
    def f(c):
        if c is None: return 0
        if isinstance(c, tuple): return 1
        if c in memo: return memo[c]
        memo[c] = f(nodes[c][1]) + f(nodes[c][2]); return memo[c]
    return f(root)

# ---------------------------------------------------------------- Algorithm 1 (pre-order)
# gate format: ('ry', target, theta, ctrls) / ('x', target, ctrls) / ('z', ctrls) ; ctrls = tuple of (qubit, value)
def algorithm1(root, nodes, order, n):
    W = weights(root, nodes, n); A = n           # qA index
    gates = []; first = [True]
    def ctrls(last1):
        c = []
        if not first[0]: c.append((A, 1))        # qA=|no> regarded as |1>
        if last1 is not None: c.append((last1, 1))
        return tuple(c)
    def skipped(L0, L1, last1):                  # eliminated levels strictly between L0 and L1
        for l in range(L0 + 1, L1):
            gates.append(('ry', order[l], math.pi / 2, ctrls(last1), 'elim'))
    def terminal(val, last1, branches):
        if val < 0:
            gates.append(('z', ctrls(last1), 'phase'))
        gates.append(('x', A, tuple(branches), 'anc'))   # computing the ancilla (also for p_k: FIX)
        first[0] = False
    def pre(c, last1, branches):
        L, lo, hi = nodes[c]; q = order[L]
        if lo is not None and hi is not None:
            t0 = W_edge(lo, L); t1 = W_edge(hi, L); p0 = t0 / (t0 + t1)
            gates.append(('ry', q, 2 * math.acos(math.sqrt(min(1.0, max(0.0, p0)))), ctrls(last1), 'branch'))
        elif hi is not None:
            gates.append(('x', q, ctrls(last1), 'one'))
        if hi is not None:
            br = branches + [(q, 1)] if lo is not None else branches
            skipped(L, lvl(hi, nodes, n), q)
            if isinstance(hi, tuple): terminal(hi[1], q, br)
            else: pre(hi, q, br)
        if lo is not None:
            br = branches + [(q, 0)] if hi is not None else branches
            skipped(L, lvl(lo, nodes, n), last1)
            if isinstance(lo, tuple): terminal(lo[1], last1, br)
            else: pre(lo, last1, br)
    def W_edge(ch, L):
        w = ch[1] ** 2 if isinstance(ch, tuple) else W[ch]
        return w * 2 ** (lvl(ch, nodes, n) - L - 1)
    skipped(-1, lvl(root, nodes, n), None)       # levels above the root are eliminated too
    if isinstance(root, tuple): terminal(root[1], None, [])
    else: pre(root, None, [])
    return gates

# ---------------------------------------------------------------- simulation (+ optional pruning)
def _cond(ct):
    return lambda k: all(((k >> q) & 1) == v for q, v in ct)

def match_count(st, ct):
    return sum(1 for k in st if all(((k >> q) & 1) == v for q, v in ct))

def run(gates, n, prune=False, path_lits=None):
    """Simulate gate list on the sparse state (qA = bit n starts in |1>). If prune, every control set
    is reduced greedily to a subset selecting exactly the same set of basis states of the current
    support (states the gate must act on); returns (state, final gate list)."""
    A = n; st = {1 << A: 1.0}; out = []
    for g in gates:
        kind = g[0]
        if kind == 'ry': ct = g[3]
        elif kind == 'x': ct = g[2]
        else: ct = g[1]
        if prune and len(ct) > 0:
            if kind == 'ry':     # target qubit must be |0> in all affected states; exclude target from match
                pass
            target_set = set(k for k in st if all(((k >> q) & 1) == v for q, v in ct))
            if kind == 'x' and g[-1] == 'anc':
                ct = greedy_subset(st, ct, target_set)
            else:
                # try removing controls one at a time (only <=2 controls here)
                best = ct
                for r in range(len(ct)):
                    import itertools
                    for sub in itertools.combinations(ct, r):
                        if set(k for k in st if all(((k >> q) & 1) == v for q, v in sub)) == target_set:
                            best = sub; break
                    if best is not ct: break
                ct = best
        if kind == 'ry':
            st = apply_ry_cond(st, _cond(ct), g[1], g[2]); out.append(('ry', g[1], g[2], ct, g[4]))
        elif kind == 'x':
            st = apply_xor_cond(st, _cond(ct), 1 << g[1]); out.append(('x', g[1], ct, g[3]))
        else:
            c = _cond(ct); st = {k: (-v if c(k) else v) for k, v in st.items()}; out.append(('z', ct, g[2]))
    return st, out

def greedy_subset(st, lits, target_set):
    """Greedy set cover: choose literals (from the branching literals + qA) excluding every
    non-target basis state of the current support."""
    others = [k for k in st if k not in target_set]
    cand = list(lits); chosen = []
    while others:
        best = None; bestn = -1
        for l in cand:
            q, v = l; ex = sum(1 for k in others if ((k >> q) & 1) != v)
            if ex > bestn: best, bestn = l, ex
        chosen.append(best); cand.remove(best)
        q, v = best; others = [k for k in others if ((k >> q) & 1) == v]
    return tuple(chosen)

def add_qA_lit(gates, n):
    """For the pruning variant the ancilla MCX may also use qA=1 (always true on the current path)
    and every determined path literal is allowed: we only add (qA,1); branching literals already
    determine the path (Sec. II.D)."""
    out = []
    for g in gates:
        if g[0] == 'x' and g[-1] == 'anc': out.append(('x', g[1], tuple(g[2]) + ((n, 1),), 'anc'))
        else: out.append(g)
    return out

# ---------------------------------------------------------------- cost
def cost(gates, n):
    c = Cost(); t = 0; tof_unpaired = 0
    nq = n + 1; layer = [0] * nq; depth = 0
    for g in gates:
        if g[0] == 'ry':
            k = len(g[3]); c.mcry(k); qs = [g[1]] + [q for q, _ in g[3]]
        elif g[0] == 'x':
            k = len(g[2]); qs = [g[1]] + [q for q, _ in g[2]]
            if k == 2:   # unpaired Toffoli = 6 CNOT
                c.cx += 6; c.andg += 1; tof_unpaired += 1
            else:
                c.mcx(k)
        else:            # sign flip on the subspace selected by the controls: CZ (1 CNOT) / Z (0) / CCZ (6)
            k = len(g[1]); qs = [q for q, _ in g[1]]
            if k == 2: c.cx += 1
            elif k == 3: c.cx += 6; c.andg += 1; tof_unpaired += 1
            elif k > 3: c.cx += 8 * (k - 2) + 1; c.andg += k - 2; c.anc = max(c.anc, k - 2)
        if qs:
            d = max(layer[q] for q in qs) + 1
            for q in qs: layer[q] = d
            depth = max(depth, d)
    r = c.d(); r['anc'] += 1                   # + qA
    r['tcount'] = 4 * (r['toffoli'] - tof_unpaired) + 7 * tof_unpaired
    r['depth'] = depth
    return r

# ---------------------------------------------------------------- orderings
def candidate_orders(keys, amps, n):
    B = np.array([[(k >> q) & 1 for q in range(n)] for k in keys], dtype=float)
    p = (np.asarray(amps) ** 2) @ B                    # probability of bit=1
    nat = list(range(n))
    cands = {'natural': nat, 'reversed': nat[::-1],
             'p1_desc': list(np.argsort(-p, kind='stable')), 'p1_asc': list(np.argsort(p, kind='stable')),
             'balanced_first': list(np.argsort(-np.minimum(p, 1 - p), kind='stable')),
             'balanced_last': list(np.argsort(np.minimum(p, 1 - p), kind='stable'))}
    # interleaved Hubbard layout (2p alpha, 2p+1 beta): alpha block then beta block
    cands['alpha_beta'] = list(range(0, n, 2)) + list(range(1, n, 2))
    # constant bits (never/always 1) first (they cost nothing; keeps them out of branching)
    return {k: [int(x) for x in v] for k, v in cands.items()}

def paper_cost_for_order(keys, amps, n, order):
    root, nodes = build_dd(keys, amps, order)
    g = algorithm1(root, nodes, order, n)
    return cost(g, n)['cnot'], (root, nodes, g)

def best_order(keys, amps, n, max_swaps=None, sift_passes=1):  # [port 2026-11-13] max_swaps (adjacent-transposition evaluations) replaces time_budget=20.0 s; None = full pass
    res = {}; nsw = 0  # [port 2026-11-13]
    for name, o in candidate_orders(keys, amps, n).items():
        res[name] = (paper_cost_for_order(keys, amps, n, o)[0], o)
    bname = min(res, key=lambda k: res[k][0]); bc, bo = res[bname]; bo = list(bo)
    # local search: adjacent transpositions (one sifting-like pass), within the time budget
    for _ in range(sift_passes):
        improved = False
        for i in range(n - 1):
            if max_swaps is not None and nsw >= max_swaps: break  # [port 2026-11-13] deterministic cap replaces the wall-clock check
            nsw += 1  # [port 2026-11-13]
            o2 = bo[:]; o2[i], o2[i + 1] = o2[i + 1], o2[i]
            c2 = paper_cost_for_order(keys, amps, n, o2)[0]
            if c2 < bc: bc, bo, improved = c2, o2, True
        if not improved: break
    return bname + ('+swap' if bo != res[bname][1] else ''), bo, bc, res

# ---------------------------------------------------------------- one benchmark case
def run_case(keys, amps, n, simulate=True, max_swaps=None):  # [port 2026-11-13] max_swaps replaces time_budget=20.0 s
    keys = [int(k) for k in keys]; amps = np.asarray(amps, float); amps = amps / np.linalg.norm(amps)
    rows = []
    nat = list(range(n))
    bname, bo, bc, allres = best_order(keys, amps, n, max_swaps=max_swaps)  # [port 2026-11-13]
    for metodo, order, prune, oname in [('DD-Mozafari (ordem natural)', nat, False, 'natural'),
                                        ('DD-Mozafari (melhor ordem)', bo, False, bname),
                                        ('DD-Mozafari + poda de controles', bo, True, bname)]:
        root, nodes = build_dd(keys, amps, order)
        g = algorithm1(root, nodes, order, n)
        if prune: g = add_qA_lit(g, n)
        if simulate or prune:
            st, g2 = run(g, n, prune=prune)
            fid = fidelity(st, keys, amps, n)
            anc_ok = all(((k >> n) == 0) for k, v in st.items() if abs(v) > 1e-9)
        else:
            g2 = g; fid = float('nan'); anc_ok = None
        c = cost(g2, n)
        rows.append(dict(metodo=metodo, **c, fidelidade=fid, anc_ok=anc_ok, ordem=oname,
                         nodes=len(nodes), paths=count_paths(root, nodes), ngates=len(g2)))
    return rows
