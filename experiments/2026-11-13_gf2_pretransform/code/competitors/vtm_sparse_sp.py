"""Vilmart, Ty & Mang, 'Resource-Efficient Synthesis of Sparse Quantum States' (arXiv:2508.05386v3).

Implementado (construcao exata, Teorema 10 = Corolario 4 + Teorema 1):
  1. Estado W generalizado (Sec. 4.1, Prop. 3 / Cor. 4): arvore binaria completa, s-1 blocos F_p
     (F_p = CRY(theta) controle q -> alvo b (|0>), seguido de CX b -> q), Z nos pesos negativos.
  2. Permutacao parcial |e_i> -> |chi_i> (Teorema 1, Sec. 3.1): matriz M_chi (m x s, m=max(s,n)),
     X inicial se houver coluna nula, decomposicao PLUQ sobre GF(2), eliminacao de L por
     anti-diagonais (camadas paralelas de CX), eliminacao de U pelo Algoritmo 2 (UpElimComp) com
     Algoritmo 1 (AntiDiagRemoval) + CCX para aumentar o posto (s - rank(M) Toffolis).
     O circuito de preparacao e o inverso (ordem reversa) da sequencia de eliminacao.
  Variante adaptativa: cada CCX (que, no sentido de preparacao, leva o alvo a |0>) e trocada por
  H + medicao + CZ classicamente controlado (Sec. 3.1, apos Alg. 2).
Nao implementado: Teorema 9/11 (segunda construcao, preparacao densa de Gosset-Kothari-Wu em
  log2(s) qubits) -- a T-count reportada usa sintese de rotacoes por rotacao (Teorema 7/11, 1a linha).
"""
import math, sys, importlib.util
import numpy as np

import _bootstrap  # [port 2026-11-13] sys.path for atlaslib
from _bootstrap import REF_PATH  # [port 2026-11-13]
REF = REF_PATH  # [port 2026-11-13] was a hard-coded Windows path to v4685e9b3_sparse_sp_benchmark.py (not in package)
DATA = None  # [port 2026-11-13] was a Windows path to the .npz; the original driver run() below is superseded by run_vtm.py / settings.load_support


def load_ref():
    spec = importlib.util.spec_from_file_location("sparse_ref", REF)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod

# ------------------------------------------------------------------ PLUQ over GF(2)
def pluq_gf2(M, strategy="first"):
    """Return rowperm, colperm, L (m x s unit lower trapezoidal), U (s x s upper, pivots top-left), r.
    M[rowperm][:, colperm] == L @ U (mod 2)."""
    A = M.copy().astype(np.uint8); m, s = A.shape
    rp = np.arange(m); cp = np.arange(s); L = np.zeros((m, s), np.uint8); r = 0
    for k in range(s):
        sub = A[k:, k:]
        nz = np.argwhere(sub)
        if len(nz) == 0: break
        if strategy == "first":           # first column (left-to-right) with a 1, first row in it
            c = nz[np.lexsort((nz[:, 0], nz[:, 1]))[0]]
        else:                             # Markowitz: minimise (rowweight-1)*(colweight-1)
            rw = sub.sum(1).astype(np.int64); cw = sub.sum(0).astype(np.int64)
            sc = (rw[nz[:, 0]] - 1) * (cw[nz[:, 1]] - 1)
            c = nz[np.lexsort((nz[:, 1], nz[:, 0], sc))[0]]
        pi, pj = c[0] + k, c[1] + k
        A[[k, pi]] = A[[pi, k]]; L[[k, pi]] = L[[pi, k]]; rp[[k, pi]] = rp[[pi, k]]
        A[:, [k, pj]] = A[:, [pj, k]]; cp[[k, pj]] = cp[[pj, k]]
        rows = np.nonzero(A[k + 1:, k])[0] + k + 1
        L[rows, k] = 1; A[rows] ^= A[k]
        r = k + 1
    for k in range(s): L[k, k] = 1
    U = A[:s].copy()
    assert not A[s:].any()
    return rp, cp, L, U, r

# ------------------------------------------------------------------ Algorithm 1 (AntiDiagRemoval)
def antidiag_removal(i, U):
    nr, nc = U.shape
    k0 = max(0, i - nc + 1)
    ks = np.arange(k0, (i + 1) // 2)        # k < i-k
    ks = ks[(i - ks) < nc]
    if len(ks) == 0: return [], True
    act = ks[U[ks, i - ks] == 1]
    if len(act) == 0: return [], True
    if not np.all(U[i - act, i - act] == 1): return [], False
    U[act] ^= U[i - act]                    # sources (>i/2) disjoint from targets (<i/2): parallel
    return [(int(i - a), int(a)) for a in act], True   # (source row, target row)

def first_heavy(U):
    w = U.sum(1); h = np.nonzero(w >= 2)[0]
    return int(h[0]) if len(h) else U.shape[0]

# ------------------------------------------------------------------ Algorithm 2 (UpElimComp)
def up_elim_comp(U):
    """U: s x s upper triangular, pivots top-left. Returns layers (list of lists of tuples:
    ('cx',src,tgt) or ('ccx',a,b,tgt)) and column-swap list; U is turned into identity in place."""
    s = U.shape[0]; R = []; swaps = []; d = 1
    diag = np.diag(U)
    z = np.nonzero(diag == 0)[0]
    i0 = int(z[0]) if len(z) else s
    t = first_heavy(U)
    for i in range(i0, s):
        b = True
        while b and d < t + i:
            r, b = antidiag_removal(d, U)
            if b:
                if r: R.append([("cx", a, c) for a, c in r])
                d += 1
            t = first_heavy(U)
        assert t < i, "invariante violado (t >= i)"
        js = np.nonzero(U[t, i:])[0]; j = int(js[0]) + i
        if j != i:
            U[:, [i, j]] = U[:, [j, i]]; swaps.append((i, j))
        rows = [int(x) for x in np.nonzero(U[:, i])[0] if x != t]
        tp = rows[0]
        assert not U[i].any()
        U[i] ^= U[t] & U[tp]
        R.append([("ccx", t, tp, i)])
        t = first_heavy(U)
    while d < 2 * s - 1:
        r, b = antidiag_removal(d, U); assert b
        if r: R.append([("cx", a, c) for a, c in r])
        d += 1
    assert np.array_equal(U, np.eye(s, dtype=np.uint8))
    return R, swaps

# ------------------------------------------------------------------ Theorem 1 (forward: chi -> e_i)
def synth_permutation(keys, n, strategy="first", col_order=None):
    s = len(keys); m = max(s, n)
    keys = [int(k) for k in keys]
    order = list(range(s)) if col_order is None else list(col_order)
    M = np.zeros((m, s), np.uint8)
    for c, idx in enumerate(order):
        for q in range(n): M[q, c] = (keys[idx] >> q) & 1
    fwd = []                                         # forward layers on QUBIT labels
    if (~M.any(0)).any():                            # zero column -> X on a suitable row
        w1 = {int(np.nonzero(M[:, c])[0][0]) for c in range(s) if M[:, c].sum() == 1}
        q = next(x for x in range(m) if x not in w1)
        M[q] ^= 1; fwd.append([("x", q)])
    rp, cp, L, U, r = pluq_gf2(M, strategy)
    # L part: anti-diagonal elimination of L (no fill-in), applied to the permuted matrix
    W = M[rp][:, cp].copy()
    Lw = L.copy(); ms = L.shape
    for dd in range(1, m + s):
        lay = []
        for k in range(max(0, dd - m + 1), min(s - 1, (dd - 1) // 2) + 1):
            i = dd - k
            if Lw[i, k]:
                lay.append((int(k), int(i)))
        if lay:
            for k, i in lay: Lw[i] ^= Lw[k]; W[i] ^= W[k]
            fwd.append([("cx", int(rp[k]), int(rp[i])) for k, i in lay])
    assert np.array_equal(Lw[:s], np.eye(s, dtype=np.uint8)) and not Lw[s:].any()
    assert np.array_equal(W[:s], U) and not W[s:].any()
    Uw = U.copy()
    R, swaps = up_elim_comp(Uw)
    for lay in R:
        fwd.append([(g[0],) + tuple(int(rp[x]) for x in g[1:]) for g in lay])
    cpf = cp.copy()
    for a, b in swaps: cpf[[a, b]] = cpf[[b, a]]
    # final: column c of identity <-> target order[cpf[c]] sitting on qubit rp[c]
    leaf_target = [order[int(cpf[c])] for c in range(s)]
    leaf_qubit = [int(rp[c]) for c in range(s)]
    return dict(fwd=fwd, leaf_target=leaf_target, leaf_qubit=leaf_qubit, m=m, rank=r, strategy=strategy)

# ------------------------------------------------------------------ W-state (Prop. 3, Cor. 4)
def w_state_gates(leaf_qubit, amps):
    """Balanced (complete) tree. Gates: ('x',q), ('cry',c,t,theta), ('cx',c,t), ('z',q)."""
    g = []
    w = [float(a) ** 2 for a in amps]
    g.append(("x", leaf_qubit[0]))
    def rec(lo, hi):                       # leaves [lo,hi), the '1' sits on leaf_qubit[lo]
        if hi - lo == 1: return
        mid = (lo + hi + 1) // 2
        wa = sum(w[lo:mid]); wb = sum(w[mid:hi]); q = leaf_qubit[lo]; b = leaf_qubit[mid]
        th = 2 * math.acos(math.sqrt(wa / (wa + wb)))
        g.append(("cry", q, b, th)); g.append(("cx", b, q))
        rec(lo, mid); rec(mid, hi)
    rec(0, len(leaf_qubit))
    for qq, a in zip(leaf_qubit, amps):
        if a < 0: g.append(("z", qq))
    return g

def build_circuit(keys, amps, n, strategy="first", col_order=None):
    P = synth_permutation(keys, n, strategy, col_order)
    la = [amps[t] for t in P["leaf_target"]]
    Wg = w_state_gates(P["leaf_qubit"], la)
    perm = [g for lay in reversed(P["fwd"]) for g in reversed(lay)]   # inverse = reversed (involutive gates)
    return P, Wg, perm

# ------------------------------------------------------------------ metrics
def depth_of(gates):
    lvl = {}; D = 0
    for g in gates:
        qs = [x for x in g[1:] if isinstance(x, int)] if g[0] != "cry" else [g[1], g[2]]
        d = max((lvl.get(q, 0) for q in qs), default=0) + 1
        for q in qs: lvl[q] = d
        D = max(D, d)
    return D

def metrics(P, Wg, perm, n, eps=1e-10):
    s = len(P["leaf_qubit"]); m = P["m"]
    ncry = sum(g[0] == "cry" for g in Wg); ncxW = sum(g[0] == "cx" for g in Wg)
    ncx = sum(g[0] == "cx" for g in perm); nccx = sum(g[0] == "ccx" for g in perm)
    rot = 2 * ncry
    trot = math.ceil(3 * math.log2(1 / eps))
    full = Wg + perm
    dep = depth_of(full)
    base = dict(n=n, M=s, rot=rot, anc=m - n)
    uni = dict(base, cnot=2 * ncry + ncxW + ncx + 6 * nccx, toffoli=nccx,
               tcount=trot * rot + 4 * nccx, depth=dep)
    ada = dict(base, cnot=2 * ncry + ncxW + ncx + 1 * nccx, toffoli=0,
               tcount=trot * rot, depth=dep)
    info = dict(ncry=ncry, ncx_w=ncxW, ncx_perm=ncx, nccx=nccx, rank=P["rank"], trot=trot,
                cx_layers=sum(1 for lay in P["fwd"] if lay[0][0] == "cx"))
    return uni, ada, info

# ------------------------------------------------------------------ simulation (reference sparse simulator)
def simulate(ref, Wg, perm, adaptive_outcome=None, rng=None):
    st = {0: 1.0}
    def z(st, q): return {k: (-v if (k >> q) & 1 else v) for k, v in st.items()}
    for g in Wg + perm:
        if g[0] == "x": st = ref.apply_xor_cond(st, lambda k: True, 1 << g[1])
        elif g[0] == "z": st = z(st, g[1])
        elif g[0] == "cx":
            c = g[1]; st = ref.apply_xor_cond(st, lambda k, c=c: (k >> c) & 1, 1 << g[2])
        elif g[0] == "cry":
            c = g[1]; st = ref.apply_ry_cond(st, lambda k, c=c: (k >> c) & 1, g[2], g[3])
        elif g[0] == "ccx":
            a, b, t = g[1], g[2], g[3]
            if adaptive_outcome is None:
                st = ref.apply_xor_cond(st, lambda k, a=a, b=b: ((k >> a) & 1) and ((k >> b) & 1), 1 << t)
            else:
                # measurement-based uncompute: H on t, measure t (outcome o), if o==1: CZ(a,b), X(t)
                # target must equal a.b on every branch (checked), then H|x> branch amplitudes:
                o = adaptive_outcome if adaptive_outcome in (0, 1) else int(rng.integers(2))
                new = {}
                for k, v in st.items():
                    tb = (k >> t) & 1; ab = ((k >> a) & 1) & ((k >> b) & 1)
                    assert tb == ab, "alvo do Toffoli nao e a.b"
                    k0 = k & ~(1 << t)
                    amp = v / math.sqrt(2) * ((-1) ** (tb * o))    # <o|H|tb>
                    if o == 1 and ab: amp = -amp                     # classically-controlled CZ
                    new[k0] = new.get(k0, 0) + amp
                nrm = math.sqrt(sum(x * x for x in new.values()))
                st = {k: x / nrm for k, x in new.items()}
    return st

def check(ref, st, keys, amps, n):
    fid = ref.fidelity(st, keys, amps, n)
    junk = sum(v * v for k, v in st.items() if k >> n)
    return fid, junk


# ------------------------------------------------------------------ benchmark driver
SETS = [("Hubbard 16 qubits", "hub16", 16), ("Hubbard 20 qubits", "hub20", 20), ("Aleatório 20 qubits", "rand20", 20)]
MS = [16, 32, 64, 128, 256, 512, 1024]

def best_circuit(keys, A, n, n_random=6, seed=0):
    """Free choices of the paper (PLUQ pivoting, column order Q): pick min uniform-model CNOT."""
    rng = np.random.default_rng(seed)
    w = [bin(k).count("1") for k in keys]
    orders = {"amp": None, "sorted": list(np.argsort(keys)), "weight": list(np.lexsort((keys, w)))}
    for r in range(n_random): orders[f"rand{r}"] = list(rng.permutation(len(keys)))
    best = None
    for strat in ("first", "markowitz"):
        for on, o in orders.items():
            P, Wg, perm = build_circuit(keys, A, n, strat, o)
            u, a, inf = metrics(P, Wg, perm, n)
            if best is None or (u["cnot"], u["depth"]) < (best[0]["cnot"], best[0]["depth"]):
                best = (u, a, inf, P, Wg, perm, f"{strat}/{on}")
    return best

def run(out_csv="vilmart_ty_mang_benchmark.csv"):
    import pandas as pd
    ref = load_ref(); D = np.load(DATA); rows = []; rng = np.random.default_rng(123)
    for lab, tag, n in SETS:
        for Mx in MS:
            k = D[tag + "_keys"][:Mx]; a = D[tag + "_amps"][:Mx].astype(float); a = a / np.linalg.norm(a)
            keys = [int(x) for x in k]
            u, ad, inf, P, Wg, perm, choice = best_circuit(keys, a, n)
            f_u, j_u = check(ref, simulate(ref, Wg, perm), keys, a, n)
            fa = []
            for o in (0, 1, "r"):
                f, j = check(ref, simulate(ref, Wg, perm, adaptive_outcome=o, rng=rng), keys, a, n); fa.append((f, j))
            f_a = min(f for f, _ in fa); j_a = max(j for _, j in fa)
            common = (f"Thm10=Cor4+Thm1; escolha livre={choice}; rank(M)={inf['rank']}; nativos: CRY={inf['ncry']}, "
                      f"CX(W)={inf['ncx_w']}, CX(perm)={inf['ncx_perm']}, CCX={inf['nccx']}=s-rank; "
                      f"camadas CX paralelas={inf['cx_layers']}; m=max(s,n)={P['m']}; depth=profundidade logica "
                      f"(X,Z,CX,CRY,CCX = 1 passo); tcount: {inf['trot']} T/rotacao (Ross-Selinger ~3log2(1/eps), eps=1e-10)")
            rows.append(dict(conjunto=lab, n=n, M=Mx, metodo="Vilmart-Ty-Mang (unitario)", cnot=u["cnot"],
                             toffoli=u["toffoli"], rot=u["rot"], anc=u["anc"], tcount=u["tcount"], depth=u["depth"],
                             fidelidade=f_u, notes=common + f"; CCX=6 CNOT e 4 T (alvo termina em |0>, [27]); "
                             f"7T/CCX daria tcount={u['tcount']+3*inf['nccx']}; lixo ancillas={j_u:.1e}"))
            rows.append(dict(conjunto=lab, n=n, M=Mx, metodo="Vilmart-Ty-Mang (Toffoli adaptativo)", cnot=ad["cnot"],
                             toffoli=0, rot=ad["rot"], anc=ad["anc"], tcount=ad["tcount"], depth=ad["depth"],
                             fidelidade=f_a, notes=common + f"; cada CCX -> H+medicao+CZ classicamente controlado "
                             f"(contado 1 CNOT, pior caso; 0 T); simulado com resultados 0,1 e aleatorio (min fid); "
                             f"lixo ancillas={j_a:.1e}"))
            print(lab, Mx, choice, u["cnot"], ad["cnot"], u["toffoli"], u["depth"], f"{f_u:.12f} {f_a:.12f}", flush=True)
    df = pd.DataFrame(rows); df.to_csv(out_csv, index=False); return df

if __name__ == "__main__":
    run()
