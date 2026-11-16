
"""Gonzales et al., 'Efficient Sparse State Preparation via Quantum Walks' (arXiv:2405.20273v3).
Implementação: passeios de aresta única (CRy, estados reais), redução de controlos (Prop. 2, MHS gulosa
mínima-por-poda), propagação de CX para trás (Sec. IV), conversão (Alg. 1), ordens MHS Nonlinear (Alg. 2),
MHS Linear e Greedy Insertion (Alg. 3) com 'Greedy(MHS) Combined'. Custo: modelo uniforme (classe Cost)."""
import math, sys, importlib.util, numpy as np
import _bootstrap  # [port 2026-11-13] sys.path for atlaslib
from _bootstrap import REF_PATH  # [port 2026-11-13] v4051b8ac (not in package) -> report version of sparse_sp_benchmark.py
REF = REF_PATH  # [port 2026-11-13] was a hard-coded Windows path to v4051b8ac_sparse_sp_benchmark.py
spec =importlib.util.spec_from_file_location("ref", REF); ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)
Cost, apply_xor_cond, apply_ry_cond, fidelity = ref.Cost, ref.apply_xor_cond, ref.apply_ry_cond, ref.fidelity

def bits(P, n):
    return np.array([[(int(p) >> q) & 1 for q in range(n)] for p in P], dtype=np.uint8)

def mhs(D, forbid=None):
    """Greedy minimum hitting set over rows of bool matrix D (each row = set of differing bits), then prune
    to a minimal hitting set. forbid: column excluded. Returns list of columns (None if impossible)."""
    if D.shape[0] == 0: return []
    D = D.astype(bool)
    if forbid is not None: D = D.copy(); D[:, forbid] = False
    if not D.any(1).all(): return None
    unc = np.ones(D.shape[0], bool); H = []
    while unc.any():
        b = int(D[unc].sum(0).argmax()); H.append(b); unc &= ~D[:, b]
    for b in list(reversed(H)):          # prune redundant bits
        rest = [c for c in H if c != b]
        if rest and D[:, rest].any(1).all(): H = rest
    return H

def apply_cx_frame(B, ctrl, tgts):
    for j in tgts: B[:, j] ^= B[:, ctrl]

def step_controls(B, alive, i1, i2, t):
    """Controls for the CRy on target t acting on pair (i1,i2) at Hamming distance 1 (after CX)."""
    others = [k for k in alive if k != i1 and k != i2]
    D = B[others] ^ B[i1]
    return mhs(D, forbid=t)

def convert(P, n, walks):
    """Alg. 1 (merging direction). walks: list in merge order of (i_src_stays, i_removed, target or None).
    Returns ops list (merge-direction) and root index, and Cost."""
    B = bits(P, n); alive = list(range(len(P))); ops = []; c = Cost()
    for (i1, i2, t) in walks:
        diff = np.nonzero(B[i1] ^ B[i2])[0].tolist()
        if t is None:      # choose target giving fewest controls (paper Sec. IV)
            best = None
            for tt in diff:
                Bt = B.copy(); apply_cx_frame(Bt, tt, [j for j in diff if j != tt])
                H = step_controls(Bt, alive, i1, i2, tt)
                if best is None or len(H) < len(best[1]): best = (tt, H)
            t = best[0]
        assert t in diff
        oth = [j for j in diff if j != t]
        for j in oth: ops.append(("cx", t, j)); c.mcx(1)
        apply_cx_frame(B, t, oth)
        H = step_controls(B, alive, i1, i2, t)
        pol = [(q, int(B[i1, q])) for q in H]
        ops.append(("ry", t, pol, i1, i2, int(B[i1, t]))); c.mcry(len(H))
        alive.remove(i2)
    root = alive[0]
    return ops, root, B[root].copy(), c

def cost_only(P, n, walks):
    return convert(P, n, walks)[3].cx

def forward_simulate(P, A, n, ops, root, rootbits, walks):
    """Prep circuit = inverse of merge circuit: X on root image, then reversed ops (CX self-inverse,
    CRy angles computed from subtree weights so that the target real amplitudes (with signs) are reached)."""
    m = len(P); A = np.asarray(A, float)
    # subtree weights in the merge tree
    W = A**2; merged_into = {}; first_merge_into = {}
    Wsub = W.copy(); has_children = np.zeros(m, bool)
    for (i1, i2, t) in walks:
        Wsub[i1] += Wsub[i2]; has_children[i1] = True
    # forward order = reversed merge order; Wcur tracks weight still held at source
    Wcur = Wsub.copy()  # weight at node i when it is first created = Wsub[i]
    # last forward split from i1 == first merge into i1
    first = {}
    for s, (i1, i2, t) in enumerate(walks):
        if i1 not in first: first[i1] = s
    st = {int(sum(int(b) << q for q, b in enumerate(rootbits))): 1.0}
    gates = 0
    ry_ops = [o for o in ops if o[0] == "ry"]
    assert len(ry_ops) == len(walks)
    k = len(walks)
    for o in reversed(ops):
        if o[0] == "cx":
            _, ctl, tg = o; st = apply_xor_cond(st, lambda x, ctl=ctl: (x >> ctl) & 1, 1 << tg)
        else:
            k -= 1; _, t, pol, i1, i2, bt1 = o
            s_idx = k
            Wc = Wsub[i2]; Wrem = Wcur[i1] - Wc; Wcur[i1] = Wrem
            yc = math.sqrt(max(Wc, 0)) * (np.sign(A[i2]) if not has_children[i2] else 1.0)
            yp = math.sqrt(max(Wrem, 0)) * (np.sign(A[i1]) if first[i1] == s_idx else 1.0)
            cond = lambda x, pol=pol: all(((x >> q) & 1) == v for q, v in pol)
            # current amplitude at physical image of i1
            pkey = None
            for key in st:
                if cond(key) and ((key >> t) & 1) == bt1: pkey = key; break
            x = st[pkey]
            cth, sth = yp / x, yc / x
            if bt1 == 0: half = math.atan2(sth, cth)
            else: half = math.atan2(-sth, cth)
            st = apply_ry_cond(st, cond, t, 2 * half)
    return st

# ---------- walk orders ----------
def _all_mhs(B, alive):
    """MHS of each alive element against the rest (current frame). returns dict i->list."""
    Ba = B[alive]; out = {}
    for a, i in enumerate(alive):
        D = np.delete(Ba ^ Ba[a], a, axis=0)
        out[i] = mhs(D)
    return out

def mhs_order(P, n, linear=False, retarget=False):
    """Alg. 2 (MHS Nonlinear) / MHS Linear. Returns walks in merge order [(z1, z2_removed, t)]."""
    B = bits(P, n); alive = list(range(len(P))); walks = []; prev_z1 = None
    while len(alive) > 1:
        Ba = B[alive]; pos = {i: a for a, i in enumerate(alive)}
        allm = _all_mhs(B, alive)
        colsum = Ba.sum(0).astype(int); L = len(alive)
        hd = {i: int((Ba ^ Ba[pos[i]]).sum()) for i in alive}
        best = None
        cands = alive if not (linear and prev_z1 is not None) else [i for i in alive if i != prev_z1]
        for i in cands:
            H1 = allm[i]; row = Ba[pos[i]].astype(int)
            freq = {b: (L - colsum[b]) if row[b] else colsum[b] for b in H1}   # #states differing at b
            t = min(H1, key=lambda b: (freq[b], b))
            Dh = (Ba[:, H1] ^ Ba[pos[i], H1])           # differences restricted to H1
            only_t = (Dh.sum(1) == 1) & (Ba[:, t] != Ba[pos[i], t])
            k2 = [alive[a] for a in np.nonzero(only_t)[0]]
            if linear and prev_z1 is not None:
                if prev_z1 not in k2: continue
                k2 = [prev_z1]
            if not k2: continue
            z2 = min(k2, key=lambda j: (len(allm[j]), int((Ba[pos[j]] ^ Ba[pos[i]]).sum()), j))
            key = (len(H1) + len(allm[z2]), -hd[i], i)
            if best is None or key < best[0]: best = (key, i, z2, t)
        if best is None:   # linear fallback: nearest partner of prev_z1, target chosen by converter rule
            z2 = prev_z1
            i = min([j for j in alive if j != z2], key=lambda j: (int((Ba[pos[j]] ^ Ba[pos[z2]]).sum()), len(allm[j]), j))
            t = int(np.nonzero(B[i] ^ B[z2])[0][0]); best = (None, i, z2, t)
        _, z1, z2, t = best
        diff = np.nonzero(B[z1] ^ B[z2])[0].tolist()
        if retarget:   # free choice: pick target in diff with fewest actual controls
            bt = None
            for tt in diff:
                Bt = B.copy(); apply_cx_frame(Bt, tt, [j for j in diff if j != tt])
                h = len(step_controls(Bt, alive, z1, z2, tt))
                if bt is None or h < bt[0]: bt = (h, tt)
            t = bt[1]
        apply_cx_frame(B, t, [j for j in diff if j != t])
        walks.append((z1, z2, t)); alive.remove(z2); prev_z1 = z1
    return walks

def linear_path_from_walks(walks, m):
    """Forward node order of a linear path given its merge walks (z1 stays, z2 removed, chain)."""
    order = [walks[-1][0]] + [w[1] for w in reversed(walks)]
    return order

def path_walks(path):
    # forward walk path[0]->path[1]->...; merges in reverse: remove path[-1] into path[-2], ...
    return [(path[k - 1], path[k], None) for k in range(len(path) - 1, 0, -1)]

def greedy_insertion(P, n, init_order):
    """Alg. 3: insert basis states one by one at the position minimising the CX count of the linear path."""
    path = []
    for z in init_order:
        bestc, bestp = None, None
        for idx in range(len(path) + 1):
            tp = path[:idx] + [z] + path[idx:]
            cc = cost_only(P, n, path_walks(tp)) if len(tp) > 1 else 0
            if bestc is None or cc < bestc: bestc, bestp = cc, tp
        path = bestp
    return path_walks(path)

def run(P, A, n, walks, simulate=True):
    ops, root, rb, c = convert(P, n, walks)
    fid = None
    if simulate:
        st = forward_simulate(P, A, n, ops, root, rb, walks)
        fid = fidelity(st, P, A, n)
    return c.d(), fid, ops


# ================= transformação afim (CNOT global) gulosa =================
def cx_support(S, c, t):
    return [x ^ (((x >> c) & 1) << t) for x in S]

def qw_cost(S, n):
    """Custo exato da variante usada (MHS Nonlinear, alvo re-escolhido) e as arestas do passeio."""
    w = mhs_order(S, n, retarget=True)
    ops, root, rb, c = convert(S, n, w)
    return c.cx, w, c

def sens_matrix(S, n, walks, mode):
    if mode == "suporte": V = S
    else: V = [S[a] ^ S[b] for (a, b, _) in walks]     # vetores de diferença das arestas da árvore
    return bits(V, n).astype(np.int64)

def greedy_affine(S, n, k=8, cap=None, mode="arestas"):  # [port 2026-11-13] cap = max. exact evaluations (was 120.0 s wall clock); None = no cap
    import time
    t0 = time.time()
    Sp = list(S); T = []
    best, walks, _ = qw_cost(Sp, n); base = best; hit = False; nev = 1
    t0 = time.time()   # o limite de tempo conta só a pesquisa (após a avaliação base)
    while True:
        Bm = sens_matrix(Sp, n, walks, mode); N = Bm.T @ Bm
        D = N.diagonal()[:, None] - 2 * N
        np.fill_diagonal(D, 10**9)
        idx = np.argsort(D, axis=None, kind="stable")[:k]
        acc = False
        for f in idx:
            c, t = divmod(int(f), n)
            if D[c, t] >= 10**9: continue
            if cap is not None and nev >= cap: hit = True; break  # [port 2026-11-13] deterministic evaluation cap replaces wall-clock cap
            S2 = cx_support(Sp, c, t)
            c2, w2, _ = qw_cost(S2, n); nev += 1
            if c2 + len(T) + 1 < best + len(T):
                Sp, T, best, walks, acc = S2, T + [(c, t)], c2, w2, True
                break
        if hit or not acc: break
    return dict(Sp=Sp, T=T, walks=walks, base=base, best_qw=best, total=best + len(T), hit=hit, nev=nev, secs=time.time() - t0)

def verify_affine(P, A, n, Sp, T, w=None):
    if w is None: w = mhs_order(Sp, n, retarget=True)
    ops, root, rb, c = convert(Sp, n, w)
    st = forward_simulate(Sp, A, n, ops, root, rb, w)
    for (cc, tt) in reversed(T):
        st = apply_xor_cond(st, lambda x, cc=cc: (x >> cc) & 1, 1 << tt)
    return fidelity(st, P, A, n), c


# ---------- versão rápida e EXATA de _all_mhs (mesma MHS gulosa + poda, por refinamento de grupos) ----------
def _proj_counts(X, masks, vals):
    """for each (mask,val) pair return how many rows of X have X&mask==val (vectorised per distinct mask)."""
    out = np.empty(len(masks), np.int64)
    um, inv = np.unique(masks, return_inverse=True)
    for g, m in enumerate(um):
        sel = np.nonzero(inv == g)[0]
        pr = X & m
        srt = np.sort(pr)
        lo = np.searchsorted(srt, vals[sel], "left"); hi = np.searchsorted(srt, vals[sel], "right")
        out[sel] = hi - lo
    return out

def _all_mhs_fast(B, alive):
    Ba = B[alive].astype(np.int64); L, n = Ba.shape
    if L == 1: return {alive[0]: []}
    pw = (np.uint64(1) << np.arange(n, dtype=np.uint64))
    X = (Ba.astype(np.uint64) * pw).sum(1).astype(np.uint64)
    H = [[] for _ in range(L)]
    mask = np.zeros(L, np.uint64); act = np.ones(L, bool)
    while act.any():
        idx = np.nonzero(act)[0]
        vals = X[idx] & mask[idx]
        um, inv = np.unique(mask[idx], return_inverse=True)
        cs = np.empty((len(idx), n), np.int64); size = np.empty(len(idx), np.int64)
        for g, m in enumerate(um):
            sel = idx[inv == g]
            pr = X & m
            order = np.argsort(pr, kind="stable"); srt = pr[order]
            keys, start = np.unique(srt, return_index=True)
            csum = np.add.reduceat(Ba[order], start, axis=0)
            cnt = np.diff(np.append(start, L))
            pos = np.searchsorted(keys, X[sel] & m)
            loc = np.nonzero(inv == g)[0]
            cs[loc] = csum[pos]; size[loc] = cnt[pos]
        done = size <= 1
        for a in idx[done]: act[a] = False
        w = ~done; ii = idx[w]
        if len(ii) == 0: break
        bi = Ba[ii]; cnts = np.where(bi == 1, size[w][:, None] - cs[w], cs[w])
        bsel = cnts.argmax(1)
        for a, b in zip(ii, bsel):
            H[a].append(int(b))
        mask[ii] |= (np.uint64(1) << bsel.astype(np.uint64))
    # prune (same order as mhs(): reversed original H, with current H)
    Hc = [list(h) for h in H]; maxl = max(len(h) for h in H)
    for p in range(maxl - 1, -1, -1):
        idx = [a for a in range(L) if len(H[a]) > p and len(Hc[a]) > 1]
        if not idx: continue
        idx = np.array(idx)
        rm = np.array([sum(1 << c for c in Hc[a] if c != H[a][p]) for a in idx], dtype=np.uint64)
        cnt = _proj_counts(X, rm, X[idx] & rm)
        for a, c in zip(idx, cnt):
            if c == 1: Hc[a] = [c2 for c2 in Hc[a] if c2 != H[a][p]]
    return {alive[a]: Hc[a] for a in range(L)}


# ================= v2: pesquisa afim genérica para qualquer variante =================
def cost_variant(S, n, var):
    """Custo exato (cnot, walks) da variante: 'NL2' = MHS Nonlinear, mínimo sobre os dois alvos;
    'GC' = Greedy(MHS) Combined (Alg. 3 com ordem inicial MHS Linear vs MHS Linear)."""
    if var == "NL2":
        best = None
        for rt in (False, True):
            w = mhs_order(S, n, retarget=rt); c = convert(S, n, w)[3].cx
            if best is None or c < best[0]: best = (c, w, "alvo re-escolhido" if rt else "alvo do Alg.2")
        return best
    wl = mhs_order(S, n, linear=True); cl = convert(S, n, wl)[3].cx
    wg = greedy_insertion(S, n, linear_path_from_walks(wl, len(S))); cg = convert(S, n, wg)[3].cx
    return (cg, wg, "Greedy insertion") if cg <= cl else (cl, wl, "MHS Linear")

def greedy_affine_v(S, n, var, k=8, cap=None, mode="arestas"):  # [port 2026-11-13] cap = max. exact evaluations (was 300.0 s wall clock); None = no cap
    import time
    Sp = list(S); T = []
    best, walks, sub = cost_variant(Sp, n, var); base = best; nev = 1; hit = False
    t0 = time.time()
    while True:
        Bm = sens_matrix(Sp, n, walks, mode); N = Bm.T @ Bm
        D = N.diagonal()[:, None] - 2 * N; np.fill_diagonal(D, 10**9)
        idx = np.argsort(D, axis=None, kind="stable")[:k]; acc = False
        for f in idx:
            c, t = divmod(int(f), n)
            if cap is not None and nev >= cap: hit = True; break  # [port 2026-11-13] deterministic evaluation cap replaces wall-clock cap
            S2 = cx_support(Sp, c, t)
            c2, w2, s2 = cost_variant(S2, n, var); nev += 1
            if c2 + len(T) + 1 < best + len(T):
                Sp, T, best, walks, sub, acc = S2, T + [(c, t)], c2, w2, s2, True; break
        if hit or not acc: break
    return dict(Sp=Sp, T=T, walks=walks, sub=sub, base=base, best_qw=best, total=best + len(T), hit=hit, nev=nev, secs=time.time() - t0)
