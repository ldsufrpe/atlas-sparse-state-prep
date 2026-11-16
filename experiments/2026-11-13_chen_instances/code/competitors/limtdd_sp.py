"""Preparacao de estados via LimTDD (arXiv:2507.17170 / 2507.14496), restrita a LIMs de Pauli X/Z
(amplitudes reais).  Tres variantes: sem ancila, 1 ancila, multi-ancila (uma ancila por no de ramificacao).
Usa o simulador esparso e a classe Cost do codigo de referencia (sparse_sp_benchmark.py), sem alteracoes.
"""
import math, sys, time, importlib.util, numpy as np

# [port 2026-11-13] Windows path to v4051b8ac_sparse_sp_benchmark.py (not in the package) replaced by
# the report version code/atlaslib/sparse_sp_benchmark.py (same path as _bootstrap.REF_PATH).
import os
REF = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "atlaslib", "sparse_sp_benchmark.py"))
_spec = importlib.util.spec_from_file_location("ref", REF); ref = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(ref)
Cost, apply_xor_cond, apply_ry_cond, fidelity = ref.Cost, ref.apply_xor_cond, ref.apply_ry_cond, ref.fidelity
pc = lambda x: bin(x).count('1')
RT = 10  # casas decimais para o hash canonico

# ---------------------------------------------------------------- forma canonica LimTDD (LIM = s * X^a Z^c)
def canon(vec):
    """vec: dict chave_local->amp (nao vazio). Devolve (tupla_canonica, a, c, escalar) com
    vec = escalar * X^a Z^c |canon>, |canon> normalizado, chave 0 no suporte com amplitude > 0.
    a escolhido entre os elementos de |amp| maximo (invariante a Paulis); empates -> menor tupla."""
    nrm = math.sqrt(sum(v * v for v in vec.values()))
    mx = max(abs(v) for v in vec.values())
    best = None
    for a in [k for k, v in vec.items() if abs(v) >= mx * (1 - 1e-9)]:
        t = {k ^ a: v for k, v in vec.items()}
        basis = []  # (pivot, vec, rhs)
        for k in sorted(t):
            if k == 0: continue
            r, b = k, (1 if t[k] < 0 else 0)
            for (p, bv, br) in basis:
                if (r >> p) & 1: r ^= bv; b ^= br
            if r: basis.append((r.bit_length() - 1, r, b))
        c = 0
        for (p, bv, br) in reversed(basis):
            if (pc(c & bv) & 1) != br: c ^= 1 << p
        u = {k: (-v if pc(c & k) & 1 else v) for k, v in t.items()}
        s = 1.0 if u[0] > 0 else -1.0
        tup = tuple(sorted((k, round(s * v / nrm, RT)) for k, v in u.items()))
        if best is None or tup < best[0]: best = (tup, a, c, s * nrm)
    return best

class DD:
    """LimTDD: no = (k, filhos) ; filho = (id_filho, a, c, w) com ramo_b = w * X^a Z^c |filho>."""
    def __init__(self, keys, amps, n, order):
        self.n, self.order = n, order            # order[j] = qubit associado ao bit local j; topo = bit n-1
        pos = {q: j for j, q in enumerate(order)}
        vec = {}
        for k, v in zip(keys, amps):
            loc = 0
            for q in range(n):
                if (k >> q) & 1: loc |= 1 << pos[q]
            vec[loc] = float(v)
        self.nodes = []; self.memo = {}
        self.root = self.build(vec, n)

    def build(self, vec, k):
        if k == 0:
            return (-1, 0, 0, vec[0])
        tup, a, c, sc = canon(vec)
        key = (k, tup)
        if key not in self.memo:
            cv = dict(tup); top = 1 << (k - 1); br = []
            for b in (0, 1):
                sub = {kk & (top - 1): v for kk, v in cv.items() if ((kk >> (k - 1)) & 1) == b}
                br.append(self.build(sub, k - 1) if sub else None)
            self.memo[key] = len(self.nodes); self.nodes.append((k, br))
        return (self.memo[key], a, c, sc)

# ---------------------------------------------------------------- circuito abstrato (Alg. recursivo, controles = literais do caminho)
def gen_abstract(dd):
    """Lista de portas ('ry'|'x'|'z', ctx(tupla de (qubit,val)), extra(None|(qubit,1)), alvo, theta)."""
    G = []; order = dd.order
    def pauli(a, c, kbits, ctx, extra):
        for j in range(kbits):
            if (c >> j) & 1: G.append(('z', ctx, extra, order[j], 0.0))
        for j in range(kbits):
            if (a >> j) & 1: G.append(('x', ctx, extra, order[j], 0.0))
    def U(nid, ctx):
        k, (e0, e1) = dd.nodes[nid]; q = order[k - 1]; low = k - 1
        if e1 is None or (e0 is not None and e0[0] == e1[0]):
            c0 = e0[0]; w0 = e0[3]
            if e1 is None:
                th = 2 * math.atan2(0.0, w0)
            else:
                da, dc = e0[1] ^ e1[1], e0[2] ^ e1[2]
                w1 = e1[3] * (-1 if pc(e0[2] & da) & 1 else 1)
                th = 2 * math.atan2(w1, w0)
            if abs(th) > 1e-12: G.append(('ry', ctx, None, q, th))
            if c0 >= 0: U(c0, ctx)
            if e1 is not None: pauli(da, dc, low, ctx, (q, 1))
            pauli(e0[1], e0[2], low, ctx, None)
        else:
            th = 2 * math.atan2(e1[3], e0[3])
            if abs(th) > 1e-12: G.append(('ry', ctx, None, q, th))
            for b, e in ((0, e0), (1, e1)):
                cb = ctx + ((q, b),)
                if e[0] >= 0: U(e[0], cb)
                pauli(e[1], e[2], low, cb, None)
    rid, a, c, s = dd.root
    U(rid, ())
    pauli(a, c, dd.n, (), None)
    return G

# ---------------------------------------------------------------- compilacao por variante + custo uniforme
def compile_variant(G, n, variant):
    """Devolve (portas_explicitas, Cost, anc).  Porta explicita: (tipo, [(qubit,val)...], alvo, theta)."""
    C = Cost(); out = []; anc_used = 0; cache = {'S': None}; stack = []
    def flush_fan(grp):
        if not grp: return
        ctrls, gs = grp[0], grp[1]
        k = len(ctrls); C.mcx(k, fan=len(gs))
        for g in gs: out.append((g[0], list(ctrls), g[1], 0.0))
    def and_into(lits, tgt):  # computa/descomputa AND(lits) num alvo limpo (cadeia de Toffolis de fase relativa)
        out.append(('x', list(lits), tgt, 0.0))
    if variant == 'sem_ancila':
        for (t, ctx, ex, q, th) in G:
            ctr = list(ctx) + ([ex] if ex else [])
            if t == 'ry': C.mcry(len(ctr)); out.append(('ry', ctr, q, th))
            else: C.mcx(len(ctr)); out.append((t, ctr, q, 0.0))
        return out, C, C.anc
    A0 = n  # indice da primeira ancila
    pending = None
    def emit_pauli(t, ctrls, q):
        nonlocal pending
        key = tuple(ctrls)
        if pending and pending[0] == key: pending[1].append((t, q))
        else:
            flush_fan(pending); pending = [key, [(t, q)]]
    def flush():
        nonlocal pending
        flush_fan(pending); pending = None
    if variant == 'uma_ancila':
        anc = A0; S = None; extra_anc = 0
        for (t, ctx, ex, q, th) in G:
            if S is not None and S != ctx:
                # descomputa antes de qualquer porta de outro contexto (ela pode alterar literais de S)
                flush(); C.cx += 4 * (len(S) - 1); and_into(S, anc); S = None
            if len(ctx) >= 2:
                if S != ctx:
                    flush()
                    C.cx += 4 * (len(ctx) - 1); C.andg += len(ctx) - 1; and_into(ctx, anc)
                    extra_anc = max(extra_anc, len(ctx) - 2); S = ctx
                base = [(anc, 1)]
            else:
                base = list(ctx)
            ctr = base + ([ex] if ex else [])
            if t == 'ry':
                flush(); C.mcry(len(ctr)); out.append(('ry', ctr, q, th))
            else: emit_pauli(t, ctr, q)
        flush()
        if S is not None: C.cx += 4 * (len(S) - 1); and_into(S, anc)
        used = 1 if C.andg else 0
        return out, C, max(used + extra_anc, C.anc + used)
    if variant == 'multi_ancila':
        # ancila j guarda AND(ctx[:j+2]); literal unico nao precisa de ancila
        st = []  # literais empilhados
        def anc_of(depth): return A0 + depth - 2       # depth = len(ctx) >= 2
        maxd = 0
        for (t, ctx, ex, q, th) in G:
            # pop
            while len(st) > len(ctx) or (st and tuple(st) != ctx[:len(st)]):
                flush(); d = len(st)
                if d >= 2:
                    C.cx += 4; out.append(('x', [(anc_of(d - 1) if d > 2 else st[0][0], 1 if d > 2 else st[0][1]), st[-1]], anc_of(d), 0.0))
                st.pop()
            while len(st) < len(ctx):
                flush(); st.append(ctx[len(st)]); d = len(st)
                if d >= 2:
                    C.cx += 4; C.andg += 1
                    out.append(('x', [(anc_of(d - 1) if d > 2 else st[0][0], 1 if d > 2 else st[0][1]), st[-1]], anc_of(d), 0.0))
                    maxd = max(maxd, d - 1)
            base = [(anc_of(len(ctx)), 1)] if len(ctx) >= 2 else list(ctx)
            ctr = base + ([ex] if ex else [])
            if t == 'ry':
                flush(); C.mcry(len(ctr)); out.append(('ry', ctr, q, th))
            else: emit_pauli(t, ctr, q)
        flush()
        while st:
            d = len(st)
            if d >= 2:
                C.cx += 4; out.append(('x', [(anc_of(d - 1) if d > 2 else st[0][0], 1 if d > 2 else st[0][1]), st[-1]], anc_of(d), 0.0))
            st.pop()
        return out, C, maxd + C.anc
    raise ValueError(variant)

# ---------------------------------------------------------------- simulacao e profundidade
def simulate(gates):
    st = {0: 1.0}
    for (t, ctr, q, th) in gates:
        cm = 0; cv = 0
        for (cq, v) in ctr: cm |= 1 << cq; cv |= (v << cq)
        cond = (lambda k, cm=cm, cv=cv: (k & cm) == cv)
        if t == 'ry': st = apply_ry_cond(st, cond, q, th)
        elif t == 'x': st = apply_xor_cond(st, cond, 1 << q)
        else:
            b = 1 << q
            st = {k: (-v if (cond(k) and (k & b)) else v) for k, v in st.items()}
    return st

def depth(gates):
    lvl = {}; D = 0
    for (t, ctr, q, th) in gates:
        qs = [q] + [c for c, _ in ctr]
        d = 1 + max(lvl.get(x, 0) for x in qs)
        for x in qs: lvl[x] = d
        D = max(D, d)
    return D

def run(keys, amps, n, variant, orders, simulate_it=True):
    best = None
    for name, od in orders:
        dd = DD(keys, amps, n, od); G = gen_abstract(dd)
        gates, C, anc = compile_variant(G, n, variant)
        if best is None or C.cx < best[1].cx: best = (name, C, anc, gates, len(dd.nodes))
    name, C, anc, gates, nn = best
    fid = float('nan')
    if simulate_it:
        fid = fidelity(simulate(gates), keys, amps, n)
    return dict(cnot=C.cx, toffoli=C.andg, rot=C.rot, anc=anc, tcount=4 * C.andg, depth=depth(gates),
                fidelidade=fid, ordem=name, nos=nn)

def orders_for(keys, n):
    B = np.array([[(int(k) >> q) & 1 for q in range(n)] for k in keys])
    p = B.mean(0); ent = -(p * np.log2(p + 1e-15) + (1 - p) * np.log2(1 - p + 1e-15))
    nat = list(range(n))
    # topo = order[-1]: 'ent_topo_baixa' processa primeiro os qubits de menor entropia (quase constantes)
    asc = list(np.argsort(-ent, kind='stable')); desc = list(np.argsort(ent, kind='stable'))
    return [('natural', nat), ('reversa', nat[::-1]), ('entropia_baixa_no_topo', [int(x) for x in asc]),
            ('entropia_alta_no_topo', [int(x) for x in desc])]


# ================================================================ transformacao afim gulosa (CNOT globais) + LimTDD multi-ancila
def apply_cnot_set(S, c, t):
    return [x ^ (((x >> c) & 1) << t) for x in S]

def lim_cost(S, amps, n, variant='multi_ancila'):
    r = run(S, amps, n, variant, orders_for(S, n), simulate_it=False)
    return r['cnot'], r

# [port 2026-11-13] wall-clock budget cap=120.0 s replaced by a deterministic cap on the number of exact
# cost evaluations (max_evals=200). The report's 40 runs used at most 65 evaluations and never hit the
# time limit (limtdd_afim_benchmark.csv), so the cap does not bind on them. `secs` is informative only.
def greedy_affine(S, amps, n, k=8, max_evals=200, variant='multi_ancila'):
    """Busca gulosa: B = suporte S' (linhas), N = B^T B, Delta[c,t] = N[c,c] - 2N[c,t];
    avalia o custo exato nos k Delta mais negativos; aceita o primeiro que baixa o total."""
    t0 = time.time(); Tseq = []; Sc = list(S)
    base, _ = lim_cost(Sc, amps, n, variant); best = base; hit = False; evals = 0
    while True:
        Bm = np.array([[(x >> q) & 1 for q in range(n)] for x in Sc], dtype=np.int64)
        N = Bm.T @ Bm
        D = np.diag(N)[:, None] - 2 * N
        np.fill_diagonal(D, 1 << 40)
        idx = np.argsort(D, axis=None, kind='stable')[:k]
        improved = False
        for f in idx:
            c, tq = divmod(int(f), n)
            if D[c, tq] >= 0: break
            if evals >= max_evals: hit = True; break   # [port 2026-11-13] deterministic cap
            S2 = apply_cnot_set(Sc, c, tq); cst, _ = lim_cost(S2, amps, n, variant); evals += 1
            if cst + len(Tseq) + 1 < best:
                best = cst + len(Tseq) + 1; Tseq.append((c, tq)); Sc = S2; improved = True; break
        if hit or not improved: break
    return dict(T=Tseq, Sp=Sc, base=base, best=best, hit=hit, evals=evals, secs=time.time() - t0)

def affine_circuit(Sp, amps, n, Tseq, variant='multi_ancila'):
    best = None
    for name, od in orders_for(Sp, n):
        dd = DD(Sp, amps, n, od); gates, C, anc = compile_variant(gen_abstract(dd), n, variant)
        if best is None or C.cx < best[1].cx: best = (name, C, anc, gates)
    name, C, anc, gates = best
    gates = list(gates) + [('x', [(c, 1)], tq, 0.0) for (c, tq) in reversed(Tseq)]
    return gates, C, anc, name
