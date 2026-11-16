"""Luo, Li & Li, 'Space-time tradeoff for sparse quantum state preparation' (arXiv:2506.16964).
Construção explícita (Teorema 1/9): preparação densa em ceil(log d) qubits -> Fase 1 (Lema 6 = Algoritmo 1,
com Lema 7 e Lema 8 por lote S_j) -> Fase 2 (Lema 5 em paralelo em cada bloco de r bits).

Convenções: qubit q = bit q da chave inteira; qubits de dados 0..n-1; ancilas n.. (alocadas por um pool com reuso).
Macro-portas: ('x',q) ('cx',c,t) ('tof',a,b,t) [Toffoli completo, 6 CNOT, Nielsen&Chuang]
              ('rtc',a,b,t)/('rtu',a,b,t) [Toffoli de fase relativa de Margolus e sua inversa, 3 CNOT explícitos,
              contados como 4 CNOT no modelo uniforme; sempre emparelhados computa/descomputa].
Profundidade: cada macro-porta é expandida nas suas portas elementares de 1 e 2 qubits e o circuito é
escalonado ASAP (camada de uma porta = 1 + max(camada atual dos seus qubits)).
"""
import math, sys, os
from collections import deque
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# [port 2026-11-13] Windows path of v4685e9b3_sparse_sp_benchmark.py (not in the package) replaced by
# REF_PATH = code/atlaslib/sparse_sp_benchmark.py (report version); `import ref` below resolves to the same file.
from _bootstrap import REF_PATH as REF
try:
    import ref  # cópia local de sparse_sp_benchmark.py (simulador esparso + Cost) -- não modificado
except ImportError:
    import importlib.util as _iu
    _sp = _iu.spec_from_file_location('ref', REF); ref = _iu.module_from_spec(_sp); _sp.loader.exec_module(ref)

# ---------------- decomposições elementares (verificadas por matriz 8x8) ----------------
def _tof_elem(a, b, t):   # Nielsen & Chuang fig. 4.9: 6 CNOT, 7 T, 2 H  (15 portas)
    return [(t,), (b, t), (t,), (a, t), (t,), (b, t), (t,), (a, t), (b,), (t,), (t,), (a, b), (a,), (b,), (a, b)]
def _marg_elem(a, b, t):  # Margolus: Ry(pi/4) CX(b,t) Ry(pi/4) CX(a,t) Ry(-pi/4) CX(b,t) Ry(-pi/4)
    return [(t,), (b, t), (t,), (a, t), (t,), (b, t), (t,)]

def elementary(g):
    k = g[0]
    if k in ('x', 'ry'): return [(g[1],)]
    if k == 'cx': return [(g[1], g[2])]
    if k == 'tof': return _tof_elem(*g[1:4])
    if k in ('rtc', 'rtu'): return _marg_elem(*g[1:4])
    raise ValueError(k)

# ---------------- construtor ----------------
class Builder:
    def __init__(s, n):
        s.n = n; s.nw = n; s.free = deque(); s.g = []; s.live = 0; s.peak = 0
    def alloc(s, c=1):
        out = []
        for _ in range(c):
            if s.free: out.append(s.free.popleft())
            else: out.append(s.nw); s.nw += 1
        s.live += c; s.peak = max(s.peak, s.live); return out
    def release(s, ws):
        s.free.extend(ws); s.live -= len(ws)
    # portas
    def X(s, q): s.g.append(('x', q))
    def CX(s, c, t): s.g.append(('cx', c, t))
    def TOF(s, a, b, t): s.g.append(('tof', a, b, t))
    def fanout(s, src, dsts):
        """Lema 3: copia src para alvos limpos, árvore de duplicação, len(dsts) CNOT, prof. ceil(log2(len+1))."""
        have = [src]; todo = list(dsts)
        while todo:
            nxt = []
            for h in have:
                if not todo: break
                d = todo.pop(0); s.CX(h, d); nxt.append(d)
            have += nxt
    def unfanout(s, src, dsts):
        st = len(s.g); s.fanout(src, dsts); seg = s.g[st:]; s.g[st:] = seg[::-1]
    def parity(s, ctrls, t):
        """Lema 2: t ^= XOR(ctrls). Cadeia (|C| CNOT) se |C|<=7, senão árvore in-place 2(|C|-1)+1 CNOT,
        prof. 2ceil(log2|C|)+1 (escolhe a de menor profundidade isolada)."""
        C = list(ctrls)
        if len(C) <= 7:
            for c in C: s.CX(c, t)
            return
        ops = []; cur = C
        while len(cur) > 1:
            nxt = []
            for i in range(0, len(cur) - 1, 2): ops.append((cur[i + 1], cur[i])); nxt.append(cur[i])
            if len(cur) % 2: nxt.append(cur[-1])
            cur = nxt
        for c, tt in ops: s.CX(c, tt)
        s.CX(cur[0], t)
        for c, tt in reversed(ops): s.CX(c, tt)
    def mcx(s, ctrls, t):
        """X multi-controlada: 0->X, 1->CX, 2->Toffoli completo (6 CNOT, não emparelhado),
        q>=3 -> árvore de ANDs com Toffoli de fase relativa (q-1 ancilas limpas), CX raiz->t, descomputa:
        8(q-1)+1 CNOT = modelo uniforme."""
        q = len(ctrls)
        if q == 0: s.X(t); return
        if q == 1: s.CX(ctrls[0], t); return
        if q == 2: s.TOF(ctrls[0], ctrls[1], t); return
        anc = s.alloc(q - 1); comp = []; cur = list(ctrls); ai = 0
        while len(cur) > 1:
            nxt = []
            for i in range(0, len(cur) - 1, 2):
                w = anc[ai]; ai += 1; comp.append((cur[i], cur[i + 1], w)); nxt.append(w)
            if len(cur) % 2: nxt.append(cur[-1])
            cur = nxt
        for a, b, w in comp: s.g.append(('rtc', a, b, w))
        s.CX(cur[0], t)
        for a, b, w in reversed(comp): s.g.append(('rtu', a, b, w))
        s.release(anc)
    def mcx_batch(s, jobs):
        """Várias X multi-controladas com controlos/alvos disjuntos: computa todas as árvores, CX, descomputa
        (permite paralelismo; ancilas = soma)."""
        alloc_all = []; comps = []; roots = []
        for ctrls, t in jobs:
            q = len(ctrls)
            if q <= 2: roots.append(None); comps.append(None); continue
            anc = s.alloc(q - 1); alloc_all += anc; comp = []; cur = list(ctrls); ai = 0
            while len(cur) > 1:
                nxt = []
                for i in range(0, len(cur) - 1, 2):
                    w = anc[ai]; ai += 1; comp.append((cur[i], cur[i + 1], w)); nxt.append(w)
                if len(cur) % 2: nxt.append(cur[-1])
                cur = nxt
            comps.append(comp); roots.append(cur[0])
        for (ctrls, t), comp in zip(jobs, comps):
            if comp is None: s.mcx(ctrls, t)
            else:
                for a, b, w in comp: s.g.append(('rtc', a, b, w))
        for (ctrls, t), comp, r in zip(jobs, comps, roots):
            if comp is not None: s.CX(r, t)
        for comp in comps:
            if comp is not None:
                for a, b, w in reversed(comp): s.g.append(('rtu', a, b, w))
        s.release(alloc_all)

def lemma5(B, u, data):
    """Lema 5: |e_i>_{2^r} |0>_r -> |0> |i>_r  (r = len(data)).  Implementação própria da transformação:
    (1) transformada zeta in-place (CNOT): u_S <- XOR_{l contém S} u_l = prod_{b in S} i_b;
    (2) X(u_0); move u_{2^b}=i_b para data_b (2 CNOT); (3) limpa u_S, |S|>=2 por ordem decrescente de |S|
    com um Toffoli não emparelhado cada (2^r - r - 1 Toffolis)."""
    r = len(data); R = 1 << r
    for b in range(r):
        for l in range(R):
            if not (l >> b) & 1: B.CX(u[l | (1 << b)], u[l])
    B.X(u[0])
    for b in range(r):
        B.CX(u[1 << b], data[b]); B.CX(data[b], u[1 << b])
    for S in sorted(range(R), key=lambda x: -bin(x).count('1')):
        if bin(S).count('1') < 2: continue
        bm = S.bit_length() - 1; rest = S ^ (1 << bm)
        c1 = data[rest.bit_length() - 1] if bin(rest).count('1') == 1 else u[rest]
        B.TOF(c1, data[bm], u[S])

def lemma5_inverse(B, u, data):
    st = len(B.g); lemma5(B, u, data); seg = B.g[st:]; B.g[st:] = seg[::-1]  # todas as portas são auto-inversas

# ---------------- preparação densa (Möttönen / UCRy com código de Gray) ----------------
def dense_prep(amps, Iq):
    """Prepara sum_i a_i |i> (reais) no registo Iq (Iq[t] = bit t de i). Devolve lista ('ry',q,th)/('cx',c,t).
    Nível j roda o bit L-1-j controlado pelos j bits mais significativos. CNOT = 2^L-2, Ry = 2^L-1."""
    L = len(Iq); a = np.zeros(1 << L); a[:len(amps)] = amps
    gates = []
    for j in range(L):
        tb = L - 1 - j  # bit alvo
        nc = 1 << j     # valores dos controlos (bits L-1..L-j)
        th = np.zeros(nc)
        for c in range(nc):
            # bloco de índices com prefixo c (j MSB) ; dividir pelo bit tb
            blk = a.reshape(nc, 2, -1)[c]  # [bit tb=0 / 1, resto]
            n0, n1 = np.linalg.norm(blk[0]), np.linalg.norm(blk[1])
            if j == L - 1: th[c] = 2 * math.atan2(blk[1][0], blk[0][0])
            else: th[c] = 2 * math.atan2(n1, n0)
        ctr = [Iq[L - 1 - jj] for jj in range(j)]  # controlo jj = bit L-1-jj  -> índice c tem esse bit em posição (j-1-jj)
        if j == 0: gates.append(('ry', Iq[tb], th[0])); continue
        # índice c: bit (j-1-jj) de c = valor do controlo jj
        gray = [g ^ (g >> 1) for g in range(nc)]
        # phi = M^-1 theta, M[g_idx, c] = (-1)^{popcount(c & gray[g_idx])}
        Mm = np.array([[(-1) ** bin(c & gray[gi]).count('1') for c in range(nc)] for gi in range(nc)]) / nc
        phi = Mm @ th
        for gi in range(nc):
            gates.append(('ry', Iq[tb], phi[gi]))
            nxt = gray[(gi + 1) % nc]; chg = (gray[gi] ^ nxt).bit_length() - 1  # bit de c que muda
            gates.append(('cx', ctr[j - 1 - chg], Iq[tb]))
    return gates

# ---------------- algoritmo completo ----------------
def build(P, A, n, r, k, w):
    """P: lista de chaves (estados base), A: amplitudes. r | n opcional (último bloco pode ser menor),
    k = tamanho do lote (potência de 2), w = nº de X multi-controladas do passo b executadas em simultâneo."""
    d = len(P); L = max(1, math.ceil(math.log2(d))); lk = int(math.log2(k)); assert (1 << lk) == k and k <= (1 << L)
    Pfx = L - lk
    chunks = [list(range(c, min(c + r, n))) for c in range(0, n, r)]
    B = Builder(n)
    Iq = B.alloc(L); U1 = B.alloc(k)
    U2 = B.alloc(k) if Pfx > 0 else U1
    Breg = [B.alloc(1 << len(ch)) for ch in chunks]
    prep = dense_prep(A, Iq)
    # Eq. (13): bits menos significativos de i -> unária em U1
    lemma5_inverse(B, U1, Iq[:lk])
    nsub = math.ceil(d / k)
    def cval(x, ch): return sum(((x >> q) & 1) << t for t, q in enumerate(ch))
    for j in range(nsub):
        S = list(range(j * k, min((j + 1) * k, d))); ks = len(S)
        if Pfx > 0:  # ---- Lema 7 ----
            pre = Iq[lk:]
            tags = B.alloc(max(ks, 1))
            zeros = [pre[b] for b in range(Pfx) if not (j >> b) & 1]
            for q in zeros: B.X(q)
            B.mcx(pre, tags[0])                                    # Eq. (33)
            for q in zeros: B.X(q)
            B.fanout(tags[0], tags[1:])                            # Eq. (34)
            ones = [pre[b] for b in range(Pfx) if (j >> b) & 1]
            for idx, q in enumerate(ones): B.CX(tags[idx % len(tags)], q)  # Eq. (35)
            for l in range(ks): B.TOF(U1[l], tags[l], U2[l])       # Eq. (36)  (não emparelhados)
            for l in range(ks): B.CX(U2[l], U1[l])                 # Eq. (37a)
            B.unfanout(tags[0], tags[1:])                          # Eq. (37b)
            B.parity([U2[l] for l in range(ks)], tags[0])          # Eq. (38)
            B.release(tags)
        Areg = U2
        # ---- Lema 8, passo a ----
        ncp = len(chunks)
        copies = [[Areg[l]] + B.alloc(ncp - 1) for l in range(ks)]  # copies[l][c]
        for l in range(ks): B.fanout(Areg[l], copies[l][1:])       # Eq. (42)
        for c, ch in enumerate(chunks):                            # Eq. (43)
            groups = {}
            for l in range(ks): groups.setdefault(cval(P[S[l]], ch), []).append(copies[l][c])
            for v, cs in groups.items(): B.parity(cs, Breg[c][v])
        for l in range(ks): B.unfanout(Areg[l], copies[l][1:])     # Eq. (44)
        for l in range(ks): B.release(copies[l][1:])
        # ---- Lema 8, passo b ----
        use = {}
        for l in range(ks):
            for c, ch in enumerate(chunks): use.setdefault((c, cval(P[S[l]], ch)), []).append(l)
        bc = {}; allc = []
        for (c, v), ls in use.items():
            cp = [Breg[c][v]] + (B.alloc(len(ls) - 1) if len(ls) > 1 else []); allc += cp[1:]
            B.fanout(Breg[c][v], cp[1:])
            for l, q in zip(ls, cp): bc[(l, c)] = q
        jobs = [([bc[(l, c)] for c in range(ncp)], Areg[l]) for l in range(ks)]
        for b0 in range(0, ks, w): B.mcx_batch(jobs[b0:b0 + w])
        for (c, v), ls in use.items():
            if len(ls) > 1:
                cp = [bc[(l, c)] for l in ls]; B.unfanout(Breg[c][v], cp[1:])
        B.release(allc)
    # ---- Fase 2: Lema 5 em paralelo em cada bloco ----
    for c, ch in enumerate(chunks): lemma5(B, Breg[c], ch)
    return prep, B

# ---------------- custos ----------------
def costs(prep, B):
    c = ref.Cost(); cnt = {'x': 0, 'cx': 0, 'tof': 0, 'rtc': 0, 'rtu': 0}
    for g in B.g: cnt[g[0]] += 1
    npc = sum(1 for g in prep if g[0] == 'cx'); npr = sum(1 for g in prep if g[0] == 'ry')
    c.cx = cnt['cx'] + npc + 6 * cnt['tof'] + 4 * (cnt['rtc'] + cnt['rtu'])   # modelo uniforme
    c.andg = cnt['tof'] + cnt['rtc']   # ANDs computados (descomputações não contadas, como ref.Cost.mcx)
    c.rot = npr; c.anc = B.peak
    explicit_cx = cnt['cx'] + npc + 6 * cnt['tof'] + 3 * (cnt['rtc'] + cnt['rtu'])
    tcount = 7 * cnt['tof'] + 4 * (cnt['rtc'] + cnt['rtu'])
    return c, dict(explicit_cx=explicit_cx, tcount=tcount, **cnt)

def depth(prep, B):
    last = {}; dp = 0
    def sched(qs):
        nonlocal dp
        lv = 1 + max(last.get(q, 0) for q in qs)
        for q in qs: last[q] = lv
        if lv > dp: dp = lv
    for g in prep:
        for e in elementary(g): sched(e)
    d_prep = dp
    for g in B.g:
        for e in elementary(g): sched(e)
    return dp, d_prep

# ---------------- simulação exata ----------------
_MD = np.ones(8); _MD[5] = -1.0   # Margolus = diag(_MD) . TOF  (índice a*4+b*2+t)
def simulate(P, A, n, prep, B, check_ref_small=False):
    L = None
    # 1) preparação densa com o simulador de referência
    st = {0: 1.0}
    for g in prep:
        if g[0] == 'ry': st = ref.apply_ry_cond(st, lambda kk: True, g[1], g[2])
        else:
            c, t = g[1], g[2]; st = ref.apply_xor_cond(st, lambda kk, c=c: (kk >> c) & 1, 1 << t)
    keys = list(st.keys()); amp = np.array([st[k] for k in keys], dtype=float)
    W = B.nw
    M = np.zeros((len(keys), W), dtype=bool)
    for i, k in enumerate(keys):
        for q in range(W):
            if (k >> q) & 1: M[i, q] = True
    sgn = np.ones(len(keys))
    for g in B.g:
        o = g[0]
        if o == 'x': M[:, g[1]] ^= True
        elif o == 'cx': M[:, g[2]] ^= M[:, g[1]]
        elif o == 'tof': M[:, g[3]] ^= M[:, g[1]] & M[:, g[2]]
        else:
            a, b, t = g[1:4]
            if o == 'rtu':  # inversa = TOF . diag: sinal no estado de entrada
                idx = 4 * M[:, a] + 2 * M[:, b] + M[:, t]; sgn *= _MD[idx]
                M[:, t] ^= M[:, a] & M[:, b]
            else:           # rtc = diag . TOF: sinal no estado de saída
                M[:, t] ^= M[:, a] & M[:, b]
                idx = 4 * M[:, a] + 2 * M[:, b] + M[:, t]; sgn *= _MD[idx]
    out = {}
    pw = [1 << q for q in range(W)]
    for i in range(len(keys)):
        kk = sum(pw[q] for q in np.nonzero(M[i])[0])
        out[kk] = out.get(kk, 0) + amp[i] * sgn[i]
    anc_clean = all((kk >> n) == 0 for kk, v in out.items() if abs(v) > 1e-12)
    tgt_amps = np.asarray(A, float)
    fid = ref.fidelity(out, P, tgt_amps, n)
    if check_ref_small:   # verificação cruzada: mesma sequência com o simulador de dicionário (só X/CX/TOF + sinais)
        st2 = dict(st)
        for g in B.g:
            o = g[0]
            if o == 'x': st2 = ref.apply_xor_cond(st2, lambda kk: True, 1 << g[1])
            elif o == 'cx': st2 = ref.apply_xor_cond(st2, lambda kk, c=g[1]: (kk >> c) & 1, 1 << g[2])
            elif o == 'tof': st2 = ref.apply_xor_cond(st2, lambda kk, a=g[1], b=g[2]: ((kk >> a) & 1) and ((kk >> b) & 1), 1 << g[3])
            else:
                a, b, t = g[1:4]
                def sg(kk): return _MD[4 * ((kk >> a) & 1) + 2 * ((kk >> b) & 1) + ((kk >> t) & 1)]
                if o == 'rtu': st2 = {kk: v * sg(kk) for kk, v in st2.items()}
                st2 = ref.apply_xor_cond(st2, lambda kk: ((kk >> a) & 1) and ((kk >> b) & 1), 1 << t)
                if o == 'rtc': st2 = {kk: v * sg(kk) for kk, v in st2.items()}
        fid2 = ref.fidelity(st2, P, tgt_amps, n)
        return fid, anc_clean, fid2
    return fid, anc_clean

def dataset(name, M):
    D = np.load(DATA)
    keys = [int(x) for x in D[name + '_keys'][:M]]; a = np.array(D[name + '_amps'][:M], float); a /= np.linalg.norm(a)
    return keys, a

DATA = None  # [public release] path on the report author's machine removed


# ---------------- varredura (o mesmo que run_lll.py, sequencial) ----------------

SETS = [('hub16', 16, 'Hubbard 16 qubits'), ('hub20', 20, 'Hubbard 20 qubits'), ('rand20', 20, 'Aleatório 20 qubits')]
MS = [16, 32, 64, 128, 256, 512, 1024]

def task(arg):
    name, n, label, M, mfac = arg
    m = mfac * n
    P, A = dataset(name, M)
    cands = []
    for r in [x for x in range(1, n + 1) if n % x == 0]:
        if (n // r) * (1 << r) > m: continue
        k = 1
        while k <= M and math.ceil(math.log2(M)) + k + (n // r) * (1 << r) <= m:
            ws = sorted({min(k, 1 << e) for e in range(0, 12)}, reverse=True)
            for w in ws:
                prep, B = build(P, A, n, r, k, w)
                if B.peak <= m:
                    c, ex = costs(prep, B); dp, dpp = depth(prep, B)
                    cands.append(dict(r=r, k=k, w=w, cnot=c.cx, toffoli=c.andg, rot=c.rot, anc=c.anc,
                                      depth=dp, depth_prep=dpp, **ex))
                    break
            k *= 2
    out = []
    if not cands: return out
    bd = min(cands, key=lambda z: (z['depth'], z['cnot']))
    bc = min(cands, key=lambda z: (z['cnot'], z['depth']))
    for tag, z in [('min-profundidade', bd), ('min-CNOT', bc)]:
        prep, B = build(P, A, n, z['r'], z['k'], z['w'])
        fid, clean = simulate(P, A, n, prep, B)
        out.append(dict(conjunto=label, n=n, M=M, m=m, mfac=mfac, criterio=tag, fid=float(fid), clean=bool(clean),
                        ncand=len(cands), **z))
    return out


if __name__ == '__main__':
    # uso: python lll_sqsp.py  -> corre todas as combinações sequencialmente e grava lll_raw.json
    import json
    args = [(nm, n, lb, M, f) for nm, n, lb in SETS for M in MS for f in (6, 12)]
    rows = [r for a in args for r in task(a)]
    json.dump(rows, open('lll_raw.json', 'w'), ensure_ascii=False, indent=0)
