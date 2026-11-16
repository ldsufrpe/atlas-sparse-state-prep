"""Luo & Li, 'Sparse Quantum State Preparation with Sublinear T-Count' (arXiv:2608.00414).

Implementação construtiva do Teorema 9 (três passos: estado de rótulos -> carga F -> apagamento L),
com L sintetizada pelo Teorema 8 (Lema 10 = regime de suporte pequeno; Lema 11 = recursão de
compressão de prefixos / descasque de suporte). Sub-rotinas:
  * Lema 5 (síntese de função booleana, [LKS24]): QROAM select-swap (lambda = 2^k livre, escolhido
    por chamada para minimizar o objetivo) com iteração unária podada (subárvores de valor nulo omitidas).
  * Lema 6 (W_S, [RW26]) NÃO está no artigo; substituído por W_S próprio:
    T ^= g(x|_D) (D = conjunto distinguidor guloso), depois x ^= F_t(T). Custo O(2^|D|_podado + t).
  * Lema 7 ([GKW26]) NÃO implementado; o estado de rótulos é preparado por
    (a) Grover-Rudolph/Möttönen (UCRy, código Gray)  -> variante 'minCNOT'
    (b) QROAM de ângulos + rotação por gradiente de fase (estilo LKS24) -> variante 'minT'.
Simulação: matriz de bits (linhas = estados base no suporte, colunas = qubits; >63 qubits),
equivalente exato ao simulador esparso de referência para circuitos NCT; Ry por fusão de linhas.
A fidelidade final é calculada com `fidelity` do código de referência.

Modelo de custo uniforme (igual ao de referência):
  AND (Toffoli com alvo limpo) computado: 1 toffoli, 4 CNOT, 4 T;  descomputado por medição: 0 toffoli, 4 CNOT, 0 T.
  CSWAP em rede computa/descomputa pareada (fase relativa): 1 toffoli, 6 CNOT (2+4), 4 T.
  Toffoli não pareada (alvo não limpo): 1 toffoli, 6 CNOT, 7 T.  CX: 1 CNOT.  X, H, S, T, Ry: 0 CNOT.
  Rotação arbitrária: T = ceil(3*log2(1/delta)) (termo dominante Ross-Selinger), delta = orçamento/rotação.
"""
import math, os, sys, numpy as np
# [port 2026-11-13] was sys.path.insert(0, '.') (cwd-dependent); now the script's own folder, where the
# `ref` shim (-> code/atlaslib/sparse_sp_benchmark.py) lives.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref import fidelity, Cost  # simulador/modelo de referência (não modificados)

T_AND, T_RELPHASE, T_FULL = 4, 4, 7


def t_rot(delta):
    return math.ceil(3 * math.log2(1.0 / delta))


class Ctx:
    """Alocador de qubits + simulador por matriz de bits + contabilidade de custos."""

    def __init__(self, n, rows=None, dry=False, qmax=4096):
        self.n = n; self.dry = dry
        self.cnot = 0; self.tof = 0; self.T = 0; self.rot = 0
        self.free = []; self.next = n; self.inuse = 0; self.peak = 0
        self.B = None; self.amp = None
        if not dry:
            self.B = np.zeros((rows if rows else 1, qmax), dtype=np.uint8)

    # ---------- qubits ----------
    def alloc(self, k):
        out = []
        for _ in range(k):
            if self.free: q = self.free.pop()
            else:
                q = self.next; self.next += 1
                if not self.dry and q >= self.B.shape[1]:
                    self.B = np.concatenate([self.B, np.zeros_like(self.B)], axis=1)
            out.append(q)
        self.inuse += k; self.peak = max(self.peak, self.inuse)
        return out

    def release(self, qs):
        if not self.dry and len(qs):
            assert not self.B[:, qs].any(), "ancilla não retornou a |0>"
        self.free.extend(reversed(qs)); self.inuse -= len(qs)

    # ---------- portas ----------
    def x(self, q):
        if not self.dry: self.B[:, q] ^= 1

    def cx(self, c, t):
        self.cnot += 1
        if not self.dry: self.B[:, t] ^= self.B[:, c]

    def fan(self, c, ts):  # CX de c para vários alvos
        if not ts: return
        self.cnot += len(ts)
        if not self.dry: self.B[:, ts] ^= self.B[:, [c]]

    def and_c(self, a, b, t):
        self.tof += 1; self.cnot += 4; self.T += T_AND
        if not self.dry: self.B[:, t] ^= self.B[:, a] & self.B[:, b]

    def and_u(self, a, b, t):
        self.cnot += 4
        if not self.dry: self.B[:, t] ^= self.B[:, a] & self.B[:, b]

    def ccx_full(self, a, b, t):
        self.tof += 1; self.cnot += 6; self.T += T_FULL
        if not self.dry: self.B[:, t] ^= self.B[:, a] & self.B[:, b]

    def cswap_bits(self, c, A, Bq):  # CSWAPs pareados (fase relativa)
        k = len(A); self.tof += k; self.cnot += 6 * k; self.T += T_RELPHASE * k
        if not self.dry:
            m = self.B[:, [c]] & (self.B[:, A] ^ self.B[:, Bq])
            self.B[:, A] ^= m; self.B[:, Bq] ^= m

    def ry_rows(self, q, theta):
        """Ry(theta[row]) no qubit q (theta por linha: rotação controlada por registro clássico)."""
        if self.dry: return
        B, a = self.B, self.amp; b = B[:, q].astype(bool)
        c, s = np.cos(theta / 2), np.sin(theta / 2)
        B0 = B.copy(); B0[:, q] = 0; B1 = B.copy(); B1[:, q] = 1
        a0 = np.where(b, -s, c) * a; a1 = np.where(b, c, s) * a
        BB = np.concatenate([B0, B1]); aa = np.concatenate([a0, a1])
        keys = np.packbits(BB, axis=1)
        u, inv = np.unique(keys, axis=0, return_inverse=True)
        acc = np.zeros(len(u)); np.add.at(acc, inv.ravel(), aa)
        first = np.full(len(u), -1); first[inv.ravel()[::-1]] = np.arange(len(BB))[::-1]
        keep = np.abs(acc) > 1e-14
        self.B = BB[first[keep]].copy(); self.amp = acc[keep]


# ===================== Lema 5: síntese de função booleana =====================
def _unary(ctx, bits, c, table, leaf):
    """Iteração unária podada sobre 'bits' (LSB primeiro); table: chave->payload (somente não nulos)."""
    def rec(c, lvl, ent):
        if lvl == len(bits):
            leaf(c, ent[0]); return
        bi = len(bits) - 1 - lvl; q = bits[bi]
        L = {k: v for k, v in ent.items() if not (k >> bi) & 1}
        R = {k & ~(1 << bi): v for k, v in ent.items() if (k >> bi) & 1}
        if c is None:
            if L: ctx.x(q); rec(q, lvl + 1, L); ctx.x(q)
            if R: rec(q, lvl + 1, R)
            return
        anc = ctx.alloc(1)[0]
        if L and R:
            ctx.x(q); ctx.and_c(c, q, anc); ctx.x(q)
            rec(anc, lvl + 1, L); ctx.cx(c, anc); rec(anc, lvl + 1, R)
            ctx.and_u(c, q, anc)
        elif L:
            ctx.x(q); ctx.and_c(c, q, anc); ctx.x(q); rec(anc, lvl + 1, L)
            ctx.x(q); ctx.and_u(c, q, anc); ctx.x(q)
        else:
            ctx.and_c(c, q, anc); rec(anc, lvl + 1, R); ctx.and_u(c, q, anc)
        ctx.release([anc])
    if table: rec(c, 0, table)


def _write(ctx, c, val, qs):
    tg = [qs[i] for i in range(len(qs)) if (val >> i) & 1]
    if c is None:
        for q in tg: ctx.x(q)
    else: ctx.fan(c, tg)


def _l5_k(ctx, inp, out, table, ctrl, k):
    a, b = len(inp), len(out)
    if k == 0:
        _unary(ctx, inp, ctrl, table, lambda c, v: _write(ctx, c, v, out)); return
    lam = 1 << k; lo, hi = inp[:k], inp[k:]
    blk = ctx.alloc(lam * b); blocks = [blk[j * b:(j + 1) * b] for j in range(lam)]
    G = {}
    for key, v in table.items(): G.setdefault(key >> k, {})[key & (lam - 1)] = v

    def load():
        def leaf(c, gv):
            for j, v in gv.items(): _write(ctx, c, v, blocks[j])
        _unary(ctx, hi, None, G, leaf)

    net = [(lo[i], j, j + (1 << i)) for i in reversed(range(k)) for j in range(1 << i)]
    load()
    for c, j1, j2 in net: ctx.cswap_bits(c, blocks[j1], blocks[j2])
    for o in range(b):
        if ctrl is None: ctx.cx(blocks[0][o], out[o])
        else: ctx.ccx_full(ctrl, blocks[0][o], out[o])
    for c, j1, j2 in reversed(net): ctx.cswap_bits(c, blocks[j1], blocks[j2])
    load()
    ctx.release(blk)


def objective(c, obj):
    return (c.cnot, c.T) if obj == 'cnot' else (c.T, c.cnot)


def lemma5(ctx, inp, out, table, ctrl=None, obj='cnot', stats=None):
    """|x>|y> -> |x>|y ^ F(x)>, F total (zero fora de 'table')."""
    table = {k: v for k, v in table.items() if v}
    if not table: return
    best = None
    # lambda = 2^k > 2*|tabela| nunca compensa (blocos vazios); limita a busca (velocidade p/ n grande)
    kmax = min(len(inp), math.ceil(math.log2(len(table))) + 1)
    for k in range(0, kmax + 1):
        d = Ctx(ctx.n, dry=True); d.next = ctx.next; d.free = list(ctx.free)
        _l5_k(d, inp, out, table, ctrl, k)
        sc = objective(d, obj)
        if best is None or sc < best[0]: best = (sc, k)
    if stats is not None: stats.append(('L5', len(inp), len(out), len(table), best[1]))
    _l5_k(ctx, inp, out, table, ctrl, best[1])


# ===================== flag de zero (porta k-controlada com controles abertos) =====================
def zero_flag(ctx, qs):
    for q in qs: ctx.x(q)
    if len(qs) == 0:
        z = ctx.alloc(1)[0]; ctx.x(z); lad = []
    elif len(qs) == 1:
        z = ctx.alloc(1)[0]; ctx.cx(qs[0], z); lad = []
    else:
        lad = []; prev = qs[0]
        for q in qs[1:]:
            t = ctx.alloc(1)[0]; ctx.and_c(prev, q, t); lad.append((prev, q, t)); prev = t
        z = prev
    for q in qs: ctx.x(q)

    def undo():
        for q in qs: ctx.x(q)
        if len(qs) == 0: ctx.x(z); ctx.release([z])
        elif len(qs) == 1: ctx.cx(qs[0], z); ctx.release([z])
        else:
            for p, q, t in reversed(lad): ctx.and_u(p, q, t); ctx.release([t])
        for q in qs: ctx.x(q)
    return z, undo


# ===================== Lema 10 (regime de suporte pequeno) =====================
def bits_of(keys, m):
    return ((np.asarray(keys, dtype=np.int64)[:, None] >> np.arange(m)) & 1).astype(np.int64)


def distinguishing_set(pts, m):
    Bt = bits_of(pts, m); cls = np.zeros(len(pts), np.int64); S = []
    while len(np.unique(cls)) < len(pts):
        best = None
        for col in range(m):
            if col in S: continue
            nc = cls * 2 + Bt[:, col]; _, cnt = np.unique(nc, return_counts=True); sc = (cnt ** 2).sum()
            if best is None or sc < best[0]: best = (sc, col)
        S.append(best[1]); cls = cls * 2 + Bt[:, best[1]]
    return S


def pack(x, pos):
    return sum(((x >> p) & 1) << i for i, p in enumerate(pos))


def _thm10(ctx, inp, out, table, obj, mode, stats):
    pts = sorted(table)
    t = len(pts); m = len(inp)
    if mode == 'ident':
        lt = len(out); iota = {x: table[x] for x in pts}
    else:
        lt = max(0, math.ceil(math.log2(t))) if t > 1 else 0
        iota = {x: i for i, x in enumerate(pts)}
    Dset = distinguishing_set(pts, m) if t > 1 else []
    T = ctx.alloc(lt)
    gtab = {pack(x, Dset): iota[x] for x in pts}
    ftab = {iota[x]: x for x in pts}
    Dq = [inp[p] for p in Dset]

    def WS():
        lemma5(ctx, Dq, T, gtab, obj=obj, stats=stats)
        lemma5(ctx, T, inp, ftab, obj=obj, stats=stats)

    def WSdg():
        lemma5(ctx, T, inp, ftab, obj=obj, stats=stats)
        lemma5(ctx, Dq, T, gtab, obj=obj, stats=stats)
    WS()
    z, undo = zero_flag(ctx, inp)
    if mode == 'ident':
        for i in range(lt): ctx.ccx_full(z, T[i], out[i])
    else:
        lemma5(ctx, T, out, {iota[x]: table[x] for x in pts}, ctrl=z, obj=obj, stats=stats)
    undo()
    WSdg()
    ctx.release(T)


def thm10(ctx, inp, out, table, obj='cnot', stats=None):
    """Lema 10: W_S, flag z=[entrada==0], U_H(z,T), descomputa. Escolha livre de iota: índice (ceil log t bits)
    ou identidade (iota(x)=G(x), se injetiva) -- escolhida pelo objetivo."""
    table = {k: v for k, v in table.items() if v}
    if not table: return
    modes = ['index']
    vals = list(table.values())
    if len(set(vals)) == len(vals): modes.append('ident')
    best = None
    for md in modes:
        d = Ctx(ctx.n, dry=True); d.next = ctx.next; d.free = list(ctx.free)
        _thm10(d, inp, out, table, obj, md, None)
        sc = objective(d, obj)
        if best is None or sc < best[0]: best = (sc, md)
    if stats is not None: stats.append(('L10', len(inp), len(table), best[1]))
    _thm10(ctx, inp, out, table, obj, best[1], stats)


# ===================== Lema 11 (regime de suporte grande) =====================
def thm11(ctx, inp, out, table, r, thr, obj='cnot', stats=None):
    table = {k: v for k, v in table.items() if v}
    t = len(table); m = len(inp)
    if t == 0: return
    if t <= thr:
        if stats is not None: stats.append(('leaf10', m, t))
        thm10(ctx, inp, out, table, obj, stats); return
    if m <= r:
        if stats is not None: stats.append(('leaf5', m, t))
        lemma5(ctx, inp, out, table, obj=obj, stats=stats); return
    pts = list(table)
    # prefixo u = r bits da entrada lógica; escolha livre -> guloso maximizando nº de prefixos ativos
    P = []
    for _ in range(r):
        bestb = None
        for b in range(m):
            if b in P: continue
            cnt = len({pack(x, P + [b]) for x in pts})
            if bestb is None or cnt > bestb[0]: bestb = (cnt, b)
        P.append(bestb[1])
    Vpos = [b for b in range(m) if b not in P]
    U = {}
    for x in pts: U.setdefault(pack(x, P), []).append(x)
    p = len(U)
    Pq = [inp[b] for b in P]; Vq = [inp[b] for b in Vpos]
    if p <= (1 << (r - 1)) - 1:     # Caso 1: compressão de prefixos
        if stats is not None: stats.append(('case1', m, t, p))
        gam = {u: i + 1 for i, u in enumerate(sorted(U))}
        C = ctx.alloc(r - 1)
        lemma5(ctx, Pq, C, gam, obj=obj, stats=stats)
        newinp = C + Vq
        newtab = {gam[pack(x, P)] | (pack(x, Vpos) << (r - 1)): v for x, v in table.items()}
        thm11(ctx, newinp, out, newtab, r, thr, obj, stats)
        lemma5(ctx, Pq, C, gam, obj=obj, stats=stats)
        ctx.release(C)
    else:                            # Caso 2: descasque de suporte
        if stats is not None: stats.append(('case2', m, t, p))
        tau = {}; peel = {}
        for u, xs in U.items():
            xr = min(xs, key=lambda x: (bin(pack(x, Vpos)).count('1'), x))
            tau[u] = pack(xr, Vpos); peel[u] = table[xr]
        lemma5(ctx, Pq, Vq, tau, obj=obj, stats=stats)
        z, undo = zero_flag(ctx, Vq)
        lemma5(ctx, Pq, out, peel, ctrl=z, obj=obj, stats=stats)
        undo()
        lemma5(ctx, Pq, Vq, tau, obj=obj, stats=stats)
        rep = {u: x for u in U for x in U[u] if pack(x, Vpos) == tau[u]}
        rem = {x: v for x, v in table.items() if x not in set(rep.values())}
        thm11(ctx, inp, out, rem, r, thr, obj, stats)


# ===================== preparação do estado de rótulos =====================
def gr_angles(a, l):
    """Ângulos de Grover-Rudolph por nível (nível k: alvo bit l-1-k, prefixo = k bits altos)."""
    levels = []
    for k in range(l):
        w = 1 << (l - k); h = w // 2; al = []
        for p in range(1 << k):
            blk = a[p * w:(p + 1) * w]
            if k < l - 1: al.append(2 * math.atan2(np.linalg.norm(blk[h:]), np.linalg.norm(blk[:h])))
            else: al.append(2 * math.atan2(blk[1], blk[0]))
        levels.append(np.array(al))
    return levels


def gray(i): return i ^ (i >> 1)


def mottonen_prep(ctx, lab, a):
    """UCRy em código Gray (Möttönen et al.). Simulação densa exata no registro de rótulos."""
    l = len(lab); N = 1 << l; psi = np.zeros(N); psi[0] = 1.0
    levels = gr_angles(a, l); nrot = 0

    def ry(psi, bit, th):
        v = psi.reshape(-1, 2, 1 << bit); c, s = math.cos(th / 2), math.sin(th / 2)
        v0, v1 = v[:, 0, :].copy(), v[:, 1, :].copy()
        v[:, 0, :] = c * v0 - s * v1; v[:, 1, :] = s * v0 + c * v1
        return v.reshape(-1)

    def cxd(psi, cb, tb):
        idx = np.arange(N); j = np.where((idx >> cb) & 1, idx ^ (1 << tb), idx)
        out = np.empty_like(psi); out[j] = psi; return out
    for k, al in enumerate(levels):
        tb = l - 1 - k; K = 1 << k
        # bit i do prefixo p <-> bit de rótulo (l-k+i)
        Mx = np.array([[(-1) ** bin(j & gray(i)).count('1') for j in range(K)] for i in range(K)])
        thp = Mx @ al / K
        for i in range(K):
            if abs(thp[i]) > 1e-12: psi = ry(psi, tb, thp[i]); nrot += 1
            if k > 0:
                if i < K - 1: cb = (gray(i) ^ gray(i + 1)).bit_length() - 1
                else: cb = k - 1
                psi = cxd(psi, l - k + cb, tb); ctx.cnot += 1
    ctx.rot += nrot
    return psi, nrot


def qroam_angle_prep(ctx, lab, a, beta, obj, stats):
    """Estado de rótulos por QROAM de ângulos (Lema 5) + rotação via gradiente de fase (estilo LKS24).
    Simulado: carga/descarga de ângulos exata (NCT); rotação = Ry(ângulo do registro) aplicada por linha
    (ação exata do gadget de gradiente de fase), com ângulo discretizado em beta bits (passo 4pi/2^beta)."""
    l = len(lab); levels = gr_angles(a, l)
    Aq = ctx.alloc(beta)
    G = ctx.alloc(beta)          # registro de gradiente de fase (catalítico; não simulado: estado próprio)
    carry = ctx.alloc(beta - 1)  # bits de carry do somador de Gidney (contados como ancilla)
    nadd = 0
    for k, al in enumerate(levels):
        tb = l - 1 - k
        enc = {p: int(round((th % (4 * math.pi)) / (4 * math.pi) * (1 << beta))) % (1 << beta) for p, th in enumerate(al)}
        ctl = [lab[l - k + i] for i in range(k)]
        lemma5(ctx, ctl, Aq, enc, obj=obj, stats=stats)
        # gadget: 2*beta CX (truque de sinal) + somador de Gidney (beta-1 AND; 6(beta-1) CX extra)
        ctx.cnot += 2 * beta + 6 * (beta - 1) + 8 * (beta - 1); ctx.tof += beta - 1; ctx.T += T_AND * (beta - 1)
        nadd += 1
        if not ctx.dry:
            v = (ctx.B[:, Aq].astype(np.int64) << np.arange(beta)).sum(1)
            ctx.ry_rows(lab[tb], v * (4 * math.pi) / (1 << beta))
        lemma5(ctx, ctl, Aq, enc, obj=obj, stats=stats)
    ctx.release(carry); ctx.release(G); ctx.release(Aq)
    return nadd


# ===================== preparação completa (Teorema 9) =====================
def prepare(P, A, n, eraser='L10', obj='cnot', c_par=None, eps=1e-3, simulate=True, stats=None):
    P = [int(p) for p in P]; A = np.asarray(A, float); s = len(P)
    l = max(1, math.ceil(math.log2(s)))
    a = np.zeros(1 << l); a[:s] = A
    ctx = Ctx(n, rows=1, dry=not simulate)
    lab = ctx.alloc(l)
    info = {}
    if obj == 'cnot':
        psi, nrot = mottonen_prep(ctx, lab, a)
        trot = t_rot(eps / max(nrot, 1)); ctx.T += nrot * trot
        info.update(label_prep='Mottonen-UCRy', nrot=nrot, Trot=trot)
        if simulate:
            nz = np.where(np.abs(psi) > 1e-14)[0]
            ctx.B = np.zeros((len(nz), ctx.B.shape[1]), np.uint8)
            for i, q in enumerate(lab): ctx.B[:, q] = (nz >> i) & 1
            ctx.amp = psi[nz]
    else:
        beta = math.ceil(math.log2(l * math.pi / (eps / 2)))
        ngr = max(beta - 3, 0)                   # gradiente: Rz(2pi/2^j), j=1..beta; j<=3 são Clifford+T
        trot = t_rot((eps / 2) / (2 * max(ngr, 1)))
        ctx.rot += 2 * ngr; ctx.T += 2 * ngr * trot + 2 * 1   # prep + desprep do gradiente (+T de j=3)
        if simulate:
            ctx.B = np.zeros((1, ctx.B.shape[1]), np.uint8); ctx.amp = np.array([1.0])
        qroam_angle_prep(ctx, lab, a, beta, obj, stats)
        info.update(label_prep='QROAM-angulos+gradiente', beta=beta, ngrad=ngr, Trot=trot)
    data = list(range(n))
    # passo 2: F(j) = x^(j)  (Lema 5)
    lemma5(ctx, lab, data, {j: P[j] for j in range(s)}, obj=obj, stats=stats)
    # passo 3: L(x^(j)) = j  (Teorema 8)
    Ltab = {P[j]: j for j in range(s) if j}
    thr = n ** 1.5 * math.log2(n)
    if eraser == 'L10':
        thm10(ctx, data, lab, Ltab, obj, stats)
    else:
        c = c_par if c_par else math.ceil(math.sqrt(n))
        r = math.ceil(math.log2(s / c)); info.update(c=c, r=r)
        thm11(ctx, data, lab, Ltab, r, thr, obj, stats)
    ctx.release(lab)
    info.update(thr=thr)
    st = None
    if simulate:
        assert not ctx.B[:, n:ctx.next].any(), "ancillas sujas"
        keys = (ctx.B[:, :n].astype(np.int64) << np.arange(n)).sum(1)
        st = {}
        for k_, v in zip(keys, ctx.amp): st[int(k_)] = st.get(int(k_), 0.0) + float(v)
    return ctx, st, info


def eraser_total_test(P, n, eraser, obj, c_par=None, nrand=300, seed=0):
    """Verifica L como função TOTAL: |x>|y> -> |x>|y ^ L(x)> em x do suporte e x aleatórios fora dele."""
    rng = np.random.default_rng(seed); P = [int(p) for p in P]; s = len(P)
    l = max(1, math.ceil(math.log2(s))); Ps = set(P)
    xs = list(P); ys = list(rng.integers(0, 1 << l, s))
    while len(xs) < s + nrand:
        x = int(rng.integers(0, 1 << n))
        if x not in Ps: xs.append(x); ys.append(int(rng.integers(0, 1 << l)))
    ctx = Ctx(n, rows=len(xs)); lab = ctx.alloc(l)
    for q in range(n): ctx.B[:, q] = (np.array(xs) >> q) & 1
    for i, q in enumerate(lab): ctx.B[:, q] = (np.array(ys) >> i) & 1
    Ltab = {P[j]: j for j in range(s) if j}; thr = n ** 1.5 * math.log2(n)
    if eraser == 'L10': thm10(ctx, list(range(n)), lab, Ltab, obj)
    else:
        c = c_par if c_par else math.ceil(math.sqrt(n)); r = math.ceil(math.log2(s / c))
        thm11(ctx, list(range(n)), lab, Ltab, r, thr, obj)
    yo = (ctx.B[:, lab].astype(np.int64) << np.arange(l)).sum(1)
    xo = (ctx.B[:, :n].astype(np.int64) << np.arange(n)).sum(1)
    exp = np.array([y ^ Ltab.get(x, 0) for x, y in zip(xs, ys)])
    ok = (yo == exp).all() and (xo == np.array(xs)).all()
    others = [q for q in range(n, ctx.next) if q not in lab]
    ok = ok and not ctx.B[:, others].any()
    return bool(ok)
