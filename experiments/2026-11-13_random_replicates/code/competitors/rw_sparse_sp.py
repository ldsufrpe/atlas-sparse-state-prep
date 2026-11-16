"""Rupprecht & Wölk, 'Sparse quantum state preparation with improved Toffoli cost' (arXiv:2601.09388v2).

Implementado:
  * Algoritmo 1 (isometria + bijeção, PUIs irrestritas, última PUI restrita, correção final estilo Malvetti)
  * Algoritmo 2 (PUI irrestrita) e PUI restrita (Seção 3), porta a porta (AND / CX / X)
  * Algoritmo 3 (PUIs restritas + qubit extra e, correção de sinal nas folhas) -> fases reais e sinais
    das medições MX codificados na isometria (Seção 4, estados reais)
  * Preparação densa em l=ceil(log2 s) qubits:
      A) UCRy de Möttönen (Gray code) explícita (CNOT/Ry)                      [orientada a CNOT]
      B) Grover–Rudolph com QROM (2^t-2 Toffolis no nível t) + gradiente de fase, só |c|; sinais na isometria (Alg. 3)
      C) Grover–Rudolph QROM + nível Rz (QROM em l bits) + sign-fix por QROM em l-1 bits (pilha genérica, Alg. 1)
Convenções: bit q do inteiro = qubit q; ancillas a partir do bit n. Endereço do subespaço big-endian
(primeiro qubit do registrador de subespaço = bit mais significativo), como no artigo.
SWAPs do Algoritmo 1/3 são absorvidos por reetiquetagem de fios (custo 0).
"""
import math, numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:   # simulador e modelo de custo partilhados (arquivo de referência sparse_sp_benchmark.py, sem alterações)
    from sparse_sp_benchmark import Cost, apply_xor_cond, apply_ry_cond, fidelity
except ImportError:
    from ref import Cost, apply_xor_cond, apply_ry_cond, fidelity

pc = lambda x: bin(int(x)).count('1')
popcnt = lambda arr: np.array([int(v).bit_count() for v in arr], dtype=np.int64)

# ---------------- gates ----------------
# ('x',0,0,tgt) | ('cx',pos,0,tgt) multi-target fan-out | ('and',pos,neg,tgt) compute | ('unand',pos,neg,tgt)
# ('tof',pos,neg,tgt) Toffoli não pareada | ('mcx',pos,neg,tgt) l-controlada | ('z',pos,neg,0) | ('zslot',pos,neg,id)
# ('ry',tq,theta) | ('ryc', tq, prefix_cond(pos,neg), theta) (rotação multiplexada, semântica QROM+gradiente)
# ('diag', dict addr->sign, addrqubits) diagonal de sinais (semântica de Rz-QROM / MX / sign-fix)

def apply_rows(rows, signs, g, hits=None):
    k = g[0]
    if k in ('x', 'cx', 'and', 'unand', 'tof', 'mcx'):
        _, pos, neg, tgt = g
        cond = ((rows & pos) == pos) & ((rows & neg) == 0)
        rows[cond] ^= tgt
    elif k == 'z':
        _, pos, neg, _ = g
        cond = ((rows & pos) == pos) & ((rows & neg) == 0); signs[cond] *= -1
    elif k == 'zslot':
        _, pos, neg, sid = g
        cond = ((rows & pos) == pos) & ((rows & neg) == 0)
        if hits is not None: hits[sid] = list(np.nonzero(cond)[0])
    else:
        raise ValueError(k)


def sim_gate(st, g):
    k = g[0]
    if k in ('x', 'cx', 'and', 'unand', 'tof', 'mcx'):
        _, pos, neg, tgt = g
        return apply_xor_cond(st, lambda v: (v & pos) == pos and (v & neg) == 0, tgt)
    if k == 'z':
        _, pos, neg, _ = g
        return {v: (-a if ((v & pos) == pos and (v & neg) == 0) else a) for v, a in st.items()}
    if k == 'zslot': return st
    if k == 'ry':
        return apply_ry_cond(st, lambda v: True, g[1], g[2])
    if k == 'ryc':
        _, tq, (pos, neg), th = g
        return apply_ry_cond(st, lambda v: (v & pos) == pos and (v & neg) == 0, tq, th)
    if k == 'diag':
        _, sg, aq = g
        return {v: a * sg.get(addr_of(v, aq), 1) for v, a in st.items()}
    raise ValueError(k)


def addr_of(v, aq):
    a = 0
    for q in aq: a = (a << 1) | ((v >> q) & 1)
    return a


def addr_mask(a, aq):
    l = len(aq); return sum(1 << aq[t] for t in range(l) if (a >> (l - 1 - t)) & 1)


def gate_cost(gl, c):
    """CNOT/Toffoli under the uniform model; returns extra counters."""
    nand = ntof = 0
    for g in gl:
        k = g[0]
        if k == 'cx': c.cx += pc(g[3])
        elif k == 'and': c.cx += 4; c.andg += 1; nand += 1
        elif k == 'unand': c.cx += 4            # descomputação por medição: 0 Toffoli; 4 CNOT (fase relativa pareada)
        elif k == 'tof': c.cx += 6; c.andg += 1; ntof += 1
        elif k == 'mcx':
            kk = pc(g[1]) + pc(g[2]); c.mcx(kk); nand += kk - 2; ntof += 1   # escada AND: (k-2) AND + 1 Toffoli
        elif k == 'ry': c.rot += 1
        # x, z, zslot: 0 CNOT
    return nand, ntof


# ---------------- partial unary iteration (Sec. 3, Alg. 2) ----------------
def pui(aq, lo, hi, leaf, restricted, anc0):
    """aq: address qubits MSB first; leaf(i, ctrl_qubit_or_None) -> gates. Returns gate list."""
    w = len(aq); G = []

    def rec(nlo, size, d, ctrl, depth):
        if size == 1:
            G.extend(leaf(nlo, ctrl)); return
        h = size // 2
        il = not (nlo + h - 1 < lo or nlo > hi)
        ir = not (nlo + 2 * h - 1 < lo or nlo + h > hi)
        q = aq[d]; a = anc0 + depth
        if il and ir:
            if ctrl is None:
                G.append(('x', 0, 0, 1 << q)); rec(nlo, h, d + 1, q, depth)
                G.append(('x', 0, 0, 1 << q)); rec(nlo + h, h, d + 1, q, depth)
            else:
                G.append(('and', 1 << ctrl, 1 << q, 1 << a)); rec(nlo, h, d + 1, a, depth + 1)
                G.append(('cx', 1 << ctrl, 0, 1 << a)); rec(nlo + h, h, d + 1, a, depth + 1)
                G.append(('unand', (1 << ctrl) | (1 << q), 0, 1 << a))
        elif il:
            if restricted:
                if ctrl is None:
                    G.append(('x', 0, 0, 1 << q)); rec(nlo, h, d + 1, q, depth); G.append(('x', 0, 0, 1 << q))
                else:
                    G.append(('and', 1 << ctrl, 1 << q, 1 << a)); rec(nlo, h, d + 1, a, depth + 1)
                    G.append(('unand', 1 << ctrl, 1 << q, 1 << a))
            else:
                rec(nlo, h, d + 1, ctrl, depth)           # ignora o qubit de endereço (Alg. 2)
        else:
            if ctrl is None: rec(nlo + h, h, d + 1, q, depth)
            else:
                G.append(('and', (1 << ctrl) | (1 << q), 0, 1 << a)); rec(nlo + h, h, d + 1, a, depth + 1)
                G.append(('unand', (1 << ctrl) | (1 << q), 0, 1 << a))
    rec(0, 1 << w, 0, None, 0)
    return G


# ---------------- isometry: Algorithms 1 and 3 ----------------
class Iso:
    pass


def isometry(P, n, order, alg=1):
    P = np.asarray(P, dtype=np.int64); s = len(P); l = max(1, math.ceil(math.log2(s)))
    m = 1 << int(math.floor(math.log2(n - l)))
    col = list(order)                       # logical column -> physical qubit
    aq = col[:l]
    DATA = (1 << n) - 1
    NS = DATA & ~sum(1 << q for q in aq)
    E = n; anc0 = n + 1 if alg == 3 else n
    rows = np.array([int(x) for x in P], dtype=object)   # inteiros Python: sem overflow para n+ancillas > 63 bits
    if alg == 3: rows = np.array([int(x) | (1 << E) for x in rows], dtype=object)
    signs = np.ones(s, dtype=np.int64)
    G = []; k = 0; batch = []; hits = {}; nslot = [0]; owner = {}; iterated = np.zeros(s, bool); inb = np.zeros(s, bool)
    stats = dict(swaps=0, tof=0, cxe=0, fix=0, pui=0, comp_cx=0, efix=0)

    def emit(gl):
        for g in gl:
            G.append(g); apply_rows(rows, signs, g, hits)

    def leaf_factory(start):
        def leaf(i, ctrl):
            tq = col[l + (i - start)]
            if alg == 1:
                return [('cx', 1 << ctrl, 0, 1 << tq)] if ctrl is not None else [('x', 0, 0, 1 << tq)]
            sid = nslot[0]; nslot[0] += 1; owner[sid] = batch[i - start]
            return [('cx', 1 << ctrl, 0, (1 << tq) | (1 << E)), ('zslot', 1 << ctrl, 0, sid)]
        return leaf

    def do_pui(restricted):
        b = len(batch)
        if b == 0: return
        if alg == 3:
            # correção (não está no pseudocódigo): elementos do lote com e=0 (passagem acidental anterior)
            comp = [('cx', 1 << col[l + q], 0, 1 << E) for q, w in enumerate(batch) if not (int(rows[w]) >> E) & 1]
            if comp: emit(comp); stats['comp_cx'] += len(comp)
        emit(pui(aq, k - b, k - 1, leaf_factory(k - b), restricted, anc0)); stats['pui'] += 1
        for w in batch: iterated[w] = True

    def add_element(cands_rows):
        """escolhe (j, coluna r>=l+b com bit 1) minimizando o fan-out do CMX; reetiqueta; CMX."""
        b = len(batch); T0 = addr_mask(k, aq); best = None
        cr = np.asarray(cands_rows); V = rows[cr]
        for c in range(l + b, n):
            bit = 1 << col[c]; sel = np.array([(int(x) & bit) != 0 for x in V], dtype=bool)
            if not sel.any(): continue
            fan = popcnt((V[sel] ^ (T0 | bit)) & DATA)
            t = int(np.argmin(fan)); key = (int(fan[t]), c != l + b)
            if best is None or key < best[0]: best = (key, int(cr[sel][t]), c)
        _, j, c = best
        if c != l + b: col[c], col[l + b] = col[l + b], col[c]; stats['swaps'] += 1
        v = int(rows[j]); tgt = (v ^ (T0 | (1 << col[l + b]))) & DATA
        if tgt: emit([('cx', 1 << col[l + b], 0, tgt)])
        batch.append(j); inb[j] = True

    def toffoli_branch(cand):
        b = len(batch); T0 = addr_mask(k, aq); bit = 1 << col[l + b]
        cr = np.asarray(cand); fan = popcnt(((rows[cr] | bit) ^ (T0 | bit)) & DATA)
        best = (0, int(cr[int(np.argmin(fan))]))
        j = best[1]; v = int(rows[j])
        u = next(c for c in range(l, l + b) if (v >> col[c]) & 1)
        w = batch[u - l]; diff = (v ^ int(rows[w])) & DATA
        vq = (diff & -diff).bit_length() - 1
        pos = 1 << col[u]; neg = 0
        if (v >> vq) & 1: pos |= 1 << vq
        else: neg |= 1 << vq
        emit([('tof', pos, neg, 1 << col[l + b])]); stats['tof'] += 1
        return j

    while True:
        b = len(batch)
        if alg == 1:
            if b == m:
                do_pui(False); batch = []; inb[:] = False; b = 0
            nb = np.nonzero(~inb)[0]
            if not np.any(rows[nb] & NS):
                do_pui(True); batch = []; inb[:] = False
                # correção final (generalização do passo de Malvetti et al.)
                while True:
                    out = [i for i in range(s) if int(rows[i]) & NS]
                    if not out: break
                    stats['fix'] += 1; j = out[0]; v = int(rows[j])
                    inside = {addr_of(int(rows[i]), aq) for i in range(s) if not (int(rows[i]) & NS)}
                    used = {addr_of(int(rows[i]), aq) for i in range(s)}
                    a0 = addr_of(v, aq)
                    cands = [a for a in range(1 << l) if a not in inside]
                    kp = min(cands, key=lambda a: (a in used and a != a0, pc(a ^ a0)))
                    p = ((v & NS) & -(v & NS)).bit_length() - 1
                    tgt = (v ^ (addr_mask(kp, aq) | (1 << p))) & DATA
                    if tgt: emit([('cx', 1 << p, 0, tgt)])
                    am = addr_mask(kp, aq); full = sum(1 << q for q in aq)
                    emit([('mcx', am, full & ~am, 1 << p)])
                break
            cand = nb[(rows[nb] & NS) != 0]
            hi_mask = sum(1 << col[c] for c in range(l + b, n))
            if np.any(rows[cand] & hi_mask):
                add_element(cand[(rows[cand] & hi_mask) != 0])
            else:
                j = toffoli_branch(cand); add_element([j])
            k += 1
        else:  # Algorithm 3
            if b == m or k == s:
                do_pui(True); batch = []; inb[:] = False; b = 0
                if k == s: break
            hi_mask = sum(1 << col[c] for c in range(l + b, n))
            nb = np.nonzero(~inb)[0]
            c1 = np.nonzero(rows & hi_mask)[0]
            if len(c1):
                add_element(c1)
            else:
                cand = nb[(rows[nb] & NS) != 0]
                if len(cand):
                    j = toffoli_branch(cand); add_element([j])
                else:
                    ni = [i for i in nb if not iterated[i]]
                    if not ni: raise RuntimeError('Alg3: nenhum estado não iterado')
                    ce = [i for i in ni if (int(rows[i]) >> E) & 1]
                    if not ce:
                        # fallback: X l-controlado em e no endereço de um estado não iterado com e=0
                        j0 = ni[0]; a0 = addr_of(int(rows[j0]), aq); am = addr_mask(a0, aq); full = sum(1 << q for q in aq)
                        emit([('mcx', am, full & ~am, 1 << E)]); stats['efix'] += 1
                        ce = [i for i in ni if (int(rows[i]) >> E) & 1]
                    # estados iterados com e=1 no subespaço não podem existir aqui (verificado)
                    assert not any(iterated[i] and (int(rows[i]) >> E) & 1 for i in range(s))
                    gl = [('cx', 1 << col[l + batch.index(w)], 0, 1 << col[l + b]) for w in batch if (int(rows[w]) >> E) & 1]
                    gl.append(('cx', 1 << E, 0, 1 << col[l + b])); emit(gl); stats['cxe'] += 1
                    add_element(ce)
            k += 1
    it = Iso(); it.G = G; it.rows = rows; it.signs = signs; it.l = l; it.m = m; it.aq = aq; it.col = col
    it.hits = hits; it.owner = owner; it.stats = stats; it.n = n; it.s = s; it.alg = alg; it.anc0 = anc0
    it.ok = bool(np.all((rows & ~((1 << n) - 1)) == 0) and np.all((rows & NS) == 0))
    it.f = [addr_of(int(r), aq) for r in rows]
    it.bij = len(set(it.f)) == s
    it.anc = max([((g[3]).bit_length() - 1) - n + 1 for g in G if g[0] in ('and', 'unand')] + [0])
    if alg == 3: it.anc = max(it.anc, 1)
    if any(g[0] == 'mcx' for g in G): it.anc = max(it.anc, l - 2)
    return it


def set_signs(it, need):
    """Alg.3: escolhe Z nas folhas. Sistema triangular: a passagem própria de cada estado é a última."""
    z = {}; acc = np.ones(it.s, int)
    for sid in sorted(it.hits):
        rs = it.hits[sid]; o = it.owner[sid]
        z[sid] = need[o] * acc[o]
        for r in rs: acc[r] *= z[sid]
    ok = all(acc[i] == need[i] for i in range(it.s))
    G2 = []
    for g in it.G:
        if g[0] == 'zslot':
            if z.get(g[3], 1) == -1: G2.append(('z', g[1], g[2], 0))
        else: G2.append(g)
    multi = sum(1 for rs in it.hits.values() if len(rs) > 1)
    return G2, int(multi), bool(ok)


# ---------------- dense preparation ----------------
def gr_angles(a, l, signed):
    """Grover–Rudolph: alphas[t][p] for level t (target aq[t], prefix p of t bits)."""
    a = np.asarray(a, float); out = []
    for t in range(l):
        al = np.zeros(1 << t)
        blk = 1 << (l - t)
        for p in range(1 << t):
            seg = a[p * blk:(p + 1) * blk]; h = blk // 2
            if t == l - 1 and signed:
                al[p] = 2 * math.atan2(seg[1], seg[0])
            else:
                n0 = np.linalg.norm(seg[:h]); n1 = np.linalg.norm(seg[h:])
                al[p] = 2 * math.atan2(n1, n0) if n0 + n1 > 0 else 0.0
        out.append(al)
    return out


def mottonen_gates(aq, t, alpha):
    """UCRy explícita (Möttönen et al.): target aq[t], controles aq[0..t-1]; alpha indexado pelo prefixo big-endian."""
    tq = aq[t]
    if t == 0: return [('ry', tq, float(alpha[0]))]
    N = 1 << t; g = [i ^ (i >> 1) for i in range(N)]
    Mx = np.array([[(-1) ** pc(x & g[i]) for i in range(N)] for x in range(N)], float)
    th = Mx.T @ alpha / N; G = []
    for i in range(N):
        G.append(('ry', tq, float(th[i])))
        nxt = g[(i + 1) % N]; bpos = (g[i] ^ nxt).bit_length() - 1
        cq = aq[t - 1 - bpos]
        G.append(('cx', 1 << cq, 0, 1 << tq))
    return G


def mux_gates(aq, t, alpha):
    G = []
    for p in range(1 << t):
        am = addr_mask(p, aq[:t]); full = sum(1 << q for q in aq[:t])
        G.append(('ryc', aq[t], (am, full & ~am), float(alpha[p])))
    return G


def angle_word(theta, b):
    return int(round((theta % (4 * math.pi)) / (4 * math.pi) * (1 << b))) % (1 << b)


def qrom_cost(t, words):
    """QROM por iteração unária (Babbush et al. 2018) em t bits de endereço: (Toffoli, CNOT, anc)."""
    if t == 0: return 0, 0, 0
    tof = max(2 ** t - 2, 0)
    cnot = 8 * tof + max(2 ** t - 2, 0) + sum(pc(w) for w in words)   # ANDs pareados + CX de alternância + escrita
    return tof, cnot, max(t - 1, 0)


B_BITS = 20
ADDER_CNOT = 14 * (B_BITS - 1) + B_BITS          # estimativa: somador de Gidney b bits (b-1 AND pareados + XORs)
ADDER_TOF = B_BITS - 1


# ---------------- full pipelines ----------------
def run(P, A, n, variant, order, simulate=True, rng=None):
    P = np.asarray(P, np.int64); A = np.asarray(A, float); s = len(P)
    alg = 3 if variant == 'B' else 1
    it = isometry(P, n, order, alg)
    l = it.l; aq = it.aq
    if not (it.ok and it.bij): raise RuntimeError('isometria falhou')
    amp = np.zeros(1 << l)
    for i in range(s): amp[it.f[i]] = A[i]
    c = Cost(); notes = []
    rng = rng or np.random.default_rng(0)
    if variant == 'A':
        dense = []
        for t, al in enumerate(gr_angles(amp, l, True)): dense += mottonen_gates(aq, t, al)
        Giso = it.G; conflicts, once = 0, True
        tof_dense = 0; cnot_dense_extra = 0; anc_dense = 0; n_pg = 0
    else:
        signed = False
        als = gr_angles(np.abs(amp) if variant == 'B' else np.abs(amp), l, False)
        dense = []
        for t, al in enumerate(als): dense += mux_gates(aq, t, al)
        tof_dense = 0; cnot_dense_extra = 0; anc_q = 0
        for t, al in enumerate(als):
            tt, cc, aa = qrom_cost(t, [angle_word(x, B_BITS) for x in al]); tof_dense += tt; cnot_dense_extra += cc; anc_q = max(anc_q, aa)
        n_pg = l
        # sinais aleatórios das medições MX do registrador de ângulos (um por prefixo e nível)
        sig = np.ones(1 << l, int)
        for t in range(l):
            sp_ = rng.choice([-1, 1], size=1 << t)
            for a_ in range(1 << l): sig[a_] *= sp_[a_ >> (l - t)]
        if variant == 'C':
            # nível Rz (fases ±1) via QROM em l bits + sign-fix por QROM em l-1 bits
            ph = {a_: (-1 if amp[a_] < 0 else 1) for a_ in range(1 << l)}
            words = [angle_word(math.pi if amp[a_] < 0 else 0.0, B_BITS) for a_ in range(1 << l)]
            tt, cc, aa = qrom_cost(l, words); tof_dense += tt; cnot_dense_extra += cc; anc_q = max(anc_q, aa); n_pg += 1
            sfix = max(2 ** (l - 1) - 2, 0); tof_dense += sfix; cnot_dense_extra += 9 * sfix + 2 ** (l - 1)
            dense += [('diag', ph, aq), ('diag', {a_: int(sig[a_]) for a_ in range(1 << l)}, aq),
                      ('diag', {a_: int(sig[a_]) for a_ in range(1 << l)}, aq)]   # Rz, MX, sign-fix
            Giso = it.G; conflicts, once = 0, True
        else:
            dense += [('diag', {a_: int(sig[a_]) for a_ in range(1 << l)}, aq)]  # sinais MX (não corrigidos na densa)
            need = [int(np.sign(A[i]) or 1) * int(sig[it.f[i]]) for i in range(s)]
            Giso, conflicts, once = set_signs(it, need)
        tof_dense += n_pg * 0      # rotações por gradiente de fase: b-1 Toffoli cada, excluídas (convenção do artigo)
        cnot_dense_extra += n_pg * ADDER_CNOT
        anc_dense = 2 * B_BITS + max(anc_q, B_BITS - 1)   # reg. ângulo + reg. gradiente + (QROM | carries do somador)
    nand, ntof = gate_cost(Giso, c)
    gate_cost([g for g in dense if g[0] in ('ry', 'cx')], c)
    c.andg += tof_dense; c.cx += cnot_dense_extra
    c.anc = max(it.anc + (0 if alg == 1 else 0), anc_dense)
    fid = None; clean = None
    if simulate:
        st = {0: 1.0}
        for g in dense: st = sim_gate(st, g)
        for g in reversed(Giso): st = sim_gate(st, g)
        if alg == 3: st = sim_gate(st, ('x', 0, 0, 1 << it.n))
        clean = not any((k >> n) and abs(v) > 1e-9 for k, v in st.items())
        fid = fidelity(st, P, A, n)
    # T-count: AND=4T, Toffoli não pareada=7T, rotação arbitrária ~ 3*log2(1/eps) T (eps=1e-10), gradiente: (b-1) AND por rotação
    T_ROT = math.ceil(3 * math.log2(1e10))
    if variant == 'A':
        tcount = 4 * nand + 7 * ntof + T_ROT * c.rot
    else:
        tcount = 4 * nand + 7 * ntof + 4 * tof_dense + 4 * ADDER_TOF * n_pg
    return dict(cost=c, it=it, fid=fid, clean=clean, state=(st if simulate else None), conflicts=conflicts, once=once, tcount=tcount,
                tof_iso=nand + ntof, tof_dense=tof_dense, n_pg=n_pg)


# ---------------- benchmark driver ----------------
NOTES = {
 'A': 'Alg.1 (PUI irrestritas; última restrita; correção Malvetti) + densa UCRy Möttönen com sinais no último nível',
 'B': 'Alg.3 (PUI restritas + qubit e; fases reais e sinais MX nas folhas) + densa Grover-Rudolph QROM+gradiente de fase só |c| (Tab.1 última linha, r=0)',
 'C': 'Alg.1 + densa QROM+gradiente: amplitudes, nível Rz (QROM l bits), sign-fix QROM l-1 bits (Tab.1 linha uPUI, r=0)',
}
LABEL = {'A': 'RW26 Alg.1 + UCRy', 'B': 'RW26 Alg.3 real (QROM)', 'C': 'RW26 Alg.1 genérico (QROM)'}


def orderings(P, n, ntry=12, seed=0):
    P = np.asarray(P, np.int64); w = np.array([((P >> q) & 1).sum() for q in range(n)])
    s = len(P); out = {'identidade': list(range(n)),
           'peso_desc': [int(q) for q in np.argsort(-w, kind='stable')],
           'peso_asc': [int(q) for q in np.argsort(w, kind='stable')],
           'balanceada': [int(q) for q in np.argsort(np.abs(w - s / 2), kind='stable')]}
    rng = np.random.default_rng(seed)
    for t in range(ntry): out[f'aleat{t}'] = [int(q) for q in rng.permutation(n)]
    return out


def best_run(P, A, n, variant, simulate=True):
    best = None
    for name, o in orderings(P, n).items():
        r = run(P, A, n, variant, o, simulate=False)
        key = (r['cost'].cx, r['cost'].andg)
        if best is None or key < best[0]: best = (key, name, o)
    r = run(P, A, n, variant, best[2], simulate=simulate, rng=np.random.default_rng(12345))
    r['order_name'] = best[1]
    return r


def benchmark(npz_path, Ms=(16, 32, 64, 128, 256, 512, 1024), sim_max=1024):
    import pandas as pd
    D = np.load(npz_path); rows = []
    sets = [('hub16', 'Hubbard 16 qubits', 16), ('hub20', 'Hubbard 20 qubits', 20), ('rand20', 'Aleatório 20 qubits', 20)]
    for key, lab, n in sets:
        K = D[key + '_keys']; Am = D[key + '_amps']
        for M in Ms:
            P = [int(x) for x in K[:M]]; A = np.asarray(Am[:M], float); A = A / np.linalg.norm(A)
            for v in 'ABC':
                r = best_run(P, A, n, v, simulate=(M <= sim_max)); c = r['cost']; st = r['it'].stats
                note = (f"{NOTES[v]}; l={r['it'].l}, m={r['it'].m}; ordem inicial={r['order_name']}; "
                        f"Toffoli isometria={r['tof_iso']}, Toffoli densa={r['tof_dense']}; "
                        f"SWAPs reetiquetados={st['swaps']} (com SWAP=3 CNOT: +{3*st['swaps']} CNOT); "
                        f"Toffolis de lote={st['tof']}; correções finais Malvetti={st['fix']}")
                if v == 'B':
                    note += (f"; CX de compensação de e (correção de colisões)={st['comp_cx']}, X l-controlados em e={st['efix']}, "
                             f"folhas com >1 estado={r['conflicts']}, sistema de sinais resolvido={r['once']}")
                if v in 'BC':
                    note += (f"; b={B_BITS} bits; {r['n_pg']} rotações por gradiente de fase "
                             f"(+{ADDER_TOF*r['n_pg']} Toffoli de somadores e preparo de |psi> excluídos, como no artigo); "
                             f"CNOT da parte densa é estimativa (QROM exato + somador ~{ADDER_CNOT} CNOT); anc inclui reg. ângulo+gradiente+carries")
                if v == 'A':
                    note += "; tcount: rotação arbitrária = 100 T (eps=1e-10, Ross-Selinger)"
                note += "; tcount: AND=4T (desc. por medição 0T), Toffoli não pareada=7T"
                rows.append(dict(conjunto=lab, n=n, M=M, metodo=LABEL[v], cnot=c.cx, toffoli=c.andg, rot=c.rot,
                                 anc=c.anc, tcount=r['tcount'], depth=np.nan,
                                 fidelidade=(np.nan if r['fid'] is None else r['fid']),
                                 ancillas_limpas=r['clean'], notes=note))
                print(lab, M, v, c.d(), r['fid'], r['clean'], flush=True)
    return pd.DataFrame(rows)


if __name__ == '__main__':
    import sys
    df = benchmark(sys.argv[1]); df.to_csv('rw26_benchmark.csv', index=False)
