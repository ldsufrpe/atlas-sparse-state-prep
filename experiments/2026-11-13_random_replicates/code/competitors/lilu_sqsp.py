"""Li & Luo, 'Nearly Optimal Circuit Size for Sparse Quantum State Preparation' (arXiv:2406.16142v2, ICALP 2025).

Implementa:
  * Algoritmo 1 / Teorema 1 (=Thm 14) sem ancilas, com o Lema 8/12 (permutacao esparsa por grupos de m transposicoes).
  * Algoritmo 2 / Teorema 19 (com ancilas): Lema 9 (= Alg. 3, codificacao (n,r)-unaria) + Lema 18 (= Alg. 4, unario->binario).
  * Cota inferior do Teorema 21 (=Thm 6) na forma explicita da contagem (Eq. 22).
Simulador esparso e modelo de custo reutilizados de sparse_sp_benchmark.py (nao modificados).
Portas registadas explicitamente: ('x',q) ('cx',c,t) ('mcx',pos,neg,t) ('ry',t,theta,condpos,condneg).
"""
import math, random, numpy as np
from sparse_sp_benchmark import Cost, apply_xor_cond, apply_ry_cond, fidelity

pc = lambda x: bin(int(x)).count('1')

# ---------------------------------------------------------------- simulacao de portas
def sim(st, gates):
    for g in gates:
        if g[0] == 'x':
            b = 1 << g[1]; st = {k ^ b: v for k, v in st.items()}
        elif g[0] == 'cx':
            c, t = 1 << g[1], 1 << g[2]; st = {(k ^ t if k & c else k): v for k, v in st.items()}
        elif g[0] == 'mcx':
            pm = sum(1 << q for q in g[1]); nm = sum(1 << q for q in g[2]); t = 1 << g[3]
            st = apply_xor_cond(st, lambda k: (k & pm) == pm and (k & nm) == 0, t)
        elif g[0] == 'ry':
            _, t, th, P, N = g; pm = sum(1 << q for q in P); nm = sum(1 << q for q in N)
            st = apply_ry_cond(st, lambda k: (k & pm) == pm and (k & nm) == 0, t, th)
    return st

# ---------------------------------------------------------------- custo
def ancfree_tof(k, free):
    """No. de Toffolis (3 qubits) de uma C^k X sem ancilas limpas (Barenco et al. 1995):
    Lema 7.2 (k-2 ancilas sujas): 4(k-2); Lema 7.3 (1 qubit sujo): divide em 2 C^{k1}X + 2 C^{k2+1}X."""
    if k <= 1: return 0
    if k == 2: return 1
    if free >= k - 2: return 4 * (k - 2)
    if free < 1: return None
    k1 = (k + 1) // 2; k2 = k - k1
    a = ancfree_tof(k1, k2 + 1 + free - 1); b = ancfree_tof(k2 + 1, k1 + free - 1)
    if a is None or b is None: return None
    return 2 * a + 2 * b

def cost_gates(gates, nq, ancfree=False):
    """Modelo uniforme (Cost de sparse_sp_benchmark) ou sem ancilas (Toffoli=6 CNOT, Barenco 7.2/7.3)."""
    c = Cost(); c.anc = 0; tof_af = 0; size = 0
    for g in gates:
        if g[0] == 'x': size += 1; continue
        if g[0] == 'cx': c.cx += 1; size += 1; continue
        if g[0] == 'mcx':
            k = len(g[1]) + len(g[2])
            if not ancfree: c.mcx(k)
            else:
                if k == 1: c.cx += 1; size += 1
                else:
                    t = ancfree_tof(k, nq - k - 1)
                    if t is None: return None
                    c.cx += 6 * t; c.andg += t; size += 16 * t   # Toffoli = 6 CNOT + 10 1q (artigo, ref [41])
                size += 2 * len(g[2])                            # X de polaridade
            continue
        if g[0] == 'ry':
            k = len(g[3]) + len(g[4])
            if k == 0: c.rot += 1; size += 1
            else: c.mcry(k)
    return c, size

# ---------------------------------------------------------------- Mottonen (C1: estado denso em L qubits)
def dense_prep(vec, L):
    """Arvore de Ry uniformemente controladas (Mottonen et al. 2004) para amplitudes reais.
    Custo: CNOT = 2^L-2, rot = 2^L-1 (multiplexor com k controlos = 2^k CNOT + 2^k Ry).
    Simulado como o conjunto equivalente de Ry com controlos completos."""
    gates = []; v = np.asarray(vec, float)
    norms = [v]
    for lev in range(L):  # norms[l] tem tamanho 2^(L-l)
        x = norms[-1].reshape(-1, 2); norms.append(np.sqrt((x ** 2).sum(1)))
    # norms[L] = [1]; descer: qubit mais significativo (L-1) primeiro
    for lev in range(L):  # lev=0 -> qubit L-1 sem controlos
        q = L - 1 - lev; parent = norms[L - lev]; child = norms[L - lev - 1].reshape(-1, 2)
        for pfx in range(len(parent)):
            a0, a1 = child[pfx]
            if lev < L - 1 or True:
                th = 2 * math.atan2(a1, a0)
            if abs(th) < 1e-15: continue
            P = [L - lev + i for i in range(lev) if (pfx >> i) & 1]
            N = [L - lev + i for i in range(lev) if not (pfx >> i) & 1]
            gates.append(('ry', q, th, P, N))
    cnot = (2 ** L - 2) if L >= 2 else 0
    rot = 2 ** L - 1
    return gates, cnot, rot

# ---------------------------------------------------------------- Lema 12: um grupo sigma_i de m transposicoes
def group_circuit(rows, n, rng=None, tries=1):
    """rows = [x0,x1,...,x_{2m-1}] (transposicoes (x0,x1),(x2,x3),...). Passos 2a,2b,2c da prova do Lema 12.
    Devolve lista de portas de sigma_{i,1}; sigma_{i,2}; inverso de sigma_{i,1}."""
    m2 = len(rows); b = int(math.log2(m2)); assert 1 << b == m2
    best = None
    for tr in range(tries):
        R = list(rows)
        if tr > 0:  # escolhas livres: ordem dos pares e ordem dentro de cada par
            pairs = [(R[2 * i], R[2 * i + 1]) for i in range(m2 // 2)]; rng.shuffle(pairs)
            R = [z for p in pairs for z in (p if rng.random() < .5 else p[::-1])]
        g = []; A = list(R)
        # (i) colunas identicas nao nulas -> CNOT (<= n-l)
        cols = {}
        for col in range(n):
            pat = tuple((x >> col) & 1 for x in A)
            if not any(pat): continue
            if pat in cols:
                j = cols[pat]; g.append(('cx', j, col)); A = [x ^ (((x >> j) & 1) << col) for x in A]
            else: cols[pat] = col
        C = list(cols.values())                   # l colunas nao nulas distintas (troca SWAP por re-rotulacao)
        if tr > 0: rng.shuffle(C)
        idx = C[:b]; nonidx_set = set(range(n)) - set(idx)
        spare = C[b] if len(C) > b else min(nonidx_set)
        Tm = lambda j: sum(1 << idx[p] for p in range(b) if (j >> p) & 1)
        idxmask = sum(1 << q for q in idx)
        # linha 0 -> X
        for q in range(n):
            if (A[0] >> q) & 1: g.append(('x', q))
        a0 = A[0]; A = [x ^ a0 for x in A]        # efeito das X em todas as linhas
        for j in range(1, m2):
            rj = A[j]; tj = Tm(j)
            if rj & ~idxmask == 0:                 # caso 2
                ctr = [q for q in idx if (rj >> q) & 1]
                g.append(('mcx', ctr, [], spare)); pm = rj
                A = [(x ^ (1 << spare)) if (x & pm) == pm else x for x in A]
                rj = A[j]
            k = min(q for q in range(n) if q not in idx and (rj >> q) & 1)
            diff = (rj ^ tj) & ~(1 << k)
            for q in range(n):
                if (diff >> q) & 1:
                    g.append(('cx', k, q)); A = [x ^ (1 << q) if (x >> k) & 1 else x for x in A]
            ctr = [q for q in idx if (tj >> q) & 1]
            g.append(('mcx', ctr, [], k)); pm = tj
            A = [(x ^ (1 << k)) if (x & pm) == pm else x for x in A]
            assert A[j] == tj
        assert all(A[j] == Tm(j) for j in range(m2)), "sigma_{i,1} falhou"
        s2 = [('mcx', [], sorted(nonidx_set), idx[0])]
        full = g + s2 + g[::-1]
        cst = cost_gates(full, n)[0].cx
        if best is None or cst < best[0]: best = (cst, full)
    return best[1]

def split_groups(t, m):
    """Passo 1 do Lema 12: floor(t/m) grupos de m + decomposicao binaria do resto (potencias de 2)."""
    sizes = [m] * (t // m); r = t % m; p = 1
    while r:
        if r & 1: sizes.append(p)
        r >>= 1; p <<= 1
    return sizes

def alg1(P, A, n, m, tries=1, seed=0, pairing='sorted', pad1=False):
    """Algoritmo 1 (Teorema 1/14). Devolve (portas, cnot_C1, rot_C1, L)."""
    d = len(P); L = max(1, math.ceil(math.log2(d)))
    S = set(int(p) for p in P)
    free = [k for k in range(d) if k not in S]
    big = [i for i, p in enumerate(P) if p >= d]
    if pairing == 'sorted': big = sorted(big, key=lambda i: int(P[i]))
    pos = {}; trans = []
    fi = 0
    for i, p in enumerate(P):
        if p < d: pos[i] = int(p)
    for i in big:
        k = free[fi]; fi += 1; pos[i] = k; trans.append((k, int(P[i])))
    vec = np.zeros(2 ** L)
    for i in range(d): vec[pos[i]] = A[i]
    g1, cn1, rot1 = dense_prep(vec, L)
    rng = random.Random(seed); gates = []
    t0 = 0
    for sz in split_groups(len(trans), m):
        grp = trans[t0:t0 + sz]; t0 += sz
        if pad1 and len(grp) == 1:
            # prova do Thm 14: completar com uma transposicao irrelevante (i,j fora do suporte e de {0..d-1})
            k0, q0 = grp[0]; bad = S | set(range(d)) | {k for k, _ in trans}
            for s1 in range(n):
                y = q0 ^ (1 << s1)
                cand = [y ^ (1 << s2) for s2 in range(n) if s2 != s1]
                ok = [z for z in cand if y not in bad and z not in bad]
                if ok: grp = grp + [(y, ok[0])]; break
        rows = [z for tp in grp for z in tp]
        gates += group_circuit(rows, n, rng, tries)
    return g1, gates, cn1, rot1

def alg1_cost(P, A, n, m, ancfree=False, **kw):
    g1, g2, cn1, rot1 = alg1(P, A, n, m, pad1=ancfree, **kw)
    r = cost_gates(g2, n, ancfree)
    if r is None: return None
    c, size = r
    c.cx += cn1; c.rot += rot1; size += cn1 + rot1
    return c, size, (g1, g2)

# ---------------------------------------------------------------- Algoritmo 2 (Teorema 19): Lemas 9 e 18
def alg2(P, A, n, r, prune=True, order='greedy'):
    """Registos: R = qubits 0..n-1 (saida); M_j (2^{r_j} qubits cada) acima; ancila a no topo.
    Blocos de r bits (ultimo bloco menor se r nao divide n, Remark 16)."""
    blocks = [(s, min(s + r, n)) for s in range(0, n, r)]
    Mbase = []; off = n
    for (s, e) in blocks: Mbase.append(off); off += 1 << (e - s)
    a = off; nq = off + 1
    val = lambda x, j: (x >> blocks[j][0]) & ((1 << (blocks[j][1] - blocks[j][0])) - 1)
    enc = lambda x: [Mbase[j] + val(x, j) for j in range(len(blocks))]
    d = len(P); idx = list(range(d))
    if order == 'greedy':   # ordem livre do laco de Alg. 3: vizinho mais proximo em no. de blocos diferentes
        left = set(range(1, d)); o = [0]
        while left:
            cur = enc(int(P[o[-1]]))
            j = min(left, key=lambda i: sum(u != v for u, v in zip(cur, enc(int(P[i])))))
            o.append(j); left.remove(j)
        idx = o
    g = [('x', a)]; rem = 1.0; prev = None
    for t, i in enumerate(idx):
        e = enc(int(P[i])); last = (t == d - 1)
        # passo 3 (fundido com passo 5 da iteracao anterior: CNOTs iguais cancelam-se)
        tg = e if prev is None else sorted(set(prev) ^ set(e))
        for q in tg: g.append(('cx', a, q))
        # passo 4: G(alpha,beta) = A X A^dagger controlada pelos n/r qubits de e (uma C^{n/r}X + 2 Ry)
        al = float(A[i]); beta = math.sqrt(max(rem, 0.0)); r2 = math.sqrt(max(rem - al * al, 0.0)) if not last else 0.0
        gam = math.atan2(r2 / beta, al / beta)       # Ry(gam) X Ry(-gam) = Ry(2gam)X : |1> -> cos(gam)|0> + sin(gam)|1>
        g.append(('ry', a, -gam, [], [])); g.append(('mcx', e, [], a)); g.append(('ry', a, gam, [], []))
        rem = r2 * r2; prev = e
        # passo 5 omitido na ultima iteracao (ramo a=1 tem amplitude 0)
    if prev is not None and not math.isclose(rem, 0.0, abs_tol=1e-12): raise RuntimeError
    step2 = len(g)
    # passo 3 de Alg. 2 = Lema 18 (Alg. 4) em cada bloco; valor 0 processado por ULTIMO (ver notas)
    used = [set(val(int(p), j) for p in P) for j in range(len(blocks))]
    for j, (s, e_) in enumerate(blocks):
        w = e_ - s; Rq = list(range(s, e_))
        vals = [v for v in range(1, 1 << w)] + [0]
        for v in vals:
            if prune and v not in used[j]: continue
            mq = Mbase[j] + v
            for b_ in range(w):
                if (v >> b_) & 1: g.append(('cx', mq, Rq[b_]))
            g.append(('mcx', [Rq[b_] for b_ in range(w) if (v >> b_) & 1], [Rq[b_] for b_ in range(w) if not (v >> b_) & 1], mq))
    return g, nq, a, Mbase, blocks, step2

def alg2_cost(gates, nq, n, step2, Mbase, blocks):
    c, size = cost_gates(gates, nq)
    Mq = nq - 1 - n
    # ancilas limpas exigidas pelas C^kX do modelo uniforme: no passo 2 vem do registo R (n qubits a |0>);
    # no passo 3: ancila a + qubits M ja limpos. Conta ancilas extra se faltarem.
    extra = 0
    usedM = set(q for g_ in gates[:step2] if g_[0] == 'mcx' for q in g_[1])
    clean = 1 + Mq - len(usedM)                 # ancila a + qubits M nunca usados
    for g_ in gates[step2:]:
        if g_[0] == 'mcx':
            k = len(g_[1]) + len(g_[2]); extra = max(extra, (k - 1) - clean)
            if g_[3] in usedM: clean += 1
    k2 = max([len(g_[1]) for g_ in gates[:step2] if g_[0] == 'mcx'] + [1])
    extra = max(extra, (k2 - 1) - n, 0)
    c.anc = Mq + 1 + extra
    return c, size

# ---------------------------------------------------------------- Cota inferior do Teorema 21 (Eq. 22)
def lb_thm21(n, d, m, c=10.0):
    """T >= log2|D_d| / log2((m+n)^2 (6pi/delta + 2)), |D_d| >= (2^n/d)^d, delta = sqrt(1/(4 c^2 d^3 n^2)).
    Tambem T >= d (dimensionalidade) e T >= n. c: constante de T <= c d n (nao explicita no artigo)."""
    delta = math.sqrt(1.0 / (4 * c * c * d ** 3 * n * n))
    cnt = d * (n - math.log2(d)) / math.log2((m + n) ** 2 * (6 * math.pi / delta + 2))
    return max(cnt, d, n), cnt


# ---------------------------------------------------------------- benchmark
NPZ = None  # [public release] path on the report author's machine removed
SETS = [("hub16", 16, "Hubbard 16 qubits"), ("hub20", 20, "Hubbard 20 qubits"), ("rand20", 20, "Aleatório 20 qubits")]
MS = [16, 32, 64, 128, 256, 512, 1024]

def best_alg1(P, A, n, ancfree, tries=8):
    best = None
    for pairing in ("sorted", "input"):
        for m in [2 ** e for e in range(0, 9) if 2 ** e <= len(P)]:
            r = alg1_cost(P, A, n, m, ancfree=ancfree, pairing=pairing, tries=tries, seed=1)
            if r is None: continue
            if best is None or r[0].cx < best[0].cx: best = (r[0], r[1], r[2], m, pairing)
    return best

def run(npz=NPZ, Ms=MS, sim_max=1024):
    import pandas as pd
    D = np.load(npz); rows = []
    for key, n, lab in SETS:
        for M in Ms:
            P = D[key + "_keys"][:M].astype(np.int64); A = D[key + "_amps"][:M].astype(float); A = A / np.linalg.norm(A)
            for af in (False, True):
                c, size, (g1, g2), m, pairing = best_alg1(P, A, n, af)
                f = fidelity(sim({0: 1.0}, g1 + g2), P, A, n) if M <= sim_max else float("nan")
                d = c.d()
                if af:
                    name = "Li-Luo Alg.1 (Thm 1) sem ancila"; anc = 0
                    note = (f"m={m} transposicoes/grupo (varrido 2..256), emparelhamento={pairing}; C^kX sem ancila limpa via Barenco 7.2/7.3 "
                            f"(ancilas sujas = qubits ociosos), todas as Toffoli = 6 CNOT; grupos de 1 transposicao completados com 1 transposicao irrelevante (prova do Thm 14), pois C^(n-1)X sem qubit livre nao tem decomposicao Barenco; tamanho(portas elementares)={size}")
                else:
                    name = "Li-Luo Alg.1 (Thm 1) modelo uniforme"; anc = d["anc"]
                    note = (f"m={m} transposicoes/grupo (varrido 1..256), emparelhamento={pairing}; C^kX = 8(k-1)+1 CNOT exige k-1 ancilas limpas "
                            f"(anc = max k-1, dominado por sigma_i,2); SWAP substituido por re-rotulacao (0 CNOT); C1 = Mottonen {2**max(1,math.ceil(math.log2(M)))}-dim")
                rows.append(dict(conjunto=lab, n=n, M=M, metodo=name, cnot=d["cnot"], toffoli=d["toffoli"], rot=d["rot"], anc=anc,
                                 tcount=None, depth=None, fidelidade=f, notes=note))
            for r in (1, 2, 4):
                g, nq, a, Mb, bl, s2 = alg2(P, A, n, r, prune=True)
                c, size = alg2_cost(g, nq, n, s2, Mb, bl)
                gl, nql, _, Mbl, bll, s2l = alg2(P, A, n, r, prune=False)
                cl, _ = alg2_cost(gl, nql, n, s2l, Mbl, bll)
                f = fidelity(sim({0: 1.0}, g), P, A, n) if M <= sim_max else float("nan")
                d = c.d()
                rows.append(dict(conjunto=lab, n=n, M=M, metodo=f"Li-Luo Alg.2 (Thm 19) r={r}", cnot=d["cnot"], toffoli=d["toffoli"], rot=d["rot"],
                                 anc=d["anc"], tcount=None, depth=None, fidelidade=f,
                                 notes=(f"registo M = sum 2^r_j = {nq-1-n} qubits + 1 ancila (Lema 9); controlo G = A.C^(n/r)X.A^dag; "
                                        f"CNOTs do passo 3/5 fundidos entre iteracoes, ordem gulosa; Lema 18 com valor 0 por ultimo; "
                                        f"portas mortas (valores ausentes) podadas - literal: cnot={cl.cx}, toffoli={cl.andg}")))
            for mm, tag in ((0, "m=0"), (n, "m=n"), (2 * n, "m=2n")):
                lb, cnt = lb_thm21(n, M, mm, c=10.0)
                rows.append(dict(conjunto=lab, n=n, M=M, metodo=f"Li-Luo cota inferior Thm 21 ({tag})", cnot=None, toffoli=None, rot=None, anc=mm,
                                 tcount=None, depth=None, fidelidade=None,
                                 notes=(f"cota (portas elementares, NAO CNOT) = max(contagem,d,n) = {lb:.1f}; contagem Eq.22 = {cnt:.1f} com c=10 em T<=cdn; "
                                        f"expressoes sem constante: nd/log2(n+m)+n = {n*M/math.log2(n+mm)+n:.1f}; nd/log2(nd)+n = {n*M/math.log2(n*M)+n:.1f}")))
            print(lab, M, "ok", flush=True)
    return pd.DataFrame(rows)

if __name__ == "__main__":
    df = run(); df.to_csv("lilu_benchmark.csv", index=False); print(df.fidelidade.min())
