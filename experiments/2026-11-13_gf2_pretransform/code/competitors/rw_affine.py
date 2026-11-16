"""Transformada afim gulosa (CNOTs globais) + Rupprecht & Wölk variante A (Alg.1 + UCRy, mínimo CNOT).
Circuito: prepara S' = T(S) com o método RW (mesmas amplitudes, mesma ordem) e depois aplica os CNOTs de T em ordem inversa.
CNOT total = CNOT_RW(S') + |T|. Busca gulosa: B = matriz 0/1 do suporte S'; N = B^T B; Delta[c,t] = N[c,c] - 2N[c,t];
k candidatos mais negativos (k=8; k=4 para M=1024); aceita o primeiro que reduz o custo total exato; para quando nenhum reduz.
"""
import math, time, numpy as np, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rw_sparse_sp as rw
from sparse_sp_benchmark import Cost, apply_xor_cond, fidelity

FAST_ORDERS = ('identidade', 'peso_desc', 'peso_asc', 'balanceada')


def apply_cnot(S, c, t):
    return [x ^ (1 << t) if (x >> c) & 1 else x for x in S]


def cost_A(S, n, order_names=FAST_ORDERS):
    """custo exato (CNOT, Toffoli) da variante A sobre o suporte S, mínimo sobre as ordens dadas."""
    ords = rw.orderings(S, n); best = None
    l = max(1, math.ceil(math.log2(len(S))))
    for name in order_names:
        it = rw.isometry(S, n, ords[name], 1)
        c = Cost(); rw.gate_cost(it.G, c); c.cx += 2 ** l - 2
        key = (c.cx, c.andg)
        if best is None or key < best: best = key
    return best


# [port 2026-11-13] wall-clock budget `cap` (120 s, 300 s for M=1024) replaced by a deterministic cap on
# the number of exact cost evaluations (max_evals=200, counting the initial one). The report's 40 runs used
# at most 40 evaluations and never hit the time limit (rw26_afim.csv), so the cap does not bind on them.
# `time` in the returned info is informative only.
def greedy(S, n, k, max_evals=200):
    t0 = time.time(); Sp = list(S); T = []
    best = cost_A(Sp, n)[0]; nevals = 1; hit = False
    while True:
        if nevals >= max_evals: hit = True; break   # [port 2026-11-13] deterministic cap
        Bm = np.array([[(x >> q) & 1 for q in range(n)] for x in Sp], dtype=np.int64)
        N = Bm.T @ Bm
        Dl = N.diagonal()[:, None] - 2 * N
        np.fill_diagonal(Dl, 10 ** 9)
        idx = np.argsort(Dl, axis=None, kind='stable')[:k]
        acc = False
        for f in idx:
            c, t = divmod(int(f), n)
            if Dl[c, t] >= 10 ** 9: continue
            S2 = apply_cnot(Sp, c, t); tot = cost_A(S2, n)[0] + len(T) + 1; nevals += 1
            if tot < best + len(T):
                Sp = S2; T.append((c, t)); best = tot - len(T); acc = True; break
            if nevals >= max_evals: hit = True; break   # [port 2026-11-13] deterministic cap
        if not acc or hit: break
    return Sp, T, dict(time=time.time() - t0, evals=nevals, cap_hit=hit)


def instance(args):
    lab, n, M, P, A = args
    P = [int(x) for x in P]; A = np.asarray(A, float); A = A / np.linalg.norm(A)
    k = 4 if M == 1024 else 8; cap = 200   # [port 2026-11-13] cap = max exact evaluations (was 300/120 s)
    r0 = rw.best_run(P, A, n, 'A', simulate=False)            # método completo (16 ordens) sem transformada
    Sp, T, info = greedy(P, n, k, cap)
    r1 = rw.best_run(Sp, A, n, 'A', simulate=True)            # método completo sobre S'
    used = True
    if r1['cost'].cx + len(T) >= r0['cost'].cx and T:      # transformada não compensa com o método completo
        used = False; Sp, T = list(P), []
        r1 = rw.best_run(Sp, A, n, 'A', simulate=True)
    st = r1['state']
    for (c, t) in reversed(T):
        st = apply_xor_cond(st, lambda v, c=c: (v >> c) & 1, 1 << t)
    clean = not any((v >> n) and abs(a) > 1e-9 for v, a in st.items())
    fid = fidelity(st, P, A, n)
    c = r1['cost']
    return dict(conjunto=lab, n=n, M=M, metodo='RW26 Alg.1 + UCRy + afim', cnot_sem_transf=r0['cost'].cx,
                cnot_com_transf=c.cx + len(T), cnots_transf=len(T), toffoli=c.andg, rot=c.rot, anc=c.anc,
                fidelidade=fid, ancillas_limpas=clean, toffoli_sem_transf=r0['cost'].andg,
                notes=(f"busca gulosa: k={k}, B=suporte S' (padrão), {info['evals']} avaliações exatas, {info['time']:.0f} s, "
                       f"limite de {cap} avaliações {'ATINGIDO' if info['cap_hit'] else 'não atingido'}; avaliações na busca com 4 ordens iniciais "
                       f"(identidade/peso_desc/peso_asc/balanceada), custo final com as 16 ordens (ordem={r1['order_name']}); "
                       f"Toffoli sem transf.={r0['cost'].andg}; T={T if used else '[] (descartada: não reduziu o custo com o método completo)'}; "
                       f"sem máscara X; circuito simulado: RW(S') + CNOTs de T invertidos, fidelidade vs. estado original"))


def tasks(truncation='firstM'):
    # [port 2026-11-13] Windows paths to the .npz files replaced by settings.load_support. The report
    # driver took K[:M] (= truncation 'firstM'), which is the default here.
    import _bootstrap  # noqa: F401
    from settings import DATASETS, REPORT_CONJUNTO, load_support
    out = []
    for d in DATASETS:
        for M in (16, 64, 256, 1024):
            P, A, n = load_support(d[0], M, truncation)
            out.append((REPORT_CONJUNTO[d[0]], n, M, P, A.tolist()))
    return out


def merge(nw):
    import pandas as pd, json
    res = []
    for i in range(nw): res += json.load(open(f'rw26_afim_part{i}.json', encoding='utf-8'))
    df = pd.DataFrame(res)
    order = {lab: i for i, lab in enumerate(dict.fromkeys(a[0] for a in tasks()))}
    df['_o'] = df.conjunto.map(order); df = df.sort_values(['_o', 'M']).drop(columns='_o')
    return df


if __name__ == '__main__':
    # sem multiprocessing (pipes bloqueados no sandbox): processos independentes "worker i nw"
    import json
    i, nw = int(sys.argv[2]), int(sys.argv[3])
    tk = tasks(); tk.sort(key=lambda a: -a[2] * a[1])
    res = [instance(a) for a in tk[i::nw]]
    for r in res: r['fidelidade'] = float(r['fidelidade']); r['ancillas_limpas'] = bool(r['ancillas_limpas'])
    json.dump(res, open(f'rw26_afim_part{i}.json', 'w', encoding='utf-8'), ensure_ascii=False)
