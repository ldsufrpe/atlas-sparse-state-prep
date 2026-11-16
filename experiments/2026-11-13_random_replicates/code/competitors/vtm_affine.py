"""Transformada afim gulosa (CNOTs globais) + Vilmart-Ty-Mang (variante Toffoli adaptativo = min-CNOT).

S' = T(S) com T = sequencia de CNOTs globais c->t; prepara S' com VTM (mesmas amplitudes, mesma ordem),
depois aplica os CNOTs de T em ordem reversa. CNOT total = CNOT_VTM(S') + |T|.
Busca gulosa: B = bits do suporte S' (M x n), N = B^T B, Delta[c,t] = N[c,c] - 2 N[c,t];
k candidatos mais negativos (k=8; k=4 para M=1024); avalia o custo EXATO do VTM em CNOT_{c->t}(S');
aceita o primeiro que reduz o melhor total; para quando nenhum reduz ou ao atingir o limite de tempo.
Custo exato dentro da busca: VTM com a escolha livre (pivo/ordem de colunas) que venceu em S (fixa);
no fim, refaz a busca completa das escolhas livres (2 x 9) em S' final.
Sem mascara X (o custo do VTM nao depende do peso de Hamming e o posto GF(2) e invariante a CNOTs).
"""
import time, math
import numpy as np
import vtm_sparse_sp as V

NPZ_A = V.DATA  # [port 2026-11-13] None: load() is superseded by settings.load_support (never read the .npz directly)
NPZ_B = None  # [port 2026-11-13] was a Windows path to estados_base_n_grande.npz; superseded by settings.load_support
SETS_A = [("Hubbard 16 qubits", "hub16", 16), ("Hubbard 20 qubits", "hub20", 20), ("Aleatório 20 qubits", "rand20", 20)]
SETS_B = ['Hubbard 24 qubits (FCI)', 'Hubbard 32 qubits (MP1+T2²)', 'Hubbard 48 qubits (MP1+T2²)',
          'Hubbard 60 qubits (MP1+T2²)', 'Aleatório 32 qubits', 'Aleatório 48 qubits', 'Aleatório 60 qubits']
MS = [16, 64, 256, 1024]


def load(lab, Mx):
    if lab in [s[0] for s in SETS_A]:
        tag, n = [(t, nn) for l, t, nn in SETS_A if l == lab][0]
        D = np.load(NPZ_A); k = D[tag + "_keys"][:Mx]; a = D[tag + "_amps"][:Mx].astype(float)
    else:
        D = np.load(NPZ_B); n = int(D[lab + "|n"]); k = D[lab + "|keys"][:Mx]; a = D[lab + "|amps"][:Mx].astype(float)
    return [int(x) for x in k], a / np.linalg.norm(a), n


def orders_for(keys, n_random=6, seed=0):           # identical to V.best_circuit
    rng = np.random.default_rng(seed); w = [bin(k).count("1") for k in keys]
    o = {"amp": None, "sorted": list(np.argsort(keys)), "weight": list(np.lexsort((keys, w)))}
    for r in range(n_random): o[f"rand{r}"] = list(rng.permutation(len(keys)))
    return o


def cnot_fixed(keys, a, n, choice, variant="adaptativo"):
    strat, on = choice.split("/")
    P, Wg, perm = V.build_circuit(keys, a, n, strat, orders_for(keys)[on])
    u, ad, inf = V.metrics(P, Wg, perm, n)
    return (u if variant == "unitario" else ad)["cnot"]


def apply_cx(keys, c, t):
    return [x ^ (((x >> c) & 1) << t) for x in keys]


def greedy(keys, a, n, choice, base_cost, k, cap, variant="adaptativo"):
    t0 = time.time(); T = []; S = list(keys); best = base_cost; hit = False; evals = 0
    while True:
        B = np.array([[(x >> q) & 1 for q in range(n)] for x in S], dtype=np.int64)
        N = B.T @ B; Dl = np.diag(N)[:, None] - 2 * N; np.fill_diagonal(Dl, 10 ** 9)
        flat = np.argsort(Dl, axis=None, kind="stable")[:k]
        cand = [(int(f // n), int(f % n)) for f in flat if Dl.flat[f] < 0]
        acc = False
        for c, t in cand:
            if cap is not None and evals >= cap: hit = True; break  # [port 2026-11-13] cap = max. exact evaluations (was seconds of wall clock)
            S2 = apply_cx(S, c, t)
            if len(set(S2)) != len(S2): continue
            cost = cnot_fixed(S2, a, n, choice, variant) + len(T) + 1; evals += 1
            if cost < best:
                best = cost; S = S2; T.append((c, t)); acc = True; break
        if hit or not acc: break
    return S, T, best, hit, evals, time.time() - t0


def instance(args):
    lab, Mx = args[:2]; variant = args[2] if len(args) > 2 else "adaptativo"
    ref = V.load_ref(); keys, a, n = load(lab, Mx); rng = np.random.default_rng(7)
    t0 = time.time()
    u0, ad0, inf0, P0, W0, pm0, choice0 = V.best_circuit(keys, a, n)
    k = 4 if Mx >= 1024 else 8; cap = None  # [port 2026-11-13] was 300 s (M>=1024) / 120 s wall clock; no deterministic cap needed (driver of record is the experiment driver)
    if variant == "unitario": ad0 = u0
    S, T, gbest, hit, evals, tg = greedy(keys, a, n, choice0, ad0["cnot"], k, cap, variant)
    # full free-choice search on final S'
    u1, ad1, inf1, P1, W1, pm1, choice1 = V.best_circuit(S, a, n)
    if variant == "unitario": ad1 = u1
    tot = ad1["cnot"] + len(T)
    if T and tot >= ad0["cnot"]:              # transform did not pay after re-search: keep none
        S, T = list(keys), []; u1, ad1, inf1, P1, W1, pm1, choice1 = u0, ad0, inf0, P0, W0, pm0, choice0
        tot = ad0["cnot"]
    perm_full = pm1 + [("cx", c, t) for (c, t) in reversed(T)]
    fids = []; junk = 0.0
    for o in ((None,) if variant == "unitario" else (0, 1, "r")):
        st = V.simulate(ref, W1, perm_full, adaptive_outcome=o, rng=rng)
        f, j = V.check(ref, st, keys, a, n); fids.append(f); junk = max(junk, j)
    fid = min(fids)
    vdesc = ("VTM variante UNITARIA (sem medicao/feed-forward; CCX = 6 CNOT, 4 T)" if variant == "unitario" else "VTM variante Toffoli adaptativo (min-CNOT)")
    notes = (f"{vdesc}; escolha livre sem transf={choice0}, com transf={choice1}; "
             f"B = suporte S' (padrao); k={k}; limite {cap}s {'ATINGIDO' if hit else 'nao atingido'} "
             f"(busca {tg:.0f}s, {evals} avaliacoes exatas); |T|={len(T)}; rank(M)={inf1['rank']}; "
             f"CNOT(VTM em S')={ad1['cnot']}; " + ("CCX unitarios (simulados como CCX)" if variant == "unitario" else "CCX->H+medicao+CZ classico (1 CNOT pior caso, 0 Toffoli); simulado com resultados de medicao 0,1,aleatorio (fid min)") + f"; simulado contra o estado ORIGINAL; lixo ancillas={junk:.1e}; "
             f"T={T}")
    return dict(conjunto=lab, n=n, M=Mx, metodo=("Vilmart-Ty-Mang (unitario) + afim" if variant == "unitario" else "Vilmart-Ty-Mang (Toffoli adaptativo) + afim"),
                cnot_sem_transf=ad0["cnot"], cnot_com_transf=tot, cnots_transf=len(T), toffoli=(inf1["nccx"] if variant == "unitario" else 0),
                rot=ad1["rot"], anc=ad1["anc"], fidelidade=fid, notes=notes,
                _toffoli_unitario=inf1["nccx"], _time=time.time() - t0, _hit=hit)


def all_jobs():
    return [(l, m) for l in [s[0] for s in SETS_A] + SETS_B for m in MS]


if __name__ == "__main__":
    import pandas as pd
    from concurrent.futures import ProcessPoolExecutor
    jobs = sorted(all_jobs(), key=lambda j: -j[1])
    with ProcessPoolExecutor(max_workers=20) as ex:
        res = list(ex.map(instance, jobs))
    df = pd.DataFrame(res)
    df.to_csv("vtm_afim_raw.csv", index=False)
