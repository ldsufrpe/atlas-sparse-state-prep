"""Li & Luo (arXiv:2406.16142) em n grande (24..60 qubits). Reutiliza lilu_sqsp.py (Alg.1/Thm 1 e Alg.2/Thm 19).
Variantes: (1) Alg.1 modelo uniforme (m varrido); (2) Alg.2 com r de menor CNOT (r varrido 2..6).
Todos os registos usam inteiros Python (sem overflow de int64)."""
import math, numpy as np, pandas as pd, time
import lilu_sqsp as L
from sparse_sp_benchmark import fidelity

NPZ = None  # [public release] path on the report author's machine removed
LABS = ['Hubbard 24 qubits (FCI)', 'Hubbard 32 qubits (MP1+T2²)', 'Hubbard 48 qubits (MP1+T2²)', 'Hubbard 60 qubits (MP1+T2²)',
        'Aleatório 32 qubits', 'Aleatório 48 qubits', 'Aleatório 60 qubits']
MS = [16, 64, 256, 1024]

def run(sim_max=1024, tries=8, rs=(2, 3, 4, 5, 6)):
    D = np.load(NPZ); rows = []
    for lab in LABS:
        n = int(D[lab + '|n'])
        for M in MS:
            P = [int(x) for x in D[lab + '|keys'][:M]]; A = D[lab + '|amps'][:M].astype(float); A = A / np.linalg.norm(A)
            assert len(set(P)) == M and max(P) < (1 << n)
            # Alg.1, modelo uniforme
            best = None
            for pairing in ("sorted", "input"):
                for m in [2 ** e for e in range(0, 9) if 2 ** e <= M]:
                    r = L.alg1_cost(P, A, n, m, ancfree=False, pairing=pairing, tries=tries, seed=1)
                    if best is None or r[0].cx < best[0].cx: best = (r[0], r[2], m, pairing)
            c, (g1, g2), m, pairing = best; d = c.d()
            f = fidelity(L.sim({0: 1.0}, g1 + g2), P, A, n) if M <= sim_max else float('nan')
            rows.append(dict(conjunto=lab, n=n, M=M, metodo="Li-Luo Alg.1 (Thm 1) modelo uniforme", cnot=d['cnot'], toffoli=d['toffoli'],
                             rot=d['rot'], anc=d['anc'], tcount=None, depth=None, fidelidade=f,
                             notes=(f"m={m} transposicoes/grupo (varrido 1..256), emparelhamento={pairing}; C^kX = 8(k-1)+1 CNOT exige k-1 ancilas limpas "
                                    f"(anc = max k-1, dominado por sigma_i,2 com n-log2(2m) controlos); SWAP -> re-rotulacao; C1 = Mottonen")))
            # Alg.2, melhor r
            best = None
            for r in rs:
                g, nq, a, Mb, bl, s2 = L.alg2(P, A, n, r, prune=True)
                c, size = L.alg2_cost(g, nq, n, s2, Mb, bl)
                if best is None or c.cx < best[0].cx: best = (c, g, nq, r)
            c, g, nq, r = best; d = c.d()
            f = fidelity(L.sim({0: 1.0}, g), P, A, n) if M <= sim_max else float('nan')
            rows.append(dict(conjunto=lab, n=n, M=M, metodo="Li-Luo Alg.2 (Thm 19) melhor r", cnot=d['cnot'], toffoli=d['toffoli'], rot=d['rot'],
                             anc=d['anc'], tcount=None, depth=None, fidelidade=f,
                             notes=(f"r={r} (varrido {rs[0]}..{rs[-1]}); registo M = {nq-1-n} qubits + 1 ancila (Lema 9) + extra p/ C^rX; "
                                    f"G = A.C^(n/r)X.A^dag; CNOTs dos passos 3/5 fundidos, ordem gulosa; Lema 18 com valor 0 por ultimo; portas mortas podadas")))
            print(lab, M, rows[-2]['cnot'], rows[-1]['cnot'], rows[-2]['fidelidade'], rows[-1]['fidelidade'], flush=True)
    return pd.DataFrame(rows)

if __name__ == "__main__":
    df = run(); df.to_csv("lilu_benchmark_n_grande.csv", index=False)
