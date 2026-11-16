import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lll_sqsp as L
from multiprocessing import Pool

SETS = [('hub16', 16, 'Hubbard 16 qubits'), ('hub20', 20, 'Hubbard 20 qubits'), ('rand20', 20, 'Aleatório 20 qubits')]
MS = [16, 32, 64, 128, 256, 512, 1024]

def task(arg):
    name, n, label, M, mfac = arg
    m = mfac * n
    P, A = L.dataset(name, M)
    cands = []
    for r in [x for x in range(1, n + 1) if n % x == 0]:
        if (n // r) * (1 << r) > m: continue
        k = 1
        while k <= M and math.ceil(math.log2(M)) + k + (n // r) * (1 << r) <= m:
            ws = sorted({min(k, 1 << e) for e in range(0, 12)}, reverse=True)
            for w in ws:
                prep, B = L.build(P, A, n, r, k, w)
                if B.peak <= m:
                    c, ex = L.costs(prep, B); dp, dpp = L.depth(prep, B)
                    cands.append(dict(r=r, k=k, w=w, cnot=c.cx, toffoli=c.andg, rot=c.rot, anc=c.anc,
                                      depth=dp, depth_prep=dpp, **ex))
                    break
            k *= 2
    out = []
    if not cands: return out
    bd = min(cands, key=lambda z: (z['depth'], z['cnot']))
    bc = min(cands, key=lambda z: (z['cnot'], z['depth']))
    for tag, z in [('min-profundidade', bd), ('min-CNOT', bc)]:
        prep, B = L.build(P, A, n, z['r'], z['k'], z['w'])
        fid, clean = L.simulate(P, A, n, prep, B)
        out.append(dict(conjunto=label, n=n, M=M, m=m, mfac=mfac, criterio=tag, fid=float(fid), clean=bool(clean),
                        ncand=len(cands), **z))
    return out

if __name__ == '__main__':
    args = [(nm, n, lb, M, f) for nm, n, lb in SETS for M in MS for f in (6, 12)]
    i, N = int(sys.argv[1]), int(sys.argv[2])
    rows = [r for a in args[i::N] for r in task(a)]
    json.dump(rows, open(f'lll_raw_{i}.json', 'w'), ensure_ascii=False, indent=0)
