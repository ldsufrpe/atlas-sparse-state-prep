import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import lll_sqsp as L

DATA = None  # [public release] path on the report author's machine removed
LABELS = ['Hubbard 24 qubits (FCI)', 'Hubbard 32 qubits (MP1+T2²)', 'Hubbard 48 qubits (MP1+T2²)', 'Hubbard 60 qubits (MP1+T2²)',
          'Aleatório 32 qubits', 'Aleatório 48 qubits', 'Aleatório 60 qubits']
MS = [16, 64, 256, 1024]

def load(label, M):
    D = np.load(DATA)
    n = int(D[label + '|n'])
    keys = [int(x) for x in D[label + '|keys'][:M]]          # inteiros Python (sem overflow)
    a = np.array(D[label + '|amps'][:M], float); a /= np.linalg.norm(a)
    assert len(set(keys)) == M and all(0 <= k < (1 << n) for k in keys)
    return n, keys, a

def task(arg):
    label, M, mfac = arg
    n, P, A = load(label, M); m = mfac * n
    best = None
    for r in [x for x in range(1, n + 1) if n % x == 0]:
        if (n // r) * (1 << r) > m: continue
        k = 1
        while k <= M and math.ceil(math.log2(M)) + k + (n // r) * (1 << r) <= m:
            for w in sorted({min(k, 1 << e) for e in range(12)}, reverse=True):
                prep, B = L.build(P, A, n, r, k, w)
                if B.peak <= m:
                    c, ex = L.costs(prep, B)
                    key = (c.cx, None)
                    if best is None or c.cx < best[0]['cnot'] or (c.cx == best[0]['cnot'] and False):
                        dp, dpp = L.depth(prep, B)
                        best = (dict(r=r, k=k, w=w, cnot=c.cx, toffoli=c.andg, rot=c.rot, anc=c.anc, depth=dp,
                                     depth_prep=dpp, **ex), None)
                    elif c.cx == best[0]['cnot']:
                        dp, dpp = L.depth(prep, B)
                        if dp < best[0]['depth']:
                            best = (dict(r=r, k=k, w=w, cnot=c.cx, toffoli=c.andg, rot=c.rot, anc=c.anc, depth=dp,
                                         depth_prep=dpp, **ex), None)
                    break
            k *= 2
    z = best[0]
    prep, B = L.build(P, A, n, z['r'], z['k'], z['w'])
    fid, clean = L.simulate(P, A, n, prep, B)
    return dict(conjunto=label, n=n, M=M, m=m, mfac=mfac, fid=float(fid), clean=bool(clean), **z)

if __name__ == '__main__':
    args = [(lb, M, f) for lb in LABELS for M in MS for f in (6, 12)]
    i, N = int(sys.argv[1]), int(sys.argv[2])
    rows = [task(a) for a in args[i::N]]
    json.dump(rows, open(f'lllbig_raw_{i}.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=0)
