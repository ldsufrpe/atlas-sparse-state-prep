
import sys, time, json, os, numpy as np
# [public release] path on the report author's machine removed
import qwalk_sparse_sp as qw
FA = None; FB = None  # [public release] path on the report author's machine removed
LABS_A = [("hub16", "Hubbard 16 qubits", 16), ("hub20", "Hubbard 20 qubits", 20), ("rand20", "Aleatório 20 qubits", 20)]
LABS_B = ['Hubbard 24 qubits (FCI)', 'Hubbard 32 qubits (MP1+T2²)', 'Hubbard 48 qubits (MP1+T2²)', 'Hubbard 60 qubits (MP1+T2²)', 'Aleatório 32 qubits', 'Aleatório 48 qubits', 'Aleatório 60 qubits']
def sets():
    out = []; a = np.load(FA)
    for k, lab, n in LABS_A: out.append((lab, n, a[k + "_keys"], a[k + "_amps"]))
    b = np.load(FB, allow_pickle=True)
    for lab in LABS_B: out.append((lab, int(b[lab + "|n"]), b[lab + "|keys"], b[lab + "|amps"]))
    return out
def tasks():
    T = []
    for si, (lab, n, K, Am) in enumerate(sets()):
        for M in (16, 64): 
            for mode in ("arestas", "suporte"): T.append((si, M, "GC", mode, 8, 300.0, 1))
        for mode in ("arestas", "suporte"): T.append((si, 256, "NL2", mode, 8, 600.0, 2))
        T.append((si, 1024, "NL2", "arestas", 4, 1200.0, 3))
    T.sort(key=lambda t: -(t[5] + (600 if t[1] == 1024 else 0)))
    return T
if __name__ == "__main__":
    W, NW = int(sys.argv[1]), int(sys.argv[2])
    S = sets(); TT = tasks(); os.makedirs("af2out", exist_ok=True)
    os.makedirs("af2lock", exist_ok=True)
    for idx, (si, M, var, mode, k, cap, _) in enumerate(TT):
        try: os.close(os.open("af2lock/%d" % idx, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
        except FileExistsError: continue
        lab, n, K, Am = S[si]
        P = [int(x) for x in K[:M]]; A = np.array(Am[:M], float); A /= np.linalg.norm(A)
        r = qw.greedy_affine_v(P, n, var, k=k, cap=cap, mode=mode)
        f, c = qw.verify_affine(P, A, n, r["Sp"], r["T"], r["walks"]); d = c.d()
        assert c.cx == r["best_qw"]
        row = dict(conjunto=lab, n=n, M=M, var=var, mode=mode, k=k, cap=cap, base=r["base"], total=r["total"], ntrans=len(r["T"]),
                   T=";".join("%d>%d" % ct for ct in r["T"]), sub=r["sub"], hit=r["hit"], nev=r["nev"], secs=r["secs"],
                   toffoli=d["toffoli"], rot=d["rot"], anc=d["anc"], fid=f)
        json.dump(row, open("af2out/%d.json" % idx, "w", encoding="utf8"), ensure_ascii=False)
        print(idx, lab, M, var, mode, r["base"], r["total"], r["hit"], f, flush=True)
