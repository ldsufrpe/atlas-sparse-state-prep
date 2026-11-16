
import sys, time, json, numpy as np, multiprocessing as mp
# [public release] path on the report author's machine removed
import qwalk_sparse_sp as qw
FA = None  # [public release] path on the report author's machine removed
FB = None  # [public release] path on the report author's machine removed
def sets():
    out = []
    a = np.load(FA)
    for k, lab, n in [("hub16", "Hubbard 16 qubits", 16), ("hub20", "Hubbard 20 qubits", 20), ("rand20", "Aleatório 20 qubits", 20)]:
        out.append((lab, n, a[k + "_keys"], a[k + "_amps"], [16, 32, 64, 128, 256, 512, 1024]))
    b = np.load(FB, allow_pickle=True)
    for lab in ['Hubbard 24 qubits (FCI)', 'Hubbard 32 qubits (MP1+T2²)', 'Hubbard 48 qubits (MP1+T2²)', 'Hubbard 60 qubits (MP1+T2²)', 'Aleatório 32 qubits', 'Aleatório 48 qubits', 'Aleatório 60 qubits']:
        out.append((lab, int(b[lab + "|n"]), b[lab + "|keys"], b[lab + "|amps"], [16, 64, 256, 1024]))
    return out
def task(args):
    lab, n, keys, amps, M, var = args
    P = [int(x) for x in keys[:M]]; A = np.array(amps[:M], float); A /= np.linalg.norm(A)
    t0 = time.time(); note = ""
    if var == "NL":
        res = []
        for rt in (False, True):
            w = qw.mhs_order(P, n, retarget=rt); d, f, _ = qw.run(P, A, n, w); res.append((d["cnot"], rt, d, f))
        c, rt, d, f = min(res, key=lambda r: r[0])
        note = "Alg.2 MHS Nonlinear; alvo " + ("re-escolhido entre bits diferentes (min. controlos)" if rt else "do Alg.2 (bit MHS de menor frequência)") + "; CX alt=%d" % max(r[0] for r in res)
        name = "QW MHS Nonlinear"
    elif var == "L":
        w = qw.mhs_order(P, n, linear=True); d, f, _ = qw.run(P, A, n, w); name = "QW MHS Linear"; note = "MHS Linear (grafo linear)"
    else:
        wl = qw.mhs_order(P, n, linear=True); order = qw.linear_path_from_walks(wl, M)
        wg = qw.greedy_insertion(P, n, order)
        dl, fl, _ = qw.run(P, A, n, wl); dg, fg, _ = qw.run(P, A, n, wg)
        if dg["cnot"] <= dl["cnot"]: d, f, note = dg, fg, "Alg.3 Greedy insertion (ordem inicial MHS Linear) escolhido; MHS Linear=%d" % dl["cnot"]
        else: d, f, note = dl, fl, "MHS Linear escolhido; Greedy=%d" % dg["cnot"]
        name = "QW Greedy(MHS) Combined"
    note += "; CRy reais (sem CRz/CP); propagação CX para trás; ancilas limpas (k-1 p/ k controlos); tcount=4 x AND; depth não calculada; simulado (%.0fs)" % (time.time() - t0)
    return dict(conjunto=lab, n=n, M=M, metodo=name, cnot=d["cnot"], toffoli=d["toffoli"], rot=d["rot"], anc=d["anc"],
                tcount=4 * d["toffoli"], depth=float("nan"), fidelidade=f, notes=note)
if __name__ == "__main__":
    W, NW = int(sys.argv[1]), int(sys.argv[2])
    T = []
    for lab, n, k, a, Ms in sets():
        for M in Ms:
            for var in ("NL", "L") + (("G",) if M <= 128 else ()):
                T.append((lab, n, k, a, M, var))
    T.sort(key=lambda t: -(t[4] ** (4 if t[5] == "G" else 3)) * t[1])
    import os; os.makedirs("qwout", exist_ok=True)
    for idx, t in enumerate(T):
        if idx % NW != W: continue
        r = task(t)
        json.dump(r, open("qwout/%d.json" % idx, "w", encoding="utf8"), ensure_ascii=False)
        print(idx, r["conjunto"], r["M"], r["metodo"], r["cnot"], r["fidelidade"], flush=True)
