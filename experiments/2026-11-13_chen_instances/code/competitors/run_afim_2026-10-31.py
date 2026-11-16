
import sys, time, json, os, numpy as np
# [public release] path on the report author's machine removed
import qwalk_sparse_sp as qw
FA = None; FB = None  # [public release] path on the report author's machine removed
def sets():
    out = []; a = np.load(FA)
    for k, lab, n in [("hub16", "Hubbard 16 qubits", 16), ("hub20", "Hubbard 20 qubits", 20), ("rand20", "Aleatório 20 qubits", 20)]:
        out.append((lab, n, a[k + "_keys"], a[k + "_amps"]))
    b = np.load(FB, allow_pickle=True)
    for lab in ['Hubbard 24 qubits (FCI)', 'Hubbard 32 qubits (MP1+T2²)', 'Hubbard 48 qubits (MP1+T2²)', 'Hubbard 60 qubits (MP1+T2²)', 'Aleatório 32 qubits', 'Aleatório 48 qubits', 'Aleatório 60 qubits']:
        out.append((lab, int(b[lab + "|n"]), b[lab + "|keys"], b[lab + "|amps"]))
    return out
if __name__ == "__main__":
    W, NW = int(sys.argv[1]), int(sys.argv[2])
    T = [(lab, n, k, a, M) for lab, n, k, a in sets() for M in (16, 64, 256, 1024)]
    T.sort(key=lambda t: -t[4] ** 3 * t[1])
    os.makedirs("afout", exist_ok=True)
    for idx, (lab, n, K, Am, M) in enumerate(T):
        if idx % NW != W: continue
        P = [int(x) for x in K[:M]]; A = np.array(Am[:M], float); A /= np.linalg.norm(A)
        k = 4 if M == 1024 else 8; cap = 300.0 if M == 1024 else 120.0
        modes = ["arestas"] if M == 1024 else ["arestas", "suporte"]
        res = {m: qw.greedy_affine(P, n, k=k, cap=cap, mode=m) for m in modes}
        mb = min(modes, key=lambda m: res[m]["total"]); r = res[mb]
        f, c = qw.verify_affine(P, A, n, r["Sp"], r["T"], r["walks"])
        assert c.cx == r["best_qw"]
        d = c.d()
        note = ("B = %s (vetores %s); k=%d; %d avaliações exatas; %.0fs de pesquisa; limite %ds %s; "
                "T=%s; alternativa: %s; variante QW MHS Nonlinear c/ alvo re-escolhido; simulado c/ CNOTs de T invertidos; ancilas limpas (k-1)") % (
            mb, "das diferenças z1^z2 das arestas da árvore" if mb == "arestas" else "do suporte S'", k, r["nev"], r["secs"], cap,
            "ATINGIDO" if r["hit"] else "não atingido", ";".join("%d>%d" % ct for ct in r["T"]) or "vazia",
            ", ".join("%s=%d" % (m, res[m]["total"]) for m in modes if m != mb) or "-")
        row = dict(conjunto=lab, n=n, M=M, metodo="QW MHS Nonlinear + afim", cnot_sem_transf=r["base"], cnot_com_transf=r["total"],
                   cnots_transf=len(r["T"]), toffoli=d["toffoli"], rot=d["rot"], anc=d["anc"], fidelidade=f, notes=note)
        json.dump(row, open("afout/%d.json" % idx, "w", encoding="utf8"), ensure_ascii=False)
        print(idx, lab, M, r["base"], r["total"], f, flush=True)
