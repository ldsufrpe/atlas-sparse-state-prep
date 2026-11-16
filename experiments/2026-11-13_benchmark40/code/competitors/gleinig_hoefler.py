"""Gleinig & Hoefler (DAC 2021) - redução de cardinalidade para preparação de estados esparsos.
Alg.1: enquanto |S|>1, escolhe (x1,x2,dif,dif_qubits) [Alg.2], funde x1,x2 [Alg.3]; circuito final = inverso.
Custo: classe Cost partilhada (k-controlada Ry = 8(k-1)+2 CNOT; CNOT com fan-out = 1 por alvo).
Variantes: 'artigo' (dif = último bit distinguidor, como no Alg.2) e 'dif-otimizado'
(escolhe, entre os bits distinguidores de x1, o 'dif' que minimiza o custo CNOT do passo).
"""
import numpy as np, math, sys, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))   # [port 2026-11-13] was '.', which depends on the cwd
from ref import Cost, apply_xor_cond, apply_ry_cond, fidelity

def _split(T, n, used):
    """Escolhe bit b (fora de 'used') que mais desequilibra T (ambas as partes não vazias); devolve (b, v_minoritário)."""
    best=None
    for b in range(n):
        if b in used: continue
        c1=int(((T>>b)&1).sum()); c0=len(T)-c1
        if c0==0 or c1==0: continue
        m=min(c0,c1)
        if best is None or m<best[0]: best=(m,b,1 if c1<=c0 else 0)
    return best[1],best[2]

def _narrow(T,n,dq,dv):
    while len(T)>1:
        b,v=_split(T,n,set(dq)); dq.append(b); dv.append(v); T=T[((T>>b)&1)==v]
    return int(T[0])

def choose(S,n,opt=False):
    """Alg.2. S: array int64 de estados base atuais."""
    dq,dv=[],[]; x1=_narrow(S.copy(),n,dq,dv)
    cands=range(len(dq)) if opt else [len(dq)-1]
    best=None
    for j in cands:
        dif=dq[j]; q=dq[:j]+dq[j+1:]; v=dv[:j]+dv[j+1:]
        T=S[S!=x1]
        for b,vv in zip(q,v): T=T[((T>>b)&1)==vv]
        if len(T)==0: continue   # este bit não tem parceiro x2 (só acontece para j < último; o último é sempre válido)
        q2,v2=list(q),list(v); q2u=q2+[dif]
        T2=T.copy()
        while len(T2)>1:
            b,vv=_split(T2,n,set(q2u)); q2.append(b); q2u.append(b); v2.append(vv); T2=T2[((T2>>b)&1)==vv]
        x2=int(T2[0])
        ham=bin(x1^x2).count('1')
        cost=(ham-1)+(0 if len(q2)==0 else (2 if len(q2)==1 else 8*(len(q2)-1)+2))
        if best is None or cost<best[0]: best=(cost,x1,x2,dif,q2)
    return best[1:]

_last_state=None
def gh(keys,amps,n,opt=False,simulate=True,return_state=False):
    S=np.array([int(k) for k in keys],dtype=np.int64)
    amp={int(k):float(a) for k,a in zip(keys,amps)}
    gates=[]   # sequência de redução (estado -> |0>): ('xor',cmask,cval,mask) / ('ry',cmask,cval,t,theta)
    c=Cost()
    while len(S)>1:
        x1,x2,dif,q=choose(S,n,opt)
        db=1<<dif
        # Alg.3: garantir x1[dif]=1 (X livre)
        if not (x1>>dif)&1:
            gates.append(('xor',0,0,db)); S=S^db; amp={k^db:v for k,v in amp.items()}; x1^=db; x2^=db
        # CNOTs dif -> b para bits onde x1,x2 diferem (b != dif)
        tm=(x1^x2)&~db
        if tm:
            gates.append(('xor',db,db,tm)); c.mcx(1,fan=bin(tm).count('1'))
            sel=((S>>dif)&1)==1; S=np.where(sel,S^tm,S)
            amp={(k^tm if (k>>dif)&1 else k):v for k,v in amp.items()}; x1^=tm
        assert x1==x2^db
        # Ry controlada (controlos = q com polaridade de x2; polaridade negativa = X livres) em dif
        cm=sum(1<<b for b in q); cv=x2&cm
        a0=amp[x2]; a1=amp[x1]  # x2 tem dif=0, x1 tem dif=1
        th=-2*math.atan2(a1,a0)
        gates.append(('ry',cm,cv,dif,th)); c.mcry(len(q))
        amp[x2]=math.hypot(a0,a1); del amp[x1]; S=S[S!=x1]
    last=int(S[0])
    if last: gates.append(('xor',0,0,last))   # X finais -> |0>
    fid=None
    if simulate:
        st={0:1.0}
        for g in reversed(gates):
            if g[0]=='xor':
                _,cm,cv,m=g; st=apply_xor_cond(st,(lambda k,cm=cm,cv=cv:(k&cm)==cv),m)
            else:
                _,cm,cv,t,th=g; st=apply_ry_cond(st,(lambda k,cm=cm,cv=cv:(k&cm)==cv),t,-th)
        fid=fidelity(st,keys,amps,n)
        if return_state:
            global _last_state; _last_state=st
        assert all(k>>n==0 for k in st)   # sem bits fora dos n qubits de dados
    return c.d(),fid,len(gates)


# ---------------- Transformação afim greedy (CNOTs globais) à frente do GH ----------------
import time
def apply_cx_support(S,c,t):
    S=np.asarray(S,dtype=np.int64); return np.where((S>>c)&1==1, S^(1<<t), S)

def gh_cost(S,amps,n,opt=True):
    return gh(S,amps,n,opt,simulate=False)[0]['cnot']

# [port 2026-11-13] (1) wall-clock budget cap=120.0 s replaced by a deterministic cap on the number of
# exact cost evaluations (max_evals=200); the report's 40 runs used at most 49 evaluations and never hit
# the time limit (gh_afim_resultados.csv), so the cap does not bind on them.
# (2) np.argsort(D, axis=None) used the default unstable quicksort/introsort, whose order among equal
# Delta values is implementation-defined (numpy may dispatch int64 argsort to SIMD sorting networks that
# depend on the CPU); the sort kind is now explicit: sort_kind='stable' (default) fixes the tie-break to
# row-major (c, t) order; sort_kind='heapsort' (a fixed, non-SIMD algorithm) gave the same candidate order as
# the report run on every setting checked (validate_gh.py) and is kept for report reproduction.
def affine_greedy(keys,amps,n,k=8,max_evals=200,opt=True,sort_kind='stable'):
    """Devolve (T, S', custo_base, melhor_total, cap_atingido, n_avaliações)."""
    t0=time.time(); S=np.asarray(keys,dtype=np.int64).copy(); T=[]
    base=gh_cost(S,amps,n,opt); best=base; hit=False; nev=0
    while True:
        Bm=((S[:,None]>>np.arange(n))&1).astype(np.int64); N=Bm.T@Bm
        D=np.diag(N)[:,None]-2*N; np.fill_diagonal(D,10**9)
        flat=np.argsort(D,axis=None,kind=sort_kind)[:k]; acc=False   # [port 2026-11-13] explicit tie-break
        for f in flat:
            c,t=divmod(int(f),n)
            if D[c,t]>=10**9: break
            if nev>=max_evals: hit=True; break   # [port 2026-11-13] deterministic cap
            S2=apply_cx_support(S,c,t); tot=gh_cost(S2,amps,n,opt)+len(T)+1; nev+=1
            if tot<best: best=tot; S=S2; T.append((c,t)); acc=True; break
        if hit or not acc: break
    return T,S,base,best,hit,nev

def simulate_affine(Sp,amps,n,T,keys,opt=True):
    """Circuito completo: GH em S' seguido dos CNOTs de T em ordem inversa; fidelidade face ao alvo ORIGINAL."""
    d,_,_=gh(Sp,amps,n,opt,simulate=False)
    # reconstruir o estado preparado por GH em S' e aplicar T invertido
    st=gh_state(Sp,amps,n,opt)
    for c,t in reversed(T):
        st=apply_xor_cond(st,(lambda x,c=c:(x>>c)&1==1),1<<t)
    return d,fidelity(st,keys,amps,n)

def gh_state(keys,amps,n,opt=True):
    """Estado de saída do circuito GH (simulação explícita da sequência de portas invertida)."""
    global _last_state
    _,f,_=gh(keys,amps,n,opt,simulate=True,return_state=True)
    return _last_state
