"""Comparativo de preparação de estados esparsos (reconstruções; ver README no chat).
Modelo de custo: Toffoli de fase relativa = 4 CNOT; k-controlada Ry = 8(k-1)+2 CNOT; k-controlada X = 8(k-1)+1.
Toffoli (FT) = nº de ANDs computados (descomputação por medição).
"""
import numpy as np, itertools, math, scipy.sparse as sp, scipy.sparse.linalg as sla
# [E4 2026-11-13] cost-model sensitivity: the CNOT cost of an AND compute/uncompute pair is read from
# the environment variable ATLAS_AND="compute,uncompute" (default "4,4" = the report model, 8 per pair).
# Every occurrence of the per-AND constant in the own backends is replaced by these two numbers; an
# unpaired Toffoli stays at 6 CNOTs. No other change.
import os as _os
AND_C, AND_U = (int(v) for v in _os.environ.get("ATLAS_AND", "4,4").split(","))
PAIR = AND_C + AND_U
pc=lambda x: bin(int(x)).count('1')
bcount=lambda x: np.bitwise_count(np.asarray(x,dtype=np.int64)).astype(np.int64)
def strings(K,N):
    return [sum(1<<i for i in c) for c in itertools.combinations(range(K),N)]


def E_ops(K,strs):
    idx={s:i for i,s in enumerate(strs)}; D=len(strs); E={}
    for p in range(K):
        for q in range(K):
            r,c,v=[],[],[]
            for j,s in enumerate(strs):
                if not (s>>q)&1: continue
                s1=s^(1<<q); sign=(-1)**bin(s1&((1<<q)-1)).count('1')
                if (s1>>p)&1: continue
                sign*=(-1)**bin(s1&((1<<p)-1)).count('1')
                s2=s1|(1<<p); r.append(idx[s2]); c.append(j); v.append(sign)
            E[p,q]=sp.csr_matrix((v,(r,c)),shape=(D,D))
    return E


def hubbard_mo_fci(K,U,t=1.0):
    Nh=K//2
    T=np.zeros((K,K)); 
    for i in range(K-1): T[i,i+1]=T[i+1,i]=-t
    eps,C=np.linalg.eigh(T)
    strs=strings(K,Nh); D=len(strs); E=E_ops(K,strs)
    V=U*np.einsum('ip,iq,ir,is->pqrs',C,C,C,C)
    H1=sum(eps[p]*E[p,p] for p in range(K))
    G={}
    for p in range(K):
        for q in range(K):
            G[p,q]=sum(V[p,q,r,s]*E[r,s] for r in range(K) for s in range(K) if abs(V[p,q,r,s])>1e-12)
    def mv(x):
        X=x.reshape(D,D); Y=H1@X+(H1@X.T).T
        for (p,q),g in G.items():
            Y=Y+E[p,q]@(g@X.T).T
        return Y.ravel()
    Hop=sla.LinearOperator((D*D,D*D),matvec=mv,dtype=float)
    w,v=sla.eigsh(Hop,k=1,which='SA',tol=1e-10)
    Psi=v[:,0].reshape(D,D)
    # interleaved qubits: 2p alpha, 2p+1 beta
    def spread(s,off): return sum(((s>>p)&1)<<(2*p+off) for p in range(K))
    sa=np.array([spread(s,0) for s in strs]); sb=np.array([spread(s,1) for s in strs])
    keys=(sa[:,None]|sb[None,:]).ravel(); amps=Psi.ravel()
    return w[0],keys,amps


class Cost:
    def __init__(s): s.cx=0; s.andg=0; s.rot=0; s.anc=0
    def mcry(s,k):
        s.cx += 0 if k==0 else (2 if k==1 else PAIR*(k-1)+2); s.andg+=max(k-1,0); s.rot+= 1 if k==0 else 2; s.anc=max(s.anc,max(k-1,0))
    def mcx(s,k,fan=1):
        s.cx += (0 if k==0 else (fan if k==1 else PAIR*(k-1)+fan)); s.andg+=max(k-1,0); s.anc=max(s.anc,max(k-1,0))
    def d(s): return dict(cnot=s.cx,toffoli=s.andg,rot=s.rot,anc=s.anc)


def apply_xor_cond(st,cond,mask):
    return {(k^mask if cond(k) else k):v for k,v in st.items()}


def apply_ry_cond(st,cond,tq,theta):
    out={}; c,s=math.cos(theta/2),math.sin(theta/2); bit=1<<tq; done=set()
    for k,v in st.items():
        if not cond(k): out[k]=out.get(k,0)+v; continue
        k0,k1=k&~bit,k|bit
        if k0 in done: continue
        done.add(k0); a0,a1=st.get(k0,0),st.get(k1,0)
        out[k0]=out.get(k0,0)+c*a0-s*a1; out[k1]=out.get(k1,0)+s*a0+c*a1
    return {k:v for k,v in out.items() if abs(v)>1e-14}


def fidelity(st,keys,amps,n):
    mask=(1<<n)-1
    if any(k>>n for k in st): 
        junk=sum(v*v for k,v in st.items() if k>>n)
        if junk>1e-10: return 0.0
    tgt=dict(zip(map(int,keys),amps))
    return abs(sum(v*tgt.get(k,0) for k,v in st.items()))


def order_patterns(P,xor):
    P=np.asarray(P,dtype=np.int64); w=bcount(P); order=[]; cur=0
    for wt in np.unique(w):
        grp=np.where(w==wt)[0]
        if not xor: order+=[int(g) for g in grp]; continue
        arr=P[grp]; left=np.ones(len(grp),bool)
        for _ in range(len(grp)):
            dist=np.where(left,bcount(arr^cur),10**9); j=int(np.argmin(dist))
            left[j]=False; order.append(int(grp[j])); cur=int(arr[j])
    return order


def cvo_cost(P,xor=True):
    o=order_patterns(P,xor); c=Cost(); cur=0
    for i,j in enumerate(o):
        p=int(P[j]); c.cx+=pc(cur^p); c.mcry(pc(p)); cur=p
        if not xor and i<len(o)-1: c.cx+=pc(p); cur=0
    return c


def cvo_sim(P,A,n,xor=True):
    o=order_patterns(P,xor); F=n; fb=1<<F; st={fb:1.0}; cur=0; r=1.0
    for i,j in enumerate(o):
        p=int(P[j]); a=float(A[j])
        st=apply_xor_cond(st,lambda k: k&fb, cur^p); cur=p
        r2=math.sqrt(max(r*r-a*a,0.0)) if i<len(o)-1 else 0.0
        th=2*math.atan2(-a,r2) ; # Ry|1>= -sin|0>+cos|1>
        # we need rotation acting on flag with |1>->...: our apply_ry: k0->c k0 + s k1, k1-> -s k0 + c k1
        st=apply_ry_cond(st,lambda k: (k&p)==p, F, -th); r=r2
        if not xor and i<len(o)-1: st=apply_xor_cond(st,lambda k: k&fb, cur); cur=0
    return st


def to_bits(P,n): return ((np.array(P,dtype=np.int64)[:,None]>>np.arange(n))&1).astype(np.int64)


def from_bits(B): return [int(x) for x in (B<<np.arange(B.shape[1])).sum(1)]


def distinguishing_set(P,n):
    B=to_bits(P,n); cls=np.zeros(len(P),np.int64); S=[]
    while len(np.unique(cls))<len(P):
        best=None
        for c in range(n):
            if c in S: continue
            nc=cls*2+B[:,c]; _,cnt=np.unique(nc,return_counts=True); sc=(cnt**2).sum()
            if best is None or sc<best[0]: best=(sc,c)
        S.append(best[1]); cls=cls*2+B[:,best[1]]
    return S


def lookup_cost(P,n):
    M=len(P); m=max(1,math.ceil(math.log2(M))); c=Cost()
    c.cx+=2**m-2; c.rot+=2**m-1                      # dense real state on m qubits (UCRy, Gray code)
    c.cx+=8*(M-1)+2*M+sum(pc(p) for p in P); c.andg+=M-1   # unary-iteration QROM write |i>|0>->|i>|x_i>
    S=distinguishing_set(P,n); s=len(S)
    for i in range(M): c.mcx(s,fan=max(pc(i),1))          # uncompute |i> keyed on x|S
    c.anc=m+max(s,m)
    return c,S


def lookup_sim(P,A,n):
    M=len(P); m=max(1,math.ceil(math.log2(M))); off=n
    st={(i<<off):float(A[i]) for i in range(M)}           # dense prep (exact semantics)
    st={k^int(P[k>>off]):v for k,v in st.items()}        # QROM write
    S=distinguishing_set(P,n); Smask=sum(1<<b for b in S)
    keymap={int(P[i])&Smask:i for i in range(M)}
    st={(k^(keymap[(k&Smask)]<<off)):v for k,v in st.items()}  # keyed uncompute
    return st


def propose(P,n,loader_cost,max_try=12):
    B=to_bits(P,n); M=len(P)
    b=(B.sum(0)>M/2).astype(np.int64); B=B^b; ops=[]
    best=loader_cost(from_bits(B))
    while True:
        N=B.T@B; Nc=np.diag(N); dW=Nc[:,None]-2*N; np.fill_diagonal(dW,1)
        cand=np.argwhere(dW<0); cand=cand[np.argsort(dW[cand[:,0],cand[:,1]],kind='stable')][:max_try]
        acc=False
        for c,t in cand:
            B2=B.copy(); B2[:,t]^=B2[:,c]; cst=loader_cost(from_bits(B2))+len(ops)+1
            if cst<best: B,best,acc=B2,cst,True; ops.append((int(c),int(t))); break
        if not acc: break
    return from_bits(B),b,ops,best


def undo_transform(st,b,ops,n):
    for c,t in reversed(ops): st={(k^(1<<t) if (k>>c)&1 else k):v for k,v in st.items()}
    bm=sum(int(v)<<i for i,v in enumerate(b)); return {k^bm:v for k,v in st.items()}


def vilmart(P,A,n,simulate=True):
    M=len(P); Y=[None]*M; left=list(range(M)); w=0
    while left:
        tier=np.array([sum(1<<i for i in cmb) for cmb in itertools.combinations(range(n),w)],dtype=np.int64); w+=1
        avail=np.ones(len(tier),bool)
        for i in list(left):
            if not avail.any(): break
            d=np.where(avail,bcount(tier^int(P[i])),10**9); j=int(np.argmin(d)); avail[j]=False; Y[i]=int(tier[j]); left.remove(i)
    c=cvo_cost(Y,True); st=cvo_sim(Y,A,n,True) if simulate else None
    pos=np.array(Y,dtype=np.int64); bits=np.arange(n)
    for i in range(M):
        a,bq=int(pos[i]),int(P[i])
        if a==bq: continue
        D=a^bq; p=(D&-D).bit_length()-1; om=D^(1<<p); others=pc(om)
        conjv=lambda X: np.where((X>>p)&1,X^om,X)
        ap=a^om if (a>>p)&1 else a
        mask=(pos!=a)&(pos!=bq); X=conjv(pos[mask])^ap; T=[]
        while X.size:
            cnt=((X[:,None]>>bits)&1).sum(0); cnt[p]=-1; cnt[T]=-1; q=int(np.argmax(cnt))
            T.append(q); X=X[((X>>q)&1)==0]
        c.cx+=2*others; c.mcx(len(T))
        if simulate:
            Tm=sum(1<<q for q in T); cj=lambda k: k^om if (k>>p)&1 else k
            st={cj(k):v for k,v in st.items()}
            st={(k^(1<<p) if (k&Tm)==(ap&Tm) else k):v for k,v in st.items()}
            st={cj(k):v for k,v in st.items()}
        j=np.where(pos==bq)[0]
        pos[i]=bq
        if len(j) and j[0]!=i: pos[j[0]]=a
    return c,st


# ===== Mao, Tian, Sun (arXiv:2404.05147): BE-QRAM (Alg. 2) e LT-QRAM (Alg. 3) =====
def be_qram(P,A,n,k=None,simulate=True,order=None):
    """Mao-Tian-Sun Algorithm 2 (BE-QRAM). Registers: memory bits 0..n-1, flag F=n, ancilla a=n+1."""
    M=len(P); 
    if k is None: k=max(1,int(round(math.log2(n)-math.log2(math.log2(n)))))
    idx=list(range(M)) if order is None else order
    F,Aq=n,n+1; fb,ab=1<<F,1<<Aq; full=(1<<n)-1
    c=Cost(); c.anc=0
    st={fb:1.0} if simulate else None; r=1.0
    for b0 in range(0,M,k):
        batch=idx[b0:b0+k]; Xs=[int(P[j]) for j in batch]
        # Lemma 2: column patterns; T = one representative per distinct nonzero pattern
        pat=[tuple((x>>col)&1 for x in Xs) for col in range(n)]
        rep={}; T=[]; cn=[]
        for col in range(n):
            p=pat[col]
            if not any(p): continue
            if p not in rep: rep[p]=col; T.append(col)
            else: cn.append((rep[p],col))      # CNOT l(i);i
        R=[col for col in range(n) if col not in T]; Rm=sum(1<<q for q in R); Tm=sum(1<<q for q in T)
        def elim(x):
            for l,i in cn:
                if (x>>l)&1: x^=1<<i
            return x
        Xh=[elim(x) for x in Xs]
        assert all((x&Rm)==0 for x in Xh)
        c.cx+=2*len(cn)                         # steps 1 and 5
        c.mcx(len(R)); c.mcx(len(R))            # steps 2 and 4 (C^r X with X-conjugation)
        if simulate:
            st={(elim(kk&full)|(kk&~full)):v for kk,v in st.items()}
            st={(kk^ab if (kk&Rm)==0 else kk):v for kk,v in st.items()}
        for jj,(j,xh) in enumerate(zip(batch,Xh)):
            a=float(A[j]); last=(b0+jj==M-1)
            c.cx+=pc(xh)                        # 3a
            c.mcry(len(T)+1)                    # 3b: C^{|T|+1} G with polarity on T, control on a
            if not last: c.cx+=pc(xh)           # 3c (empty flag branch after last string)
            if simulate:
                st=apply_xor_cond(st,lambda kk: kk&fb, xh)
                r2=math.sqrt(max(r*r-a*a,0.0)) if not last else 0.0
                th=2*math.atan2(-a,r2)
                st=apply_ry_cond(st,lambda kk: (kk&ab) and (kk&Tm)==(xh&Tm), F, -th); r=r2
                if not last: st=apply_xor_cond(st,lambda kk: kk&fb, xh)
        if simulate:
            st={(kk^ab if (kk&Rm)==0 else kk):v for kk,v in st.items()}
            inv=list(reversed(cn))
            def unelim(x):
                for l,i in inv:
                    if (x>>l)&1: x^=1<<i
                return x
            st={(unelim(kk&full)|(kk&~full)):v for kk,v in st.items()}
    c.anc=max(c.anc,0)+1   # + ancilla a (flag counted separately as in CVO)
    return c,st


def ham_path(P):
    P=np.asarray(P,dtype=np.int64); left=np.ones(len(P),bool); o=[0]; left[0]=False; cur=int(P[0])
    for _ in range(len(P)-1):
        d=np.where(left,bcount(P^cur),10**9); j=int(np.argmin(d)); left[j]=False; o.append(j); cur=int(P[j])
    return o


def lt_qram(P,A,n,simulate=True,order=None):
    """Mao-Tian-Sun Algorithm 3 (LT-QRAM). memory 0..n-1, flag F=n, h register (nh), AND tree (2N-1), N=next pow2>=n."""
    o=ham_path(P) if order is None else order
    N=1<<math.ceil(math.log2(n)); nh=int(math.log2(N))+1; nt=2*N-1
    F=n; H0=n+1; T0=H0+nh
    # tree as heap: node 1 = root, leaves N..2N-1 ; qubit index T0+node-1
    tq=lambda node: T0+node-1
    leaf=lambda i: N+i
    c=Cost(); c.anc=nt+nh
    xs=[int(P[j]) for j in o]; L=sum(pc(xs[i-1]^xs[i]) for i in range(1,len(xs)))
    # cost (unitary CNOT model): step1,2: 0 CNOT, 1 rotation
    c.rot+=1
    per_bit=1+ (nh-1)*4 + nh + (nh-1)*4 + 1      # 3b: CNOT-type X_h1|f=0, Tof chain (rel.-phase), nh CNOTs, reverse
    c.cx+=L*(1+per_bit)                          # +3a CNOT per flipped bit
    c.andg+=L*(nh-1)
    c.cx+=(len(xs)-1)*2; c.rot+=(len(xs)-1)*2    # 3c: G controlled on root
    c.cx+=(N-1)*6+n; c.andg+=(N-1)               # steps 4,5 (Toffolis unpaired -> 6 CNOT)
    if not simulate: return c,None,L
    st={}; key=(1<<F)|xs[0]
    for node in range(1,2*N): key|=1<<tq(node)
    st={key:1.0}
    def tof(st,c1,c2,t): 
        return {(kk^(1<<t) if (kk>>c1)&1 and (kk>>c2)&1 else kk):v for kk,v in st.items()}
    def cx(st,c1,t,neg=False):
        return {(kk^(1<<t) if ((kk>>c1)&1)^neg else kk):v for kk,v in st.items()}
    r=1.0; a=float(A[o[0]]); r2=math.sqrt(max(1-a*a,0)) if len(xs)>1 else 0.0
    st=apply_ry_cond(st,lambda kk: True,F,-2*math.atan2(-a,r2)); r=r2
    for i in range(1,len(xs)):
        d=xs[i-1]^xs[i]
        st=apply_xor_cond(st,lambda kk: (kk>>F)&1, d)                     # 3a
        for j in range(n):
            if not (d>>j)&1: continue
            path=[]; node=leaf(j)
            while node>=1: path.append(node); node//=2                     # q^j_1..q^j_nh
            sib=[p^1 for p in path[:-1]]
            st=cx(st,F,H0,neg=True)                                        # X_h1 when f=0
            for kq in range(1,nh): st=tof(st,H0+kq-1,tq(sib[kq-1]),H0+kq)
            for kq in range(nh): st=cx(st,H0+kq,tq(path[kq]))
            for kq in reversed(range(1,nh)): st=tof(st,H0+kq-1,tq(sib[kq-1]),H0+kq)
            st=cx(st,F,H0,neg=True)
        a=float(A[o[i]]); last=(i==len(xs)-1)
        r2=math.sqrt(max(r*r-a*a,0.0)) if not last else 0.0
        st=apply_ry_cond(st,lambda kk: (kk>>tq(1))&1, F, -2*math.atan2(-a,r2)); r=r2
    for node in range(1,N):                                                # step 4 (root first, depth 1..nh-1)
        st=tof(st,tq(2*node),tq(2*node+1),tq(node))
    xsL=xs[-1]
    for j in range(N):                                                     # step 5
        if j<n: st={(kk^(1<<tq(leaf(j))) if (((kk>>j)&1)==((xsL>>j)&1)) else kk):v for kk,v in st.items()}
        else:   st={kk^(1<<tq(leaf(j))):v for kk,v in st.items()}
    return c,st,L


def be_best(P,n,A=None):
    """BE-QRAM with k in 1..floor(log2 n) and 3 batch orders (input, lexicographic, Hamiltonian path); returns best."""
    Z=np.zeros(len(P)) if A is None else A
    orders={"entrada":None,"lexico":sorted(range(len(P)),key=lambda j:P[j]),"caminho":ham_path(P)}
    best=None
    for on,o in orders.items():
        for k in range(1,int(math.log2(n))+1):
            c=be_qram(P,Z,n,k,simulate=False,order=o)[0]
            if best is None or c.cx<best[0].cx: best=(c,k,on,o)
    return best


# ===== CVO-P (minimal controls with polarity) and CVO-U (decision tree + unary iteration) =====
import sys; sys.setrecursionlimit(10000)
def min_controls(loaded, p, n):
    """Greedy set cover: bits S (with polarity of p) such that every loaded q differs from p on some bit of S.
       Fallback/alternative: supp(p) with 1-controls, valid iff no loaded q contains p."""
    if len(loaded)==0: return []
    D=(loaded^p); rem=D.copy(); S=[]
    bits=np.arange(n)
    while rem.size:
        cnt=((rem[:,None]>>bits)&1).sum(0); b=int(np.argmax(cnt)); S.append(b); rem=rem[((rem>>b)&1)==0]
    supp=[b for b in range(n) if (p>>b)&1]
    if len(supp)<len(S) and not np.any((loaded & p)==p): return supp
    return S


def order_candidates(P):
    P=np.asarray(P,dtype=np.int64)
    o={"peso+NN":order_patterns(P,True),"caminho":ham_path(P)}
    S=distinguishing_set([int(x) for x in P],int(P.max()).bit_length() or 1)
    keyf=lambda j: tuple(int((P[j]>>b)&1) for b in S)
    o["trie"]=sorted(range(len(P)),key=keyf)
    # trie order then NN within leaves is identical (leaves singletons); also reversed trie
    o["trie_rev"]=o["trie"][::-1]
    return o


def cvop_cost_order(P,n,o):
    P=np.asarray(P,dtype=np.int64); c=Cost(); cur=0; loaded=np.zeros(0,dtype=np.int64); Ss=[]
    for i,j in enumerate(o):
        p=int(P[j]); c.cx+=pc(cur^p); S=min_controls(loaded,p,n); c.mcry(len(S)); Ss.append(S)
        cur=p; loaded=np.append(loaded,p)
    return c,Ss


def cvop_cost(P,n,return_all=False):
    best=None
    for name,o in order_candidates(P).items():
        c,Ss=cvop_cost_order(P,n,o)
        if best is None or c.cx<best[0].cx: best=(c,name,o,Ss)
    return best if return_all else best[0]


def cvop_sim(P,A,n,o,Ss):
    F=n; fb=1<<F; st={fb:1.0}; cur=0; r=1.0
    for i,(j,S) in enumerate(zip(o,Ss)):
        p=int(P[j]); a=float(A[j])
        st=apply_xor_cond(st,lambda k: k&fb, cur^p); cur=p
        last=(i==len(o)-1); r2=math.sqrt(max(r*r-a*a,0.0)) if not last else 0.0
        Sm=sum(1<<b for b in S); pv=p&Sm
        st=apply_ry_cond(st,lambda k: (k&Sm)==pv, F, -2*math.atan2(-a,r2)); r=r2
    return st


def build_tree(idx,P,n,mode="balanced"):
    if len(idx)==1: return ("leaf",idx[0])
    arr=np.array([P[i] for i in idx],dtype=np.int64); best=None
    for b in range(n):
        ones=int(((arr>>b)&1).sum()); 
        if ones==0 or ones==len(idx): continue
        if mode=="balanced": sc=abs(len(idx)-2*ones)
        else:  # 'cohesive': minimise intra-group spread (sum of popcount variance proxy)
            g1=arr[((arr>>b)&1)==1]; g0=arr[((arr>>b)&1)==0]
            sc=sum(float(bcount(g^np.bitwise_or.reduce(g)).sum()) for g in (g0,g1))  # cheap cohesion proxy
        if best is None or sc<best[0]: best=(sc,b)
    b=best[1]; i0=[i for i in idx if not (P[i]>>b)&1]; i1=[i for i in idx if (P[i]>>b)&1]
    return ("node",b,build_tree(i0,P,n,mode),build_tree(i1,P,n,mode))


def orient(tree,P):
    """DP over child order / mirroring to minimise sum of Hamming moves between consecutive leaves.
       returns dict {(first,last): (cost, plan)} with plan = nested ordering."""
    if tree[0]=="leaf": j=tree[1]; return {(j,j):(0,("leaf",j))}
    _,b,c0,c1=tree; A=orient(c0,P); B=orient(c1,P); out={}
    for (X,Y) in ((A,B),(B,A)):
        first_is0 = X is A
        for (f1,l1),(cost1,pl1) in X.items():
            for (f2,l2),(cost2,pl2) in Y.items():
                cst=cost1+cost2+pc(P[l1]^P[f2]); key=(f1,l2)
                if key not in out or cst<out[key][0]:
                    out[key]=(cst,("node",b,0 if first_is0 else 1,pl1,pl2))
    # keep a few best endpoints to bound size
    return dict(sorted(out.items(),key=lambda kv: kv[1][0])[:6])


def leaves(plan):
    if plan[0]=="leaf": return [plan[1]]
    return leaves(plan[3])+leaves(plan[4])


def cvou(P,A,n,mode="balanced",simulate=True):
    P=[int(x) for x in P]; M=len(P)
    tree=build_tree(list(range(M)),P,n,mode)
    opts=orient(tree,P); start=min(opts.items(),key=lambda kv: kv[1][0]+pc(P[kv[0][0]]))
    plan=start[1][1]; order=leaves(plan)
    c=Cost(); F=n; fb=1<<F; abit=lambda d: n+d   # chain ancilla for depth d>=1 at bit n+d
    st={fb:1.0} if simulate else None
    state={"cur":0,"r":1.0,"k":0,"maxd":0}
    def move(to):
        d=state["cur"]^to; c.cx+=pc(d)
        nonlocal st
        if simulate: st=apply_xor_cond(st,lambda kk: kk&fb, d)
        state["cur"]=to
    def lit_and(d,b,v,uncompute=False):
        # a_d = a_{d-1} AND [m_b==v]; for d==1: a_1 = [m_b==v]
        nonlocal st
        if d==1:
            c.cx+=1
            if simulate: st={(kk^(1<<abit(1)) if ((kk>>b)&1)==v else kk):v2 for kk,v2 in st.items()}
        else:
            c.cx+=4; 
            if not uncompute: c.andg+=1
            if simulate: st={(kk^(1<<abit(d)) if ((kk>>abit(d-1))&1) and ((kk>>b)&1)==v else kk):v2 for kk,v2 in st.items()}
    def leaf(j,d):
        nonlocal st
        a=A[j] if A is not None else 0.0; last=(state["k"]==M-1)
        r=state["r"]; r2=math.sqrt(max(r*r-a*a,0.0)) if not last else 0.0
        c.mcry(1 if d>=1 else 0)
        if simulate:
            th=-2*math.atan2(-a,r2)
            cond=(lambda kk: (kk>>abit(d))&1) if d>=1 else (lambda kk: True)
            st=apply_ry_cond(st,cond,F,th)
        state["r"]=r2; state["k"]+=1
    def dfs(pl,d):
        nonlocal st
        if pl[0]=="leaf": leaf(pl[1],d); return
        _,b,v1,p1,p2=pl; v2=1-v1; state["maxd"]=max(state["maxd"],d+1)
        lit_and(d+1,b,v1)
        dfs(p1,d+1)
        nxt=leaves(p2)[0]; move(P[nxt])                 # move active branch (bits above d agree)
        c.cx+=1                                         # flag-controlled correction of a_{d+1}
        if simulate: st={(kk^(1<<abit(d+1)) if kk&fb else kk):v for kk,v in st.items()}
        if d>=1:
            c.cx+=1
            if simulate: st={(kk^(1<<abit(d+1)) if (kk>>abit(d))&1 else kk):v for kk,v in st.items()}
        else:
            if simulate: st={kk^(1<<abit(1)):v for kk,v in st.items()}   # X (free)
        dfs(p2,d+1)
        lit_and(d+1,b,v2,uncompute=True)
    move(P[order[0]]); dfs(plan,0)
    c.anc=1+state["maxd"]
    return c,st,order


def best_loader(P,n):
    cp=cvop_cost(P,n); best=("CVO-P",cp)
    for mode in ("balanced","cohesive"):
        cu=cvou(P,None,n,mode,simulate=False)[0]
        if cu.cx<best[1].cx: best=(f"CVO-U/{mode}",cu)
    return best


def run_loader(P,A,n,which):
    if which=="CVO-P":
        c,on,o,Ss=cvop_cost(P,n,True); return c,cvop_sim(P,A,n,o,Ss)
    c,st,_=cvou(P,A,n,which.split("/")[1],True); return c,st


# ===== TQ: amplitude splitting on the decision tree with shared ANDs =====
def tq_dp(tree,P):
    """returns dict rep->(cost_estimate, plan) ; plan nodes: ('leaf',j) or ('node',b,stay_plan,other_plan,rep,rep_o)"""
    if tree[0]=="leaf": j=tree[1]; return {j:(0,("leaf",j))}
    _,b,c0,c1=tree; D0=tq_dp(c0,P); D1=tq_dp(c1,P); out={}
    for Ds,Do in ((D0,D1),(D1,D0)):
        reps_o=np.array(list(Do.keys()),dtype=np.int64); costs_o=np.array([Do[r][0] for r in Do],dtype=np.int64)
        Po=np.array([P[r] for r in reps_o],dtype=np.int64); o_leaf=len(Do)==1 and next(iter(Do.values()))[1][0]=="leaf"
        for r,(cs,pls) in Ds.items():
            fan=bcount(Po^P[r])-1                       # bit b flipped by rotation
            need_o=(fan>0)|(not o_leaf)
            tot=costs_o+fan+np.where(need_o,PAIR,0)        # AND compute+uncompute share ~8 (approx.)
            k=int(np.argmin(tot)); ro=int(reps_o[k]); val=cs+int(tot[k])+2+1
            if r not in out or val<out[r][0]: out[r]=(val,("node",b,pls,Do[ro][1],r,ro))
    return out


def tq(P,A,n,mode="balanced",simulate=True):
    P=[int(x) for x in P]; M=len(P); A=np.zeros(M) if A is None else np.asarray(A,float)
    tree=build_tree(list(range(M)),P,n,mode); D=tq_dp(tree,P)
    rep=min(D,key=lambda r: D[r][0]); plan=D[rep][1]
    # subtree weights (signed for leaves)
    def wt(pl):
        if pl[0]=="leaf": return A[pl[1]]
        return math.sqrt(wt(pl[2])**2+wt(pl[3])**2)
    def needs_and(pl):  # does this subtree need its path-AND available?
        return pl[0]=="node"
    c=Cost(); abit=lambda d: n+d
    st={P[rep]:1.0} if simulate else None        # X gates from |0>: free
    maxd=[0]
    def AND(d,b,v,uncompute=False):
        nonlocal st
        if d==1: c.cx+=1
        else:
            c.cx+= AND_U if uncompute else AND_C; c.andg+= 0 if uncompute else 1
        if simulate:
            if d==1: st={(kk^(1<<abit(1)) if ((kk>>b)&1)==v else kk):x for kk,x in st.items()}
            else: st={(kk^(1<<abit(d)) if ((kk>>abit(d-1))&1) and ((kk>>b)&1)==v else kk):x for kk,x in st.items()}
    def node(pl,d,cur):
        nonlocal st
        if pl[0]=="leaf": return
        _,b,pls,plo,r,ro=pl; maxd[0]=max(maxd[0],d+1)
        ws,wo=wt(pls),wt(plo)
        rb=(P[r]>>b)&1
        # rotation on qubit b: |rb> -> ws/W |rb> + wo/W |1-rb>   (controlled on a_d)
        W=math.hypot(ws,wo); 
        if simulate:
            # Ry(th)|0>=cos|0>+sin|1>; |1> -> -sin|0>+cos|1>
            if rb==0: th=2*math.atan2(wo,ws)
            else:     th=-2*math.atan2(wo,ws)   # Ry(-x)|1> = sin(x/2)|0> + cos(x/2)|1>
            cond=(lambda kk: (kk>>abit(d))&1) if d>=1 else (lambda kk: True)
            st=apply_ry_cond(st,cond,b,th)
        c.mcry(1 if d>=1 else 0)
        fanmask=(P[r]^P[ro])&~(1<<b); need_o=(fanmask!=0) or needs_and(plo); need_s=needs_and(pls)
        ob=1-rb
        if need_o:
            AND(d+1,b,ob)
            c.cx+=pc(fanmask)
            if simulate: st={(kk^fanmask if (kk>>abit(d+1))&1 else kk):x for kk,x in st.items()}
            node(plo,d+1,P[ro])
            if need_s:
                if d>=1:
                    c.cx+=1
                    if simulate: st={(kk^(1<<abit(d+1)) if (kk>>abit(d))&1 else kk):x for kk,x in st.items()}
                else:
                    if simulate: st={kk^(1<<abit(1)):x for kk,x in st.items()}
                node(pls,d+1,P[r]); AND(d+1,b,rb,uncompute=True)
            else:
                AND(d+1,b,ob,uncompute=True)
        elif need_s:
            AND(d+1,b,rb); node(pls,d+1,P[r]); AND(d+1,b,rb,uncompute=True)
    node(plan,0,P[rep])
    c.anc=maxd[0]
    return c,st


def tq_best(P,n):
    best=None
    for mode in ("balanced","cohesive"):
        c=tq(P,None,n,mode,simulate=False)[0]
        if best is None or c.cx<best[1].cx: best=(mode,c)
    return best


if __name__=="__main__":
    rng=np.random.default_rng(1); n,M=12,150
    P=list(map(int,rng.choice(2**n,M,replace=False))); A=rng.normal(size=M); A/=np.linalg.norm(A)
    for nm,cost in [("CVO",lambda Q: best_loader(Q,n)[1].cx),("TQ",lambda Q: tq_best(Q,n)[1].cx)]:
        Pt,b,ops,_=propose(P,n,cost)
        if nm=="CVO": w,_=best_loader(Pt,n); c,st=run_loader(Pt,A,n,w)
        else: w,_=tq_best(Pt,n); c,st=tq(Pt,A,n,w)
        c.cx+=len(ops); print("ATLAS",nm,"fid:",fidelity(undo_transform(st,b,ops,n),P,A,n),c.d())
