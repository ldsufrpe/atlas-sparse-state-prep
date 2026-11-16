# TQ-L: decision-tree loader with literal selectors and shared ANDs; fan-out-guided affine transform.
# Requer as funções de sparse_sp_benchmark.py (Cost, build_tree, tq_dp, tq, fidelity, apply_ry_cond, pc).
# [port 2026-11-13] the report ran this file with exec() into the namespace of sparse_sp_benchmark.py;
# the star import below reproduces that namespace. No other change.
import numpy as np, math
from sparse_sp_benchmark import *  # noqa: F401,F403

def tql(P,A,n,mode="cohesive",simulate=True,use_lit=True,use_tof1=True):
    P=[int(x) for x in P]; M=len(P); A=np.zeros(M) if A is None else np.asarray(A,float)
    tree=build_tree(list(range(M)),P,n,mode); D=tq_dp(tree,P); rep=min(D,key=lambda r:D[r][0]); plan=D[rep][1]
    full=(1<<n)-1
    W={}
    def wt(pl):
        key=id(pl)
        if key in W: return W[key]
        v=A[pl[1]] if pl[0]=="leaf" else math.hypot(wt(pl[2]),wt(pl[3])); W[key]=v; return v
    LV={}
    def lvs(pl):
        k=id(pl)
        if k not in LV: LV[k]=np.array([P[j] for j in leaves_of(pl)],dtype=object)
        return LV[k]
    c=Cost(); abit=lambda d: n+d
    st={P[rep]:1.0} if simulate else None
    support=[P[rep]]                # memories of current branches (multiset as list)
    maxd=[0]
    # selector: None | ('lit',q,val) | ('anc',d)
    def sel_ok(sel,kk):
        if sel is None: return True
        if sel[0]=="lit": return ((kk>>sel[1])&1)==sel[2]
        return (kk>>abit(sel[1]))&1==1
    def find_lit(pl,exclude_mask,self_mem):
        if not use_lit: return None
        L=lvs(pl); allo=0; alla=full
        for x in L: allo|=int(x); alla&=int(x)
        const1=alla; const0=full & ~allo
        out=[x for x in support]; out.remove(self_mem)
        best=None
        for q in range(n):
            if (exclude_mask>>q)&1: continue
            for val,cm in ((1,const1),(0,const0)):
                if (cm>>q)&1 and all(((x>>q)&1)!=val for x in out): return ("lit",q,val)
        return None
    def AND(d,parent,b,v,uncompute=False):   # a_d = parent AND [m_b==v]
        nonlocal st
        maxd[0]=max(maxd[0],d)
        if parent is None: c.cx+=1
        else:
            c.cx+= AND_U if uncompute else AND_C
            if not uncompute: c.andg+=1
        if simulate:
            st={(kk^(1<<abit(d)) if sel_ok(parent,kk) and ((kk>>b)&1)==v else kk):x for kk,x in st.items()}
    def node(pl,d,sel):
        nonlocal st,support
        if pl[0]=="leaf": return
        _,b,pls,plo,r,ro=pl
        ws,wo=wt(pls),wt(plo); rb=(P[r]>>b)&1; ob=1-rb
        # rotation on qubit b controlled by sel
        if simulate:
            th=2*math.atan2(wo,ws) if rb==0 else -2*math.atan2(wo,ws)
            st=apply_ry_cond(st,(lambda kk: sel_ok(sel,kk)),b,th)
        c.mcry(0 if sel is None else 1)
        inter=P[r]^(1<<b); support.append(inter)
        fanmask=(P[r]^P[ro])&~(1<<b)
        o_internal=plo[0]=="node"; s_internal=pls[0]=="node"
        need_o=(fanmask!=0) or o_internal; need_s=s_internal
        # --- child o ---
        so=find_lit(plo,fanmask,inter) if need_o else None
        so_is_chain=False
        if need_o and so is None and use_tof1 and (not o_internal) and pc(fanmask)==1:
            # direct Toffoli(sel, m_b==ob -> f-bit): 6 CNOT (1 if sel None)
            c.cx+= 1 if sel is None else 6
            if sel is not None: c.andg+=1
            if simulate: st={(kk^fanmask if sel_ok(sel,kk) and ((kk>>b)&1)==ob else kk):x for kk,x in st.items()}
        elif need_o:
            if so is None:
                AND(d+1,sel,b,ob); so=("anc",d+1); so_is_chain=True
            c.cx+=pc(fanmask)
            if simulate: st={(kk^fanmask if sel_ok(so,kk) else kk):x for kk,x in st.items()}
        support.remove(inter); support.append(P[ro])
        if o_internal: node(plo,d+1,so)
        # --- child s ---
        if need_s:
            ss=find_lit(pls,0,P[r])
            if ss is None:
                if so_is_chain:
                    # switch: a_s = parent XOR a_o (parent None -> X)
                    if sel is None:
                        if simulate: st={kk^(1<<abit(d+1)):x for kk,x in st.items()}
                    else:
                        c.cx+=1
                        if simulate: st={(kk^(1<<abit(d+1)) if sel_ok(sel,kk) else kk):x for kk,x in st.items()}
                    so_is_chain=False
                else:
                    AND(d+1,sel,b,rb)
                ss=("anc",d+1); node(pls,d+1,ss); AND(d+1,sel,b,rb,uncompute=True)
            else:
                if so_is_chain: AND(d+1,sel,b,ob,uncompute=True); so_is_chain=False
                node(pls,d+1,ss)
        if so_is_chain: AND(d+1,sel,b,ob,uncompute=True)
    node(plan,0,None); c.anc=maxd[0]
    return c,st


def leaves_of(pl):
    return [pl[1]] if pl[0]=="leaf" else leaves_of(pl[2])+leaves_of(pl[3])


def fanout_masks(P,n,mode):
    tree=build_tree(list(range(len(P))),P,n,mode); D=tq_dp(tree,P); rep=min(D,key=lambda r:D[r][0]); plan=D[rep][1]
    out=[]
    def walk(pl):
        if pl[0]=="leaf": return
        _,b,pls,plo,r,ro=pl; out.append((P[r]^P[ro])&~(1<<b)); walk(pls); walk(plo)
    walk(plan); return out


def apply_cnot_list(P,ops):
    Q=list(P)
    for c,t in ops: Q=[x^(1<<t) if (x>>c)&1 else x for x in Q]
    return Q


def undo_ops(st,ops):
    for c_,t_ in reversed(ops): st={(k^(1<<t_) if (k>>c_)&1 else k):v for k,v in st.items()}
    return st


def tql_best(P,n):
    best=None
    for mode in ("balanced","cohesive"):
        c=tql(P,None,n,mode,simulate=False)[0]
        if best is None or c.cx<best[1].cx: best=(mode,c)
    return best


def propose_fanout2(P,n,max_rounds,top):
    ops=[]; cur=[int(x) for x in P]; mode,c0=tql_best(cur,n); best=c0.cx
    for _ in range(max_rounds):
        F=np.array([[ (f>>q)&1 for q in range(n)] for f in fanout_masks(cur,n,mode)],dtype=np.int64)
        if F.size==0: break
        N=F.T@F; Nc=np.diag(N); dF=Nc[:,None]-2*N; np.fill_diagonal(dF,1)
        cand=np.argwhere(dF<0); cand=cand[np.argsort(dF[cand[:,0],cand[:,1]],kind="stable")][:top]; acc=False
        for c_,t_ in cand:
            Q=apply_cnot_list(cur,[(int(c_),int(t_))]); m2,cc=tql_best(Q,n); cost=cc.cx+len(ops)+1
            if cost<best: best,cur,mode,acc=cost,Q,m2,True; ops.append((int(c_),int(t_))); break
        if not acc: break
    return cur,ops,best,mode
