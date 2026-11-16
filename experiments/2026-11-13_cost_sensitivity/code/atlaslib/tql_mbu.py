"""TQ-L with measurement-based uncomputation of the AND ancillas (MR3), simulated.

Generated from tql_loader.tql by a mechanical source edit (see E4 plan.md): identical tree, DP,
selectors and counting; the simulated uncompute of each paired AND is replaced by an X-basis
measurement of the ancilla and a classically controlled CZ between the AND's controls. The
uncompute of a root copy (parent selector = none) stays a CNOT. If the ancilla does not equal the
AND of its controls on every branch when it is uncomputed, the phases do not cancel and the
fidelity drops below 1, so the simulation checks the invariant that measurement-based
uncomputation needs.
"""
import numpy as np, math
from sparse_sp_benchmark import *  # noqa: F401,F403
from tql_loader import leaves_of  # noqa: F401


def tql_mbu(P,A,n,mode="cohesive",simulate=True,use_lit=True,use_tof1=True,outcomes="random",seed=0,skip_correction=False):
    """tql() with every paired AND uncomputed by measurement: X-basis measurement of the ancilla
    (outcome m), then CZ(parent selector, [x_b==v]) if m=1 (Gidney 2018). `outcomes` in
    {"random","ones","zeros"}. Counting is unchanged; only the simulated uncompute differs.
    skip_correction=True drops the CZ correction (negative control for the test)."""
    rng=np.random.default_rng(seed); nmeas=[0]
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
            if uncompute and parent is not None:
                m=int(rng.integers(2)) if outcomes=="random" else (1 if outcomes=="ones" else 0); nmeas[0]+=1
                ab=1<<abit(d); new={}
                for kk,x in st.items():
                    k2=kk & ~ab; x2=-x if (m and (kk & ab)) else x
                    new[k2]=new.get(k2,0.0)+x2
                st=new
                if m and not skip_correction:
                    st={kk:(-x if sel_ok(parent,kk) and ((kk>>b)&1)==v else x) for kk,x in st.items()}
                st={kk:x for kk,x in st.items() if abs(x)>1e-14}
            else:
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
    return c,st,nmeas[0]


