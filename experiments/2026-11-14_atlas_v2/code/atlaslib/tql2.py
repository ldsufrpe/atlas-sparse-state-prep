"""TQ-L with the guarded direct-Toffoli rule (G) and optional measurement-based uncomputation.

Source: `tql_loader.tql` (vendored from 2026-11-13_cost_sensitivity, = benchmark40 + ATLAS_AND)
and `tql_mbu.tql_mbu` (same experiment). Every line of `tql` is kept; the additions are marked
`# [v2]`:

  guard=False  : identical to `tql` (counts and simulated state; checked in smoke_test.py).
  guard=True   : at a non-root node whose other child o is a leaf with a one-bit fan-out mask and no
                 literal selector, the direct Toffoli (6 CNOTs, 1 AND) is used only when it is the
                 cheaper branch: the stay child s needs no AND (leaf, or a literal selector exists)
                 and 6 <= AND_C + 1 + AND_U. Otherwise the generic branch runs (AND for o, one
                 fan-out CNOT, then switch or uncompute), which the code below already implements.
                 At (4,4) this is the rule of theory/atlas_guarantees.md Sec. 8 item 1.
  mbu=(outcomes, seed, skip_correction) : the simulated uncompute of each paired AND is an X-basis
                 measurement of the ancilla plus a classically controlled CZ (Gidney 2018), copied
                 from `tql_mbu`; counting is unchanged.

The returned Cost carries `info` (dict): tof_and / tof_none (non-root nodes where the direct-Toffoli
condition holds and the stay child does / does not need an AND; counted with the guard on or off),
n_tau (tof/and nodes turned generic), n_tofnone (tof/none nodes turned generic, only when the direct
Toffoli is dearer than the generic branch), n_direct (direct Toffolis kept), n_meas (measurements
simulated).
"""
import numpy as np, math
from sparse_sp_benchmark import *  # noqa: F401,F403
from sparse_sp_benchmark import AND_C, AND_U, Cost, build_tree, tq_dp, apply_ry_cond, fidelity, pc  # noqa: F401
from tql_loader import leaves_of, fanout_masks, apply_cnot_list, undo_ops  # noqa: F401

GENERIC_O_COST = AND_C + 1 + AND_U          # [v2] AND for o + one fan-out CNOT + uncompute
DIRECT_COST = 6                             # [v2] unpaired Toffoli onto the fan-out bit


def tql2(P,A,n,mode="cohesive",simulate=True,use_lit=True,use_tof1=True,guard=False,mbu=None):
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
    info=dict(n_tau=0,n_tofnone=0,n_direct=0,n_meas=0,tof_and=0,tof_none=0)   # [v2]
    if mbu is not None:                                            # [v2]
        mb_out,mb_seed,mb_skip=mbu; rng=np.random.default_rng(mb_seed)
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
            if mbu is not None and uncompute and parent is not None:   # [v2] from tql_mbu
                m=int(rng.integers(2)) if mb_out=="random" else (1 if mb_out=="ones" else 0); info["n_meas"]+=1
                ab=1<<abit(d); new={}
                for kk,x in st.items():
                    k2=kk & ~ab; x2=-x if (m and (kk & ab)) else x
                    new[k2]=new.get(k2,0.0)+x2
                st=new
                if m and not mb_skip:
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
        tof_ok=need_o and so is None and use_tof1 and (not o_internal) and pc(fanmask)==1
        if tof_ok and sel is not None:                             # [v2] node class (guard on or off)
            # o is a leaf, so the support seen by the stay child is the one after the swap below
            support.remove(inter); support.append(P[ro])
            s_needs_and=s_internal and find_lit(pls,0,P[r]) is None
            support.remove(P[ro]); support.append(inter)
            info["tof_and" if s_needs_and else "tof_none"]+=1
            if guard:                                              # [v2] guarded rule
                if s_needs_and:
                    tof_ok=False; info["n_tau"]+=1
                elif DIRECT_COST>GENERIC_O_COST:
                    tof_ok=False; info["n_tofnone"]+=1
        if tof_ok:
            # direct Toffoli(sel, m_b==ob -> f-bit): 6 CNOT (1 if sel None)
            info["n_direct"]+=1                                    # [v2]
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
    c.info=info                                                    # [v2]
    return c,st


def tql2_best(P,n,guard=False):
    """Cheaper of the two tree rules (as tql_loader.tql_best)."""
    best=None
    for mode in ("balanced","cohesive"):
        c=tql2(P,None,n,mode,simulate=False,guard=guard)[0]
        if best is None or c.cx<best[1].cx: best=(mode,c)
    return best


def propose_fanout2_g(P,n,max_rounds,top,guard=False):
    """tql_loader.propose_fanout2 with the guarded loader as cost oracle (guard=False: identical).
    fanout_masks reads only the tree and the DP, which the guard does not change."""
    ops=[]; cur=[int(x) for x in P]; mode,c0=tql2_best(cur,n,guard); best=c0.cx
    for _ in range(max_rounds):
        F=np.array([[ (f>>q)&1 for q in range(n)] for f in fanout_masks(cur,n,mode)],dtype=np.int64)
        if F.size==0: break
        N=F.T@F; Nc=np.diag(N); dF=Nc[:,None]-2*N; np.fill_diagonal(dF,1)
        cand=np.argwhere(dF<0); cand=cand[np.argsort(dF[cand[:,0],cand[:,1]],kind="stable")][:top]; acc=False
        for c_,t_ in cand:
            Q=apply_cnot_list(cur,[(int(c_),int(t_))]); m2,cc=tql2_best(Q,n,guard); cost=cc.cx+len(ops)+1
            if cost<best: best,cur,mode,acc=cost,Q,m2,True; ops.append((int(c_),int(t_))); break
        if not acc: break
    return cur,ops,best,mode
