#!/usr/bin/env python3
"""Finite proper embeddings probe the generic same-nil-parent ansatz.

120s/2GiB,at most17 rational slope values atp1009 and both square roots.
A nonzero original6minor proves a characteristic-zero nonvanishing.
Rank upper bounds are never inferred from zero finite minors.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor


def compute():
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();prime=1009;im=469;assert(im*im+1)%prime==0
    T,r=sp.symbols('T r');B=GaussianMultivariateFunctionField(T);p,ps,pu=linear_frame(B);C0,W0,R0=tensor(B,p);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(p,ps)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(p,pu)]);model=archive('certificates/first_I_hi_genus2_coefficient_curve.json.gz')['fresh_original_node_projection_and_both_native_pullbacks'];delta=sp.Poly(sp.sympify(model['hyperelliptic_square_Delta'],locals={'r':r}),r,domain=sp.QQ_I)
    def rat(c):
        c=fmpq(str(c));assert int(c.denominator)%prime
        return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
    def encoded(c,point):
        def pol(v):return sum(rat(a)*pow(point,j,prime)for j,a in enumerate(v))%prime
        d=pol(c['den'])
        if not d:return None
        return(pol(c['real'])+im*pol(c['imag']))*pow(d,-1,prime)%prime
    def gaussian(c,point):
        def pol(q):return sum(rat(a)*pow(point,int(m[0]),prime)for m,a in q.to_dict().items())%prime
        d=pol(c.den);assert d
        return(pol(c.real)+im*pol(c.imag))*pow(d,-1,prime)%prime
    reports=[]
    for rr in range(17):
        value=sp.expand(delta.eval(rr));a,b=value.as_real_imag();disc=(rat(a)+im*rat(b))%prime
        if not disc:continue
        for yy in sp.sqrt_mod(disc,prime,all_roots=True):
            vals=[]
            for key in['T','S','U']:
                a,b=[encoded(c,rr)for c in model['original_T_S_U_in_quadratic_field'][key]]
                if a is None or b is None:break
                vals.append((a+int(yy)*b)%prime)
            if len(vals)!=3:continue
            tt,ss,uu=vals
            if tt in[0,2,4]:continue
            ell=sp.sqrt_mod(tt*(tt-4),prime,all_roots=True)
            if not ell:continue
            RP=[[(gaussian(a,tt)+(gaussian(b,tt)-gaussian(a,tt))*ss+(gaussian(c,tt)-gaussian(a,tt))*uu)%prime for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(R0,Rs,Ru)];R=[[row[4*j+i]for i in range(4)for j in range(4)]for row in RP]
            if nmod_mat(R,prime).rank()!=6:continue
            for ll in ell:
                v=[0,1,(-tt+int(ll))*pow(2,-1,prime)%prime,0];mu=[[sum(R[k][4*a+b]*v[b]for b in range(4))%prime for a in range(4)]for k in range(6)];left=[[sum(R[k][4*b+a]*v[b]for b in range(4))%prime for a in range(4)]for k in range(6)];M=[a+b for a,b in zip(mu,left)];A,rank=nmod_mat(M,prime).rref();mrank=nmod_mat(mu,prime).rank();assert mrank==3 and all(sum(a*b for a,b in zip(row,v))%prime==0 for row in mu)
                cols=[next(j for j in range(8)if A[i,j])for i in range(rank)];minor=int(nmod_mat([[M[i][j]for j in cols]for i in range(6)],prime).det())if rank==6 else None
                rec={'prime':prime,'i':im,'r':rr,'y':int(yy),'T':tt,'S':ss,'U':uu,'ell':int(ll),'actual_original_opposite_R':R,'nil_vector':v,'original_E2_sum_matrix':M,'nil_image_rank':mrank,'same_nil_parent_quotient_rank':rank-mrank,'selected_sum_minor_columns':cols,'selected_sum6minor':minor};reports.append(rec);print('GENERIC_SAME_NIL_PARENT_FINITE_RANK',tt,ss,uu,int(ll),rank-mrank,'minor',minor,flush=True)
            if all(x['same_nil_parent_quotient_rank']==3 for x in reports[-len(ell):]):
                signal.alarm(0);return {'status':'PROPER_FINITE_NONZERO6MINORS_OBSTRUCT_GENERIC_SAME_NIL_PARENT_PLANE','records':reports,'limits':['A nonzero proper finite minor proves genericnonvanishing;zero finite minors never prove anupperbound.','This obstructs that finite-filtration ansatz,not AS regularity.']}
            if len(reports)>=16:
                signal.alarm(0);return {'status':'FINITE_SAME_NIL_PARENT_RANK_OBSERVATIONS_ONLY','records':reports}
    signal.alarm(0);return {'status':'FINITE_SAME_NIL_PARENT_RANK_NO_DECLARED_SAMPLE','records':reports}


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_nil_parent_finite_rank_probe.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
