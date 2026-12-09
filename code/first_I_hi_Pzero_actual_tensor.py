#!/usr/bin/env python3
"""Actual full flattenings at the two newly identified hi Pfaffian poles.

120s/2GiB;at most64x64 field matrices over QQ(i,sqrt(-7)).
The first6 columns of the full tensor are not assumed to be a basis.
"""
import itertools,json,resource,signal,time
import sympy as sp
from first_I_reflected_regular_points import ROOT,archive
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from first_I_hi_quartic_coefficient_algebra import decode_basis,decode_field
from first_I_hi_native_quotient import Arithmetic,encode_field
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor


def compute():
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);G=NativeQuadraticFunctionField(B,B(-7));tau=G(5)+G.generator;assert tau*tau-10*tau+32==0
    def ev(c):
        def polynomial(p):
            out=G.zero
            for m,a in p.to_dict().items():out+=G(B(sp.Rational(str(a))))*tau**int(m[0])
            return out
        denominator=polynomial(c.den);assert denominator
        return(polynomial(c.real)+G(B(sp.I))*polynomial(c.imag))/denominator
    parent=archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz');closed=archive('certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz')['fresh_original_projective_resultant_and_native_Macaulay_matrices']['closed_discovery'];A=Arithmetic(B,decode_basis(B,parent['generic_native_Groebner_basis']));std=A.standard_monomials();P={tuple(m):decode_field(B,c)for m,c in closed['actual_homogeneous_main_P']}
    def matrix(f):
        cols=[A.normal_form(A.multiply(f,{m:B.one}))[0]for m in std];return[[ev(col.get(m,B.zero))for col in cols]for m in std]
    def rref(rows,n):
        A=[row[:]for row in rows];k=0;piv=[]
        for col in range(n):
            hit=next((j for j in range(k,len(A))if A[j][col]),None)
            if hit is None:continue
            A[k],A[hit]=A[hit],A[k];iv=G.one/A[k][col];A[k]=[c*iv for c in A[k]]
            for j in range(len(A)):
                if j!=k and A[j][col]:a=A[j][col];A[j]=[x-a*y for x,y in zip(A[j],A[k])]
            piv.append(col);k+=1
            if k==len(A):break
        return A,k,piv
    def null(rows,n):
        A,r,piv=rref(rows,n);out=[]
        for j in range(n):
            if j in piv:continue
            v=[G.zero]*n;v[j]=G.one
            for k,col in enumerate(piv):v[col]=-A[k][j]
            assert all(not sum((a*b for a,b in zip(row,v)),G.zero)for row in rows);out.append(v)
        return out
    MP,MS,MU=matrix(P),matrix({(1,0):B.one}),matrix({(0,1):B.one});ker=null(MP,4);assert len(ker)==1;e=ker[0];pivot=next(j for j,c in enumerate(e)if c)
    image=lambda M:[sum((a*b for a,b in zip(row,e)),G.zero)for row in M]
    se,ue=image(MS),image(MU);s,u=se[pivot]/e[pivot],ue[pivot]/e[pivot];assert all(a==s*b for a,b in zip(se,e))and all(a==u*b for a,b in zip(ue,e))
    p,ps,pu=linear_frame(B);z=[ev(a)+ev(b)*s+ev(c)*u for a,b,c in zip(p,ps,pu)]
    C0,W0,R0=tensor(B,p);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(p,ps)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(p,pu)])
    special=lambda A,D,E:[[ev(a)+ev(b-a)*s+ev(c-a)*u for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(A,D,E)]
    C,W=special(C0,Cs,Cu),special(W0,Ws,Wu);ranks=[];basisrows=None
    for table in parent['all_closed_conic_cover']['conics_monomial_coefficient_tables']:
        from first_I_hi_native_quotient import gaussian_poly
        assert not sum((ev(gaussian_poly(B,item['coefficient']))*s**item['monomial'][0]*u**item['monomial'][1]for item in table),G.zero)
    assert not sum((ev(c)*s**m[0]*u**m[1]for m,c in P.items()),G.zero)
    for word in itertools.product(range(4),repeat=4):
        cyc=word[-1:]+word[:-1];assert W[4*word[0]+word[1]][4*word[2]+word[3]]==G(B(sp.I))*W[4*cyc[0]+cyc[1]][4*cyc[2]+cyc[3]]
    for d in[1,2,3]:
        flat=[[W[4*w[0]+w[1]][4*w[2]+w[3]]for suffix in itertools.product(range(4),repeat=4-d)for w in[prefix+suffix]]for prefix in itertools.product(range(4),repeat=d)]
        rr,rank,piv=rref(flat,4**(4-d));ranks.append(rank)
        if d==2:basisrows=rr[:rank]
    assert ranks[1]<=6
    symmons=list(itertools.combinations_with_replacement(range(4),2));proj=[[row[4*a+b]+(row[4*b+a]if a!=b else 0)for a,b in symmons]for row in basisrows];projection_rank=rref(proj,10)[1];c=ranks[1]-projection_rank
    rr,pr,piv=rref(proj,10);quadrics=rr[:pr];degree3=[tuple(w.count(j)for j in range(4))for w in itertools.combinations_with_replacement(range(4),3)];source=[]
    for q in quadrics:
        for k in range(4):
            row=[G.zero]*20
            for(a,b),v in zip(symmons,q):m=tuple(int(j==a)+int(j==b)+int(j==k)for j in range(4));row[degree3.index(m)]+=v
            source.append(row)
    cubicrank=rref(source,20)[1];syzygies=4*pr-cubicrank
    cc=null(list(map(list,zip(*proj))),len(basisrows));assert len(cc)==c
    comm=[[sum((co*row[j]for co,row in zip(v,basisrows)),G.zero)for j in range(16)]for v in cc]
    for row in comm:assert all(row[4*a+b]+row[4*b+a]==0 for a,b in itertools.product(range(4),repeat=2))
    commpf=comm[0][1]*comm[0][11]-comm[0][2]*comm[0][7]+comm[0][3]*comm[0][6]if c==1 else None
    def enc(x):return[encode_field(x.a),encode_field(x.b)]
    def expression(x):return B.to_sympy(x.a)+sp.sqrt(-7)*B.to_sympy(x.b)
    print('HI_PZERO_ACTUAL_FLATTENINGS',ranks,'projection',projection_rank,'commutator',c,'s',expression(s),'u',expression(u),flush=True)
    print('HI_PZERO_ACTUAL_SYZYGY_DIMENSION',syzygies,'commutator_Pf_nonzero',bool(commpf),flush=True)
    relations=[sum(expression(v)*sp.Symbol('x'+str(a))*sp.Symbol('x'+str(b))for(a,b),v in zip(symmons,row))for row in proj]
    report={'status':'HI_PZERO_ACTUAL_FULL_TENSOR_DISCOVERY','field':'QQ(i,sqrt(-7)),T=5+sqrt(-7);all embeddings retained','T':enc(tau),'S':enc(s),'U':enc(u),'original_top_coordinates':[enc(x)for x in z],'original_full_tensor':[[enc(x)for x in row]for row in W],'both_original_conics_and_main_P_zero_exact':True,'all256_original_cyclic_entries_exact':True,'flattening_ranks':ranks,'actual_full_flattening_relation_basis':[[enc(x)for x in row]for row in basisrows],'actual_symmetric_projection_rank':projection_rank,'actual_commutator_dimension':c,'actual_commutator_generators':[[enc(x)for x in row]for row in comm],'unique_commutator_Pfaffian':enc(commpf)if commpf is not None else None,'symmetric_projection_cubic_rank':cubicrank,'symmetric_projection_linear_syzygy_dimension':syzygies,'commutative_projection_quadrics':list(map(str,relations)),'limits':['This discovery alone makes no new AS claim.','Both square-root conjugates and both h roots are transported by field embeddings and actual reflection.']}
    signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();out=ROOT/'work/first_I_hi_Pzero_actual_tensor.json';assert not out.exists();out.write_text(json.dumps(r,indent=2)+'\n')
