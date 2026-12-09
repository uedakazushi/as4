#!/usr/bin/env python3
"""Fresh h=i conics and complete cubic-rank minor gcd on the T line.

120s/2GiB,at most all210 six-row minors of the actual10x6 cubic matrix.
Finite samples choose minors only;exact Gaussian polynomial Bezout proves
the closed-parameter assertion.No AS sufficiency is inferred here.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive


def compute():
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();T=sp.Symbol('T');domain=sp.QQ_I
    raw=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');ctx=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));conics=[]
    for text in raw['quadrics']:
        q={}
        for m,c in fmpq_mpoly(text,ctx).to_dict().items():
            a,b=int(m[0]),int(m[1]);power=int(m[4])-b+2;assert power>=0 and power%2==0 and a+b<=2
            mon=(a,b,2-a-b);q[mon]=q.get(mon,0)+sp.Rational(str(c))*sp.I**int(m[2])*T**(power//2)
        conics.append({m:sp.Poly(sp.expand(c),T,domain=domain)for m,c in q.items()if sp.expand(c)})
    monomials=[tuple(word.count(j)for j in range(3))for word in itertools.combinations_with_replacement(range(3),3)];cols=[]
    for q in conics:
        for letter in range(3):
            col={}
            for m,c in q.items():mon=tuple(e+int(j==letter)for j,e in enumerate(m));col[mon]=c
            cols.append(col)
    M=sp.Matrix([[cols[j].get(m,sp.Poly(0,T,domain=domain)).as_expr()for j in range(6)]for m in monomials]);prime=1009;imag=469
    def residue(c):
        a,b=sp.expand(c.subs(T,3)).as_real_imag();a,b=map(sp.Rational,[a,b]);return(int(a.p)*pow(int(a.q),-1,prime)+imag*int(b.p)*pow(int(b.q),-1,prime))%prime
    sample=[[residue(M[i,j])for i in range(10)]for j in range(6)];candidates=[]
    orders=[list(range(10)),list(reversed(range(10)))]+[list(range(k,10))+list(range(k))for k in range(1,9)]
    for order in orders:
        A,r=nmod_mat([[row[j]for j in order]for row in sample],prime).rref();assert r==6
        chosen=tuple(sorted(order[next(j for j in range(10)if A[i,j])]for i in range(6)))
        if chosen not in candidates:candidates.append(chosen)
    candidates+= [rows for rows in itertools.combinations(range(10),6)if rows not in candidates];assert len(candidates)==210
    minors=[];weights=[];G=sp.Poly(0,T,domain=domain);stripped=G
    for rows in candidates:
        det=sp.Poly(sp.expand(M.extract(rows,range(6)).det(method='domain-ge')),T,domain=domain)
        if det.is_zero:continue
        if G.is_zero:G=det.monic();weights=[sp.Poly(1/det.LC(),T,domain=domain)]
        else:
            a,b,H=sp.gcdex(G,det);weights=[a*w for w in weights]+[b];G=H
        minors.append((rows,det));assert sum((a*b for a,(rows,b)in zip(weights,minors)),sp.Poly(0,T,domain=domain))==G
        stripped=G
        for point in[0,2,4]:
            factor=sp.Poly(T-point,T,domain=domain)
            while stripped.degree()>0 and stripped.rem(factor).is_zero:stripped=stripped.exquo(factor)
        print('HI_CUBIC_ORIGINAL_MINOR_GCD',len(minors),'degree',G.degree(),'remaining',stripped.degree(),'seconds',time.monotonic()-start,flush=True)
        if stripped.degree()==0:break
    def encode(poly):
        values=[]
        for j in range(max(int(poly.degree()),-1)+1):
            a,b=sp.expand(poly.nth(j)).as_real_imag();values.append([str(a),str(b)])
        return values
    records=[{'original_rows':list(rows),'determinant_coefficients':encode(det),'Bezout_weight_coefficients':encode(weight)}for (rows,det),weight in zip(minors,weights)]
    result={'status':'HI_PROJECTIVE_CONICS_ALL_CLOSED_CUBIC_RANK6'if stripped.degree()==0 else'HI_PROJECTIVE_CONICS_CUBIC_RANK_FINITE_EXCEPTION_WIP',
        'conics_monomial_coefficient_tables':[[{'monomial':list(m),'coefficient':encode(c)}for m,c in sorted(q.items())]for q in conics],
        'cubic_rows':monomials,'cubic_sources':'Q1*s,Q1*u,Q1*v,Q2*s,Q2*u,Q2*v','selected_exact_minors':records,'exact_minor_gcd_coefficients':encode(G),'remaining_gcd_after_0_2_4_coefficients':encode(stripped),'full_Gaussian_polynomial_Bezout_identity_exact':True,
        'limits':['No AS conclusion is made by this discovery alone.','The characteristic-zero actual determinant products and geometric consequences need independent validation.']}
    signal.alarm(0);print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    result=compute();out=ROOT/'work/first_I_hi_projective_conics.json';assert not out.exists();out.write_text(json.dumps(result,indent=2)+'\n')
