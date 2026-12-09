#!/usr/bin/env python3
"""Exact all-closed separation of distinct constructed h planes.

120s/2GiB; at most495 four-row minors for each of three pairs.
The three marked coordinates reduce intersections to a 12x2 system.
"""
import itertools,json,resource,signal,time
import sympy as sp
from first_I_reflected_regular_points import ROOT
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_h_native_projective_frame import linear_frame
from first_I_hi_homogeneous_top_frame import linear_frame as frozen_hi
from first_I_hi_native_quotient import determinant,encode_field


def compute():
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);hs=[B.one,B(sp.I),B(-sp.I)];frames=[linear_frame(B,h)for h in hs];assert frames[1]==frozen_hi(B);reports=[]
    for ia,ib in itertools.combinations(range(3),2):
        p,s,u=frames[ia];pp,ss,uu=frames[ib]
        # h recovery implies S=0,and Z5,Z11 fix the same U,V on both planes.
        M=[[a-b,c-d]for a,b,c,d in zip(p,pp,u,uu)];minors=[];weights=[];g=sp.Poly(0,T,domain=sp.QQ_I)
        for rows in itertools.combinations(range(12),2):
            d=determinant(B,[M[j]for j in rows])
            if not d:continue
            denominator=GaussianMultivariateFraction(B,d.den,B.polynomial_zero,B.polynomial_one,False)
            numerator=sp.Poly(sp.expand(B.to_sympy(d*denominator)),T,domain=sp.QQ_I)
            if g.is_zero:g=numerator.monic();weights=[sp.Poly(1/numerator.LC(),T,domain=sp.QQ_I)]
            else:
                a,b,gnew=sp.gcdex(g,numerator);weights=[a*w for w in weights]+[b];g=gnew
            minors.append((rows,d,numerator));assert sum((w*q for w,(rows,d,q)in zip(weights,minors)),sp.Poly(0,T,domain=sp.QQ_I))==g
            stripped=g
            for t in[0,2,4]:
                while not stripped.is_zero and stripped.degree()>0 and stripped.eval(t)==0:stripped=stripped.exquo(sp.Poly(T-t,T,domain=sp.QQ_I))
            if stripped.degree()==0:break
        report={'root_pair':[str(B.to_sympy(hs[ia])),str(B.to_sympy(hs[ib]))],'minors':[{'original_rows':rows,'native_determinant':encode_field(d),'positive_Bezout_weight':encode_field(B(w.as_expr())*GaussianMultivariateFraction(B,d.den,B.polynomial_zero,B.polynomial_one,False))}for (rows,d,q),w in zip(minors,weights)],'exact_Bezout_gcd':encode_field(B(g.as_expr())),'gcd_factorization':str(sp.factor(g.as_expr(),extension=sp.I)),'remaining_after_0_2_4':str(stripped.as_expr())};reports.append(report);print('H_PLANE_INTERSECTION',report['root_pair'],report['gcd_factorization'],flush=True)
    signal.alarm(0);print('H_CLOSED_PLANE_SEPARATION_DISCOVERY',time.monotonic()-start,flush=True);return {'status':'H_CLOSED_PLANE_SEPARATION_DISCOVERY','all_three_pairs':reports,'scope':'If remaininggcd is a nonzero constant,the actual projective h planes are disjoint for everyT!=0,2,4.'}


if __name__=='__main__':
    report=compute();out=ROOT/'work/first_I_h_closed_plane_separation.json';assert not out.exists();out.write_text(json.dumps(report,indent=2)+'\n')
