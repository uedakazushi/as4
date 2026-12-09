#!/usr/bin/env python3
"""Uniform scalar +/-1 Jordan211 regularity and cubic-intersection obstruction."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_unipotent_untwist import WORDS, flatten, peel_squares
from verify_quadruple31_cy_regularity import constant_eliminate


def rect_schur(H,rows,cols):
    K=H[rows,cols]
    return (H-H[:,cols]*K.inv()*H[rows,:]).applyfunc(s.expand),s.factor(K.det())


def main():
    records={};m=s.Symbol('m',nonzero=True)
    for lam in [1,-1]:
        basis,markers=coordinate_basis((2,1,1),lam);c=s.symbols('c0:'+str(basis.cols));original=flatten(basis,c)
        F,squares=peel_squares(original,c)
        assert F==original.subs(c[3],0) and squares==[{'c3':'0'}]
        pw=[(j//4==1)+(j%4==1) for j in range(16)]
        assert all(F[i,j]==0 for i in range(16) for j in range(16) if pw[i]+pw[j]>1)
        idx0=[j for j in range(16) if pw[j]==0];idx1=[j for j in range(16) if pw[j]==1]
        H=F[idx0,idx1];top=s.Matrix(16,16,lambda i,j:F[i,j] if pw[i]+pw[j]==1 else 0)
        M=s.Matrix([[c[12],c[13]],[c[14],c[15]]]);ss=c[18]
        D=H[[1,2,3,6],[2,3,4,5]];assert D==-D.T
        pf=s.expand(D[0,1]*D[2,3]-D[0,2]*D[1,3]+D[0,3]*D[1,2])
        assert s.expand(pf-(lam*ss*ss-M.det()))==0
        assert H[[4,5,7,8],2:]==s.zeros(4,4)
        # Zero M forces s=0 by rank D, then all highest columns are a^2.
        zero=H.subs({c[j]:0 for j in [12,13,14,15,18]})
        assert all(zero[i,j]==0 for i in range(1,9) for j in range(2,6))
        zero=zero.subs({c[j]:0 for j in [4,5,6,9]})
        assert zero==s.zeros(9,6) if lam==-1 else zero.subs(c[0],0)==s.zeros(9,6)
        # Square M has image supported on span(a,b)^2, of rank at least three.
        square={c[12]:1,c[13]:0,c[14]:0,c[15]:0,c[18]:0}
        HH=H.subs(square);res,det=rect_schur(HH,[1,3,4],[0,2,4]);assert det==1
        sub,remaining=constant_eliminate(list(res),[c[5],c[9]])
        assert sub=={c[5]:0,c[9]:0} and remaining==[]
        HH=HH.subs(sub)
        assert all(HH[i,j]==0 for i in [2,5,6,7,8] for j in range(6))
        # Product M: full cubic relation spaces, with no algebra embedding assumption.
        product={c[12]:0,c[13]:1,c[14]:0,c[15]:0,c[18]:0}
        HH=H.subs(product);rows=[1,5,6];cols=[0,2,5]
        res,det=rect_schur(HH,rows,cols);assert det==-1
        sub,remaining=constant_eliminate(list(res),[c[5],c[6]])
        assert sub=={c[5]:0,c[6]:0} and remaining==[]
        HH=HH.subs(sub);R=HH[:,cols]
        assert (HH-R*HH[rows,cols].inv()*HH[rows,:]).applyfunc(s.expand)==s.zeros(9,6)
        aa=s.Matrix([1,0,0]);bb=s.Matrix([lam*c[9],1,0]);cc=s.Matrix([-lam*c[4],0,1])
        curvature=c[0]+2*c[4]*c[9] if lam==1 else s.S.Zero
        r1=s.kronecker_product(aa,bb);r2=s.kronecker_product(cc,aa)
        r3=s.kronecker_product(bb,cc)+curvature*s.kronecker_product(aa,aa)
        for relation in [r1,r2,r3]:
            assert (R*HH[rows,cols].inv()*relation[rows,:]-relation).applyfunc(s.expand)==s.zeros(9,1)
        tensor1=s.kronecker_product(cc,r1)
        tensor2=s.kronecker_product(aa,r3)+s.kronecker_product(bb,r2)
        assert tensor1==s.kronecker_product(r2,bb)
        assert (tensor2-s.kronecker_product(r1,cc)-s.kronecker_product(r3,aa)).applyfunc(s.expand)==s.zeros(27,1)
        assert s.Matrix.hstack(tensor1,tensor2)[[19,5],:].det()==1
        cubic=s.kronecker_product(R,s.eye(3)).row_join(s.kronecker_product(s.eye(3),R))
        echelon,pivots=cubic.rref();rank=len(pivots)
        assert rank==(16 if lam==1 else 15)
        # Retain the original polynomial matrix; every specialization has rank <= this.
        free=sorted(cubic.free_symbols,key=str)
        assert all(s.denom(z)==1 for z in cubic)
        base=cubic.subs({var:2+j for j,var in enumerate(free)})
        assert base.rank()==rank
        prodtop=top.subs(product).subs(sub).reshape(4,64)
        ucolumns=[j for j,word in enumerate(itertools.product(range(4),repeat=3)) if word.count(1)==1]
        contractions=prodtop[[0,2,3],ucolumns]
        zero=contractions.subs({var:0 for var in contractions.free_symbols});selected=list(zero.rref()[1]);assert len(selected)==3
        contraction_minor=s.factor(contractions[:,selected].det());assert contraction_minor!=0 and not contraction_minor.free_symbols
        product_record={'cubic_relation_matrix':[[str(z) for z in cubic.row(i)] for i in range(27)],
                        'generic_cubic_rank':rank,'uniform_W3_lower_bound':18-rank,
                        'three_outer_contractions_minor':str(contraction_minor),
                        'contraction_columns':[ucolumns[j] for j in selected],
                        'uniform_A3_lower_bound':16+3+18-rank,
                        'explicit_shifted_relations':['a B','C a','B C + kappa a^2'],
                        'B':str(bb.T),'C':str(cc.T),'kappa':str(curvature),
                        'two_uniform_W3_tensors':['C a B','a B C + B C a + kappa a^3'],'independence_minor':1}
        # All nondegenerate M/s normal forms, retaining every c0,c6,c9 parameter.
        cases={'quantum':{c[12]:0,c[13]:m,c[14]:-lam/m,c[15]:0,c[18]:1}}
        for zz in ([s.S.One,-s.S.One] if lam==1 else [s.I,-s.I]):
            cases['jordan_'+str(zz)]={c[12]:1,c[13]:zz,c[14]:-zz,c[15]:0,c[18]:1}
        regular={}
        for name,values in cases.items():
            HH=H.subs(values);rows=[1,2,5] if name=='quantum' else [1,2,4];cols=[0,2,3]
            res,det=rect_schur(HH,rows,cols);assert det==(m if name=='quantum' else 1)
            expected=({c[4]:m*c[6],c[5]:lam*c[9]/m} if name=='quantum' else
                      {c[4]:values[c[13]]*c[6]-c[9],c[5]:values[c[13]]*c[9]})
            assert all(s.expand(e.subs(expected,simultaneous=True))==0 for e in res)
            working=list(res)
            for variable in [c[5],c[4]]:
                possible=[e for e in working if s.diff(e,variable)!=0 and s.diff(e,variable).free_symbols.issubset({m})
                          and s.cancel(variable-e/s.diff(e,variable)-expected[variable])==0]
                assert possible
                working=[s.expand(e.subs(variable,expected[variable])) for e in working]
            assert all(e==0 for e in working)
            FF=top.subs(values).subs(expected,simultaneous=True);ids=[1,2,3,6,7,11];descending=[4,8,9,12,13,14]
            RR=FF[ids,:];pivot=s.factor(RR[:,descending].det());assert pivot==lam
            RR=(RR[:,descending].inv()*RR).applyfunc(s.expand)
            assert RR[:,descending]==s.eye(6)
            assert all(j<descending[i] and j//4<=j%4 for i in range(6) for j in range(16) if j!=descending[i] and RR[i,j]!=0)
            outside=[]
            for outer in [FF.reshape(4,64),FF.reshape(64,4).T]:
                sample=outer.subs({var:(1 if var==m else 0) for var in outer.free_symbols})
                piv=list(sample.rref()[1]);assert len(piv)==4
                det4=s.factor(outer[:,piv].det());assert det4!=0 and det4.free_symbols.issubset({m})
                if det4.free_symbols:
                    num,den=s.fraction(det4)
                    assert s.cancel(num/m**s.degree(num,m)).is_number and s.cancel(den/m**s.degree(den,m)).is_number
                outside.append({'columns':piv,'minor':str(det4)})
            regular[name]={'M_normalization':{str(k):str(z) for k,z in values.items()},'rank_three_conditions':{str(k):str(z) for k,z in expected.items()},
                           'ordered_relations':[[str(z) for z in RR.row(i)] for i in range(6)],'outer_minor_certificates':outside}
        records[str(lam)]={'candidate_dimension':basis.cols,'markers':markers,'square_elimination':squares,
                           'pfaffian':str(pf),'product_obstruction':product_record,'regular_normalizations':regular}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple211_pm_regularity_certificate.json'
    out.write_text(json.dumps({'status':'PASS','scalars':records,
        'criterion':'c3=0, c18!=0, rank F=6; all degeneracies excluded',
        'limitations':'Cubic-intersection argument and bilinear-congruence exhaustion proved in text; full orbits and independent audit remain.'},ensure_ascii=False,indent=2)+'\n')
    print('PASS: scalar +/-1 Jordan211 complete regularity criterion and uniform cubic-intersection exclusions')


if __name__=='__main__':main()
