#!/usr/bin/env python3
"""All quarter-root scalar Jordan211 regular loci, with degenerate exclusions."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple22_three_orbits import transform
from verify_unipotent_untwist import WORDS, flatten


def minors3(M):
    return list(dict.fromkeys(s.expand(M[list(a),list(b)].det())
           for a in itertools.combinations(range(M.rows),3)
           for b in itertools.combinations(range(M.cols),3)))


def mod_u(expr,u):
    numerator,denominator=s.fraction(s.cancel(expr))
    assert s.rem(denominator,u*u+s.I,u)!=0
    return s.rem(numerator,u*u+s.I,u)


def contains(H,vector,rows,cols):
    K=H[rows,cols]
    coefficients=K.inv()*vector[rows,:]
    assert (H[:,cols]*coefficients-vector).applyfunc(s.expand)==s.zeros(H.rows,1)


def main():
    basis,markers=coordinate_basis((2,1,1),s.I)
    opposite,markers2=coordinate_basis((2,1,1),-s.I)
    assert basis.cols==30 and markers==markers2 and basis.conjugate().applyfunc(s.expand)==opposite
    c=s.symbols('c0:30');F=flatten(basis,c);weights=[0,1,0,0]
    pw=[weights[j//4]+weights[j%4] for j in range(16)]
    assert all(F[i,j]==0 for i in range(16) for j in range(16) if pw[i]+pw[j]>1)
    idx0=[j for j in range(16) if pw[j]==0];idx1=[j for j in range(16) if pw[j]==1]
    H=F[idx0,idx1]
    top=s.Matrix(16,16,lambda i,j:F[i,j] if pw[i]+pw[j]==1 else 0)
    assert F==-F.T
    M=s.Matrix([[c[11],c[12]],[c[13],c[14]]]);S=s.Matrix([[c[16],c[17]],[c[17],c[22]]])
    D=S.row_join(-s.I*M).col_join((-s.I*M.T).row_join(-s.I*S))
    assert D==H[[1,2,3,6],[2,3,4,5]]
    assert H[[4,5,7,8],2:]==s.zeros(4,4)
    assert H[[4,5,7,8],:2]==s.Matrix([[-c[11],c[11]],[-c[12],c[12]],[-c[13],c[13]],[-c[14],c[14]]])
    u,v,w,q=s.symbols('u v w q');SS=s.Matrix([[u,v],[v,w]])
    records={}
    for name,MM,variables in [('quantum',s.Matrix([[0,1],[q,0]]),[u,v,w,q]),
                              ('jordan',s.Matrix([[1,1],[-1,0]]),[u,v,w]),
                              ('square',s.Matrix([[1,0],[0,0]]),[u,v,w])]:
        DD=SS.row_join(-s.I*MM).col_join((-s.I*MM.T).row_join(-s.I*SS))
        gb=s.groebner(minors3(DD),*variables,extension=s.I)
        if name=='jordan':assert list(gb)==[1]
        if name=='square':assert all(gb.reduce(poly)[1]==0 for poly in [v*v,w*w])
        if name=='quantum':
            expected=[(q+1)*u*v,(q+1)*v*w,(q*q-1)*u,(q*q-1)*w,u*w+s.I*q*q+q*v*v]
            assert all(gb.reduce(s.expand(poly))[1]==0 for poly in expected)
            # q=0 product, q=+/-1 specializations, and the generic family.
            assert list(s.groebner([p.subs(q,0) for p in gb],u,v,w,extension=s.I))==[u,v*v,w]
            gp=s.groebner([p.subs(q,1) for p in gb],u,v,w,extension=s.I)
            assert all(gp.reduce(s.expand(poly))[1]==0 for poly in [u*v,u*w+v*v+s.I,v*w])
            gm=s.groebner([p.subs(q,-1) for p in gb],u,v,w,extension=s.I)
            assert list(gm)==[u*w-v*v+s.I]
        records[name]={'groebner_basis':list(map(str,gb))}
    # M=0,S=0: pure a^2 columns force every remaining highest coefficient zero.
    msvars=[c[j] for j in [11,12,13,14,16,17,22]]
    zero=H.subs({z:0 for z in msvars})
    assert all(zero[i,j]==0 for i in range(1,9) for j in range(2,6))
    assert list(zero[0,2:])==[c[3],c[4],c[5],c[8]]
    assert zero.subs({c[j]:0 for j in [3,4,5,8]}).free_symbols=={c[0]}
    # M=0,S=diag(1,0): absence of a^2 sets c4,c8=0. Rank three
    # would be a three-plane inside span(a,b)^2 and contain a square.
    null=H.subs({**{z:0 for z in msvars},c[16]:1,c[4]:0,c[8]:0})
    assert all(null[i,j]==0 for i in [2,5,6,7,8] for j in range(6))
    rr=[1,3];cc=[2,4];K=null[rr,cc];assert K.det()==-s.I
    residual=(null-null[:,cc]*K.inv()*null[rr,:]).applyfunc(s.expand)
    c0value=c[3]**2+(1-s.I)*c[3]*c[5]
    assert s.expand(residual[0,0]-(c[0]-c0value))==0
    assert s.expand(residual[0,1].subs(c[0],c0value)-s.I*(c[3]-s.I*c[5])**2)==0
    final=null.subs({c[0]:c0value}).subs(c[3],s.I*c[5]).applyfunc(s.expand)
    aa=s.Matrix([1,0,0]);bb=s.Matrix([s.I*c[5],1,0])
    contains(final,s.kronecker_product(aa,bb),rr,cc)
    contains(final,s.kronecker_product(bb,aa),rr,cc)
    records['zero_M']={'rank_two_obstruction':'opposite products a(b+i c5 a),(b+i c5 a)a','rank_three_obstruction':'square in three-dimensional relation plane on a,b'}
    # Square M: c4,c8 are pure a^2 columns. All other relations stay in (a,b)^2.
    square=H.subs({c[11]:1,c[12]:0,c[13]:0,c[14]:0,c[16]:u,c[17]:0,c[22]:0,c[4]:0,c[8]:0})
    assert all(square[i,j]==0 for i in [2,5,6,7,8] for j in range(6))
    assert s.expand(square[[1,3],[2,4]].det()-(1-s.I*u*u))==0
    assert all(mod_u(z,u)==0 for z in (square[:,4]-u*square[:,2])[1:,:])
    assert square[0,4]-u*square[0,2]==c[5]-u*c[3]
    sq=square.subs(c[5],u*c[3]);comb=sq[:,0]+sq[:,1]-(c[3]/u)*sq[:,2]
    assert all(mod_u(z,u)==0 for z in comb[1:,:])
    assert s.expand(comb[0]-((1+s.I)*c[0]-c[3]**2/u))==0
    sq=sq.subs(c[0],c[3]**2/(u*(1+s.I)))
    alpha=c[3]*(1+s.I-s.I*u)/(1-u);shift=s.I*c[3]+u*alpha
    squarevector=s.kronecker_product(s.Matrix([shift,1,0]),s.Matrix([shift,1,0]))
    assert all(mod_u(z,u)==0 for z in squarevector+sq[:,0]-alpha*sq[:,2]/u)
    records['square']['witness']={'unit_relation':'u^2=-I','alpha':str(alpha),'square_linear_form':'b+('+str(shift)+')a'}
    # Rank-one nonsymmetric M is an actual directed three-cycle after shifts.
    product={c[11]:0,c[12]:1,c[13]:0,c[14]:0,c[16]:0,c[17]:0,c[22]:0}
    HP=H.subs(product);rows=[1,5,6];cols=[0,2,5];K=HP[rows,cols];assert K.det()==1
    res=(HP-HP[:,cols]*K.inv()*HP[rows,:]).applyfunc(s.expand)
    from verify_quadruple31_cy_regularity import constant_eliminate
    solved,rem=constant_eliminate(list(res),[c[4],c[5],c[0]])
    assert rem==[] and all(s.expand(solved[k]-value)==0 for k,value in {c[4]:0,c[5]:0,c[0]:(1+s.I)*c[3]*c[8]}.items())
    HP=HP.subs(solved,simultaneous=True)
    bb=s.Matrix([s.I*c[8],1,0]);ccv=s.Matrix([s.I*c[3],0,1])
    for left,right in [(aa,bb),(bb,ccv),(ccv,aa)]:contains(HP,s.kronecker_product(left,right),rows,cols)
    records['product']={'elimination':{str(k):str(z) for k,z in solved.items()},'cycle':['a','b+i c8 a','c+i c3 a']}
    # Remaining invertible M cases and their complete rank-three equations.
    vv=s.Symbol('v',nonzero=True)
    types={
      'quantum':{c[11]:0,c[12]:1,c[13]:s.I*vv*vv,c[14]:0,c[16]:0,c[17]:vv,c[22]:0},
      'symmetric_extra':{c[11]:0,c[12]:1,c[13]:1,c[14]:0,c[16]:1,c[17]:0,c[22]:-s.I}}
    a,b=s.symbols('a b');P=s.Matrix([[1,0,a,b],[0,1,0,0],[0,0,1,0],[0,0,0,1]])
    for name,sub in types.items():
        HH=H.subs(sub);rows=[1,2,5];cols=[0,2,3];K=HH[rows,cols]
        assert s.factor(K.det())==(vv**2 if name=='quantum' else s.I)
        res=(HH-HH[:,cols]*K.inv()*HH[rows,:]).applyfunc(s.expand)
        expected=({c[3]:c[5]/vv,c[4]:s.I*c[8]*vv,c[0]:(1+s.I)*c[5]*c[8]/vv} if name=='quantum' else
                  {c[3]:s.I*c[8],c[4]:c[5],c[0]:(1+s.I)*(c[5]**2+s.I*c[8]**2)/2})
        assert all(s.expand(z.subs(expected,simultaneous=True))==0 for z in res)
        # Necessity at every v!=0: sequential pivots are nonzero monomials in v.
        working=list(res)
        for variable in [c[3],c[4],c[0]]:
            valid=[]
            for equation in working:
                pivot=s.factor(s.diff(equation,variable))
                if pivot==0 or not pivot.free_symbols.issubset({vv}):continue
                if s.cancel(variable-equation/pivot-expected[variable])!=0:continue
                if pivot.free_symbols:
                    numerator,denominator=s.fraction(pivot)
                    assert s.cancel(numerator/vv**s.degree(numerator,vv)).is_number
                    assert s.cancel(denominator/vv**s.degree(denominator,vv)).is_number
                valid.append(equation)
            assert valid
            working=[s.expand(e.subs(variable,expected[variable])) for e in working]
        assert all(s.cancel(e)==0 for e in working)
        vec=top.reshape(256,1).subs(sub).subs(expected,simultaneous=True)
        shifted=transform(basis,markers,vec,P,1)
        if name=='quantum':
            assert s.expand(shifted[5]-(c[5]+b*vv*(vv-s.I)))==0
            assert s.expand(shifted[8]-(c[8]-s.I*a*(vv+1)))==0
        else:
            assert s.expand(shifted[5]-(c[5]-s.I*(a+b)))==0
            assert s.expand(shifted[8]-(c[8]-s.I*a-b))==0
        patterns=[('generic',{c[5]:0,c[8]:0})]
        if name=='quantum':patterns.append(('exceptional',{vv:s.I,c[5]:1,c[8]:0}))
        pbw={}
        for label,last in patterns:
            V=vec.subs(last).applyfunc(s.expand);FF=V.reshape(16,16)
            R,piv=FF.rref();assert len(piv)==6;R=R[:6,:]
            descending=[4,8,9,12,13,14]
            RR=(R[:,descending].inv()*R).applyfunc(s.expand)
            assert RR[:,descending]==s.eye(6)
            assert all(j<descending[i] and j//4<=j%4 for i in range(6) for j in range(16) if j!=descending[i] and RR[i,j]!=0)
            ranks=[]
            for matrix in [V.reshape(4,64),V.reshape(64,4).T]:
                numeric=matrix.subs(vv,1);pivots=list(numeric.rref()[1]);assert len(pivots)==4
                det=s.factor(matrix[:,pivots].det());assert det!=0
                assert not det.free_symbols or s.cancel(det/vv**s.degree(det,vv)).is_number
                ranks.append({'columns':pivots,'minor':str(det)})
            pbw[label]={'relations':[[str(z) for z in RR.row(i)] for i in range(6)],'outer_flattening_minors':ranks}
        records[name+'-regular']={'rank_three_substitution':{str(k):str(z) for k,z in expected.items()},'top_substitution':{str(k):str(z) for k,z in sub.items()},'PBW':pbw}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple211_quarter_regularity_certificate.json'
    out.write_text(json.dumps({'status':'PASS','markers':markers,'top_block':[[str(z) for z in H.row(i)] for i in range(9)],'cases':records,
        'limitations':'Bilinear-congruence exhaustion, filtered PBW sufficiency and growth arguments proved in text; lower-coefficient orbits and independent audit remain.'},ensure_ascii=False,indent=2)+'\n')
    print('PASS: all quarter-root Jordan211 regular top types, all degeneracies, and rank-six PBW criterion')


if __name__=='__main__':main()
