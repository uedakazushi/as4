#!/usr/bin/env python3
"""Full orbits for Jordan, symmetric, and quarter-root highest-weight types."""
import json
from pathlib import Path

import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple31_cy_regularity import schur, constant_eliminate
from verify_triple31_jordan import act
from verify_unipotent_untwist import WORDS, flatten


def same_ideal(left,right,variables):
    L=s.groebner(left,*variables,extension=s.I)
    R=s.groebner(right,*variables,extension=s.I)
    assert all(L.reduce(s.expand(p))[1]==0 for p in right)
    assert all(R.reduce(s.expand(p))[1]==0 for p in left)


def transform(basis,markers,vector,Q,multiplier):
    f={w:z for w,z in zip(WORDS,vector) if z!=0}
    transformed=act(f,[Q]*4)
    coords=[s.expand(transformed.get(tuple(map(int,m)),0)/multiplier) for m in markers]
    rebuilt=basis*s.Matrix(coords)
    assert all(s.expand(transformed.get(w,0)-multiplier*rebuilt[j])==0 for j,w in enumerate(WORDS))
    return coords


def centralizer(P,p,q,z,h):
    Q=s.zeros(4);U=[0,2];W=[1,3]
    for i in range(2):
        for j in range(2):Q[U[i],U[j]]=Q[W[i],W[j]]=P[i,j]
    for value,i,j in [(p,0,0),(q,0,1),(z,1,0),(h,1,1)]:Q[U[i],W[j]]=value
    N=s.zeros(4);N[0,1]=N[2,3]=1
    assert Q*N==N*Q and s.factor(Q.det()-P.det()**2)==0
    return Q


def main():
    c=s.symbols('c0:26');p,q,z,h=s.symbols('p q z h');r=s.Symbol('r',nonzero=True)
    records={}
    for name,lam,topv in [('jordan',1,(1,1,-1,0)),('quarter',-1,(0,1,s.I,0)),('symmetric',1,(0,1,1,0))]:
        basis,markers=coordinate_basis((2,2),lam);F=flatten(basis,c)
        top={c[j]:0 for j in [3,5,9,11,13,16,20,21,23,25]}
        if name=='jordan':top.update({c[3]:1,c[5]:1,c[9]:-1,c[13]:-1,c[16]:1})
        elif name=='quarter':top.update({c[13]:-s.I,c[16]:1})
        else:top.update({c[13]:1,c[16]:1})
        F=F.subs(top);ids=[0,1,3,4,5,9] if name=='jordan' else [1,2,3,6,7,11]
        E,_,minor=schur(F,ids);assert minor==(-9 if name=='jordan' else (1 if name=='quarter' else -1))
        order=[c[j] for j in ([1,10,12,14,15,17,18,19,24,7] if name=='jordan' else ([0,1,10,17,18,19,2,24,4,7] if name=='quarter' else [1,10,17,18,19,2,4,7]))]
        eliminated,residual=constant_eliminate(list(E),order)
        if name=='jordan':
            assert any(s.expand(e/c[22]**2).is_number and e!=0 for e in residual)
            assert all(s.expand(e.subs(c[22],0))==0 for e in residual)
            eliminated={k:s.expand(v.subs(c[22],0)) for k,v in eliminated.items()};eliminated[c[22]]=s.S.Zero
            vector=(basis*s.Matrix(c)).subs(top).subs(eliminated,simultaneous=True)
            coords=transform(basis,markers,vector,centralizer(s.Matrix([[1,r],[0,1]]),p,q,z,h),1)
            expected={c[0]:c[0]+2*c[4]*r*r-2*c[4]*r+2*c[6]*r*r+2*c[6]*r+4*p*r-4*q,
                      c[2]:c[2],c[4]:-c[4]*r+c[4]-c[6]*r+h-p-r*z+z,
                      c[6]:c[4]*r+c[6]*r+c[6]-h+p+r*z+z,c[8]:c[8]+z}
            assert vector.free_symbols==set(expected)
            assert all(s.expand(coords[c.index(k)]-v)==0 for k,v in expected.items())
            assert s.expand(coords[4]+coords[6]-2*coords[8]-(c[4]+c[6]-2*c[8]))==0
            gauge={r:0,z:-c[8],h:p-c[4]+c[8],q:c[0]/4}
            assert all(s.expand(coords[j].subs(gauge,simultaneous=True))==0 for j in [0,4,8])
            A,B=s.symbols('A B');normal=vector.subs({c[0]:0,c[4]:0,c[8]:0,c[6]:A,c[2]:B})
            canonical={c[1]:-A*B/2,c[2]:B,c[3]:1,c[5]:1,c[6]:A,c[9]:-1,c[12]:A,c[13]:-1,c[14]:-A*B,c[16]:1}
            assert normal==basis*s.Matrix([canonical.get(var,0) for var in c])
            stab=centralizer(s.Matrix([[1,r],[0,1]]),p,p*r+A*(r*r+r)/2,0,p+A*r)
            fixed=transform(basis,markers,normal,stab,1)
            assert all(s.expand(fixed[j]-canonical.get(c[j],0))==0 for j in range(26))
            rr,pp=s.symbols('rr pp');second=stab.subs({r:rr,p:pp},simultaneous=True)
            assert (stab*second-stab.subs({r:r+rr,p:p+pp},simultaneous=True)).applyfunc(s.expand)==s.zeros(4)
            records[name]={'elimination':{str(k):str(v) for k,v in eliminated.items()},'action':{str(k):str(v) for k,v in expected.items()},'normal_coefficients':{str(k):str(v) for k,v in canonical.items()},'moduli':'k^2','automorphisms':'G_m x G_a^2','stabilizer_matrix':[[str(t) for t in stab.row(i)] for i in range(4)]}
            continue
        desired=( [c[15]*(c[12]+s.I*c[15]+c[8])] if name=='quarter' else
                  [c[12]*c[24],c[0]*c[8],c[0]*c[24]+c[15]*(c[12]+c[8]-c[15])] )
        variables=sorted(set().union(*(e.free_symbols for e in residual+desired)),key=str)
        same_ideal(residual,desired,variables)
        vector=(basis*s.Matrix(c)).subs(top).subs(eliminated,simultaneous=True)
        coords=transform(basis,markers,vector,centralizer(s.diag(1,r),p,q,z,h),r*r)
        if name=='quarter':
            expected={c[12]:c[12],c[8]:c[8],c[15]:c[15],c[6]:(c[6]+(1-s.I)*q)/r,
                      c[22]:r*c[22]-(1+s.I)*z,
                      c[14]:c[14]+2*c[15]*(h/r-p)+(-2-2*s.I)*c[22]*q+(-2+2*s.I)*c[6]*z/r+4*s.I*q*z/r}
            gauge={q:-(1+s.I)*c[6]/2,z:(1-s.I)*r*c[22]/2}
            assert s.expand(coords[14].subs(gauge,simultaneous=True)-(c[14]+2*s.I*c[6]*c[22]+2*c[15]*(h/r-p)))==0
        else:
            expected={c[0]:c[0]/r**2,c[24]:c[24]*r**2,c[12]:c[12],c[8]:c[8],c[15]:c[15],
                      c[6]:(c[6]-2*q)/r,c[22]:r*c[22]-2*z,c[14]:c[14]+2*c[15]*(h/r-p)}
            gauge={q:c[6]/2,z:r*c[22]/2}
        assert vector.free_symbols==set(expected)
        assert all(s.expand(coords[c.index(k)]-v)==0 for k,v in expected.items())
        assert all(s.expand(coords[j].subs(gauge,simultaneous=True))==0 for j in [6,22])
        a,b,t,d,X,Y=s.symbols('a b t d X Y')
        normal=vector.subs({c[6]:0,c[22]:0,c[12]:a,c[8]:b,c[15]:t,c[14]:d,c[0]:X,c[24]:Y})
        canonical={c[8]:b,c[10]:-b,c[12]:a,c[14]:d,c[15]:t,c[16]:1}
        canonical.update({c[7]:s.I*a*b,c[13]:-s.I} if name=='quarter' else {c[0]:X,c[7]:X*Y+a*b,c[13]:1,c[24]:Y})
        assert (normal-basis*s.Matrix([canonical.get(var,0) for var in c])).applyfunc(s.expand)==s.zeros(256,1)
        normal_action=transform(basis,markers,normal,centralizer(s.diag(1,r),p,0,0,h),r*r)
        if name=='symmetric':
            swap=s.Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
            swapped=transform(basis,markers,normal,swap,1)
            wanted={c[0]:Y,c[24]:X,c[12]:b,c[8]:a,c[15]:t,c[14]:-d}
            assert all(s.expand(swapped[c.index(k)]-v)==0 for k,v in wanted.items())
            conditions=[a*Y,X*b,X*Y+t*(a+b-t)]
            normal_rows=[{X:1,Y:t*t,a:0,b:0,d:0},{X:1,Y:0,a:t,b:0,d:0},
                         {X:0,Y:0,b:t-a,d:0},{t:0,X:1,Y:0,b:0},{t:0,X:0,Y:0}]
            assert all(all(s.expand(e.subs(row,simultaneous=True))==0 for e in conditions) for row in normal_rows)
            records[name]={'elimination':{str(k):str(v) for k,v in eliminated.items()},'conditions':list(map(str,desired)),
                           'action':{str(k):str(v) for k,v in expected.items()},'normal_coefficients':{str(k):str(v) for k,v in canonical.items()},
                           'normal_rows':[{str(k):str(v) for k,v in row.items()} for row in normal_rows],
                           'moduli':'2 k* disjoint union (k* x k) disjoint union k^2 disjoint union k^3/C2',
                           'swap':{str(k):str(v) for k,v in wanted.items()},
                           'full_automorphisms':'rho C(diag(1,r),diag(p,h)), plus rho C(diag(1,r),diag(p,h)) S when displayed stabilizer equations hold'}
        else:
            assert s.expand(normal_action[14]-(d+2*t*(h/r-p)))==0
            records[name]={'elimination':{str(k):str(v) for k,v in eliminated.items()},'conditions':list(map(str,desired)),
                           'action':{str(k):str(v) for k,v in expected.items()},'normal_coefficients':{str(k):str(v) for k,v in canonical.items()},
                           'moduli':'k^3 disjoint union (k x k*)','automorphisms':['G_m^2 x G_a^2','G_m^2 x G_a']}
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple22_three_orbits_certificate.json'
    out.write_text(json.dumps({'status':'PASS','types':records,'limitations':'Alternating highest-weight CY type and independent audit remain.'},ensure_ascii=False,indent=2)+'\n')
    print('PASS: complete Jordan, symmetric, and quarter highest-weight orbits with full automorphisms')


if __name__=='__main__':main()
