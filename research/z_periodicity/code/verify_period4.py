#!/usr/bin/env python3
"""Exact audit of a 14641 AS-regular Z-algebra of minimal period four."""
from itertools import product, combinations
import json
import sympy as s
from nc_rewrite import Reduction, require, clean, addto
I=s.I
pr=[]; dr=[]
for n in range(4):
    h=I**n
    # Primal order W,Y,Z,X.
    pr.append({(1,0):{(0,1):-I},(2,0):{(0,2):I},(2,1):{(1,2):-I},
      (3,0):{(0,3):1,(1,1):2*I/h,(1,2):-3*h*h,(2,2):h},
      (3,1):{(1,3):1,(0,0):-2*I*h,(0,2):-3*h*h,(2,2):1/h},
      (3,2):{(2,3):1,(0,0):2*I/h,(0,1):-3*h*h,(1,1):h}})
    # Dual order x,z,y,w (different from the primal order).
    dr.append({(0,0):{},(3,3):{(0,2):2*I*h,(0,1):-2*I/h},
      (2,2):{(0,3):-2*I/h,(0,1):-h},(1,1):{(0,3):-h,(0,2):-1/h},
      (3,2):{(2,3):I,(0,1):3*h*h},(3,1):{(1,3):-I,(0,2):3*h*h},
      (2,1):{(1,2):I,(0,3):3*h*h},
      (3,0):{(0,3):-1},(2,0):{(0,2):-1},(1,0):{(0,1):-1}})
A=Reduction(pr); E=Reduction(dr)
A.check_order(); E.check_order()
report={'primal_critical_pairs':A.ambiguities(),'dual_critical_pairs':E.ambiguities()}
require(report['primal_critical_pairs']==16,'primal count')
require(report['dual_critical_pairs']==80,'dual count')
pairs=list(product(range(4),repeat=2))
def matrix(rules,dual=False):
    rows=[]
    for w,rhs in rules.items():
        rel={w:1}
        for v,c in rhs.items(): addto(rel,v,-c)
        if dual: rel={tuple(3-j for j in v):c for v,c in rel.items()}
        rows.append([rel.get(v,0) for v in pairs])
    return s.Matrix(rows)
for n in range(4):
    R,D=matrix(pr[n]),matrix(dr[n],True)
    require(R.rank()==6 and D.rank()==10,'rank')
    require((R*D.T).applyfunc(s.expand)==s.zeros(6,10),'orthogonality')
report['relation_duality']='PASS at all four starts'
bases={p:list(combinations(range(4),p)) for p in range(5)}
top=(0,1,2,3)
report['pairing_determinants']={}
for n in range(4):
    for p in range(5):
        G=s.Matrix([[E.nf(a+b,n).get(top,0) for b in bases[4-p]] for a in bases[p]])
        det=s.simplify(G.det())
        require(det!=0, 'Frobenius')
        report['pairing_determinants'][f'{n}:{p},{4-p}']=str(det)
# Finite associative products of total length <=4; larger ones vanish by PBW.
count=0
for n in range(4):
    for p,q,r in product(range(5),repeat=3):
        if p+q+r>4: continue
        for a,b,c in product(bases[p],bases[q],bases[r]):
            left={};right={}
            for w,coef in E.nf(a+b,n).items():
                for v,z in E.nf(w+c,n).items(): addto(left,v,coef*z)
            for w,coef in E.nf(b+c,(n+p)%4).items():
                for v,z in E.nf(a+w,n).items(): addto(right,v,coef*z)
            require(clean(left)==clean(right),'associativity')
            count+=1
report['associativity_checks']=count
# Compute the opposite point using kernels of the original six relations,
# not an independently typed list of bilinear equations.
Q=s.Rational
P0=[(0,0,0,1),(1,1,0,-2),(1,2,0,-(9+7*I)/2),
    (1,0,1,-3*(1+I)/2),(1,0,2,-5*(1+I)/2),
    (0,1,1,-1),(0,1,2,(-9+7*I)/4)]
P2=[(0,0,0,1),(1,-1,0,2*I),(1,-2,0,(7+9*I)/2),
    (1,0,-1,-(1+I)/2),(1,0,-2,3*(1+I)/2),
    (0,1,-1,-I),(0,1,-2,(7-9*I)/4)]
# Ensure every rational entry remains exact (the displayed integer -2 is harmless).
P0=[s.Matrix(p) for p in P0];P2=[s.Matrix(p) for p in P2]
for n,points in [(0,P0),(2,P2)]:
    R=matrix(pr[n]); qs=[]
    for p in points:
        M=s.Matrix(6,4,lambda a,b:sum(R[a,4*j+b]*p[j] for j in range(4)))
        ker=M.nullspace()
        require(len(ker)==1,f'point kernel {n,p}')
        q=ker[0];require((M*q).applyfunc(s.simplify)==s.zeros(6,1),'point substitution')
        qs.append([str(s.simplify(c)) for c in q])
    report[f'partners_{n}']=qs
    dets=[s.simplify(s.Matrix.hstack(*(points[j] for j in J)).det()) for J in combinations(range(7),4)]
    report[f'zero_four_point_minors_{n}']=sum(d==0 for d in dets)
    if n==0: require(all(d!=0 for d in dets),'P0 general position')
    else: require(sum(d==0 for d in dets)>0,'P2 coplanarity')
require(all(P2[j][0]+P2[j][1]+P2[j][2]==0 for j in (0,1,3,5)),'explicit plane')
# Check the displayed integer table, not only nonvanishing.
expected_imag=[16,34,61,52,90,-7,-2,-13,-20,-31,-20,-42,-13,-24,-11]
actual_imag=[s.simplify(s.im(4*s.Matrix.hstack(*(P0[j] for j in J)).det()))
             for J in combinations(range(1,7),4)]
require(actual_imag==expected_imag,'printed determinant table')
report['printed_minor_table']='PASS'

# Exhaustive support argument is in manuscript; here verify the edge equations
# using a symbolic ratio and the exact kernel eliminations.
t=s.symbols('t');x,xp=s.symbols('x xp')
for n in (0,2):
    h=I**n
    for edge in ('WY','WZ','YZ'):
        if edge=='WY':
            p=s.Matrix([1,t,0,x]); q=s.Matrix([1,I*t,0,xp])
            xv=(-2*I*h+2*t**3/h)/((I-1)*t)
        elif edge=='WZ':
            p=s.Matrix([1,0,t,x]); q=s.Matrix([1,0,-I*t,xp])
            xv=-(2*I/h+I*h*t**3)/((1+I)*t)
        else:
            p=s.Matrix([0,1,t,x]); q=s.Matrix([0,1,I*t,xp])
            xv=(h-I*t**3/h)/((I-1)*t)
        rv=matrix(pr[n])*s.Matrix([p[a]*q[b] for a,b in pairs])
        nonconstant=[j for j in range(6) if rv[j].has(xp)]
        require(nonconstant, 'xp equation')
        xpv=s.solve(rv[nonconstant[0]].subs(x,xv),xp)[0]
        f=t*t-3*h*t+2
        for z in rv.subs({x:xv,xp:xpv},simultaneous=True):
            numerator=s.together(s.expand(z)).as_numer_denom()[0]
            require(s.rem(numerator,f,t)==0,'edge quadratic')
report['status']='PASS; the manuscript supplies exhaustion and homological arguments'
print(json.dumps(report,indent=2,ensure_ascii=False))
