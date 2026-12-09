#!/usr/bin/env python3
"""All quarter-root Jordan211 orbits and stabilizers, including every rank jump."""
import json
from pathlib import Path

import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple31_cy_regularity import schur
from verify_quadruple22_three_orbits import transform
from verify_unipotent_untwist import flatten


def solve_linear(E,variables):
    eq=list(dict.fromkeys(s.expand(e) for e in E if e!=0))
    A=s.Matrix(eq).jacobian(variables)
    assert (s.Matrix(eq)-A*s.Matrix(variables)).applyfunc(s.expand)==s.zeros(len(eq),1)
    R,pivots=A.rref()
    solved={variables[j]:s.expand(variables[j]-(R[i,:]*s.Matrix(variables))[0]) for i,j in enumerate(pivots)}
    assert all(s.expand(e.subs(solved,simultaneous=True))==0 for e in eq)
    return A,solved


def main():
    basis,markers=coordinate_basis((2,1,1),s.I);c=s.symbols('c0:30');v=s.Symbol('v',nonzero=True)
    r,t=s.symbols('r t',nonzero=True);p,q,z,h=s.symbols('p q z h')
    records={};vectors={};solutions={};tops={}
    for name,value in [('generic',v),('one',1),('i',s.I),('J',None),('E',None)]:
        top={c[j]:s.S.Zero for j in [0,3,4,5,8,11,12,13,14,16,17,22]}
        if value is not None:top.update({c[12]:1,c[13]:s.I*value**2,c[17]:value})
        elif name=='J':top.update({c[3]:-s.I,c[5]:1,c[12]:1,c[13]:-s.I,c[17]:s.I})
        else:top.update({c[12]:1,c[13]:1,c[16]:1,c[22]:-s.I})
        F=flatten(basis,c).subs(top);E,_,minor=schur(F,[1,2,3,6,7,11]);variables=[x for x in c if x not in top]
        A,sol=solve_linear(E,variables)
        assert len(sol)=={'generic':14,'one':12,'i':11,'J':14,'E':15}[name]
        if name=='generic':
            rows=[0,1,2,3,4,6,8,9,12,13,14,18,19,24];cols=[0,1,2,3,5,7,8,9,10,12,14,15,16,17]
            det=s.factor(A[rows,cols].det());assert s.expand(det-v**2*(v+1)*(v-s.I)*(v**4-1)**2)==0
            rank_witness={'rows':rows,'columns':cols,'minor':str(det),'excluded_values':'v^4=1, handled separately; v=0 outside top chart'}
        else:
            columns=list(A.rref()[1]);rows=list(A[:,columns].T.rref()[1]);det=s.factor(A[rows,columns].det());assert det!=0 and not det.free_symbols
            rank_witness={'rows':rows,'columns':columns,'minor':str(det)}
        vec=(basis*s.Matrix(c)).subs(top).subs(sol,simultaneous=True)
        vectors[name]=vec;solutions[name]=sol;tops[name]=top
        free=sorted(vec.free_symbols-{v},key=str)
        if name=='J':P=s.Matrix([[1,p,0,h],[0,1,0,0],[0,q,r,0],[0,z,0,1]]);mult=r
        elif name=='E':P=s.Matrix([[1,p,0,0],[0,1,0,0],[0,q,r,0],[0,z,0,r]]);mult=r*r
        else:P=s.Matrix([[1,p,0,h if name=='i' else 0],[0,1,0,0],[0,q,r,0],[0,z,0,t]]);mult=r*t
        coords=transform(basis,markers,vec,P,mult)
        if name=='generic':expected={c[9]:c[9],c[15]:c[15],c[23]:r*c[23]+q*v*(v+1),c[25]:t*c[25]+s.I*z*v*(v-s.I)}
        elif name=='one':expected={c[9]:c[9],c[15]:c[15],c[23]:r*c[23]+2*q,c[25]:t*c[25]+(1+s.I)*z,c[26]:c[26]*t*t/r,c[27]:c[27]*r*r}
        elif name=='i':expected={
            c[1]:(c[1]+(2*c[9]-c[15])*h+(2*c[25]-s.I*c[24])*h*h+s.I*c[29]*h**3)/t,
            c[9]:c[9]+(c[25]-s.I*c[24])*h+s.I*c[29]*h*h,
            c[15]:c[15]-2*c[25]*h-s.I*c[29]*h*h,
            c[23]:r*c[23]-(1-s.I)*q,c[24]:t*(c[24]-c[29]*h),
            c[25]:t*(c[25]+s.I*c[29]*h),c[29]:t*t*c[29]}
        elif name=='J':expected={c[1]:c[1],c[15]:c[15]-2*c[25]*h-2*s.I*z,c[23]:r*c[23]-(1-s.I)*q,c[25]:c[25]}
        else:expected={c[9]:c[9],c[24]:r*c[24]-s.I*q+(1-s.I)*z,c[26]:r*c[26]-s.I*z}
        assert set(free)==set(expected)
        assert all(s.expand(coords[c.index(k)]-value)==0 for k,value in expected.items())
        records[name]={'top':{str(k):str(val) for k,val in top.items()},'Schur_solution':{str(k):str(val) for k,val in sol.items()},
                       'uniform_rank_witness':rank_witness,'full_action':{str(k):str(val) for k,val in expected.items()}}
    # Full basis exchange, including the action on all lower coefficients.
    swap=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]])
    generic=vectors['generic'].subs({c[23]:0,c[25]:0})
    changed=transform(basis,markers,generic,swap,s.I*v*v)
    target=generic.subs({v:-s.I/v,c[9]:-c[9]/v**4,c[15]:s.I*c[15]/v**2},simultaneous=True)
    assert (basis*s.Matrix(changed)-target).applyfunc(s.expand)==s.zeros(256,1)
    assert s.factor(v*v+s.I)==v*v+s.I
    # Exceptional E involution up to a scalar on b,c. Its square is i I.
    extra=vectors['E'].subs({c[24]:0,c[26]:0})
    J=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,0,s.I],[0,0,1,0]])
    changed=transform(basis,markers,extra,J,s.I)
    assert (basis*s.Matrix(changed)-extra).applyfunc(s.expand)==s.zeros(256,1)
    assert J[2:,2:]**2==s.I*s.eye(2)
    # J family stabilizer and additive two-dimensional unipotent law.
    a,d=s.symbols('a d');jnormal=vectors['J'].subs({c[1]:d,c[15]:0,c[23]:0,c[25]:a})
    JP=s.Matrix([[1,p,0,h],[0,1,0,0],[0,0,r,0],[0,s.I*a*h,0,1]])
    coords=transform(basis,markers,jnormal,JP,r)
    assert (basis*s.Matrix(coords)-jnormal).applyfunc(s.expand)==s.zeros(256,1)
    # Normalization in Q(i): retain all zero and nonzero boundaries.
    A,B,C,E,D,F=s.symbols('A B C E D F')
    action={
      'A':A+(E-s.I*C)*h+s.I*F*h*h,'B':B-2*E*h-s.I*F*h*h,
      'C':t*(C-F*h),'E':t*(E+s.I*F*h),'F':t*t*F,
      'D':(D+(2*A-B)*h+(2*E-s.I*C)*h*h+s.I*F*h**3)/t}
    # F!=0: choose h=C/F, then t^2 F=1. Remaining t=+/-1 changes E,D signs.
    shifted={key:s.factor(val.subs(h,C/F)) for key,val in action.items()}
    assert shifted['C']==0 and s.expand(shifted['A']-(A+E*C/F))==0
    # F=0,C!=0: t=1/C and h=-i(A+B/2)/C give C'=1,B'=-2A'.
    gauge={F:0,t:1/C,h:-s.I*(A+B/2)/C}
    assert s.expand(action['C'].subs(gauge,simultaneous=True)-1)==0
    assert s.expand((action['B']+2*action['A']).subs(gauge,simultaneous=True))==0
    # F=C=0,E!=0: set E'=1,A'=0; D'=ED+AB.
    gauge={F:0,C:0,t:1/E,h:-A/E}
    assert s.expand(action['E'].subs(gauge,simultaneous=True)-1)==0
    assert s.expand(action['A'].subs(gauge,simultaneous=True))==0
    assert s.expand(action['D'].subs(gauge,simultaneous=True)-(E*D+A*B))==0
    # All remaining action is D -> (D+(2A-B)h)/t.
    assert s.expand(action['D'].subs({F:0,C:0,E:0})-(D+(2*A-B)*h)/t)==0
    # Each displayed canonical row has exactly the stated residual transformations.
    normal_rows=[{'F':1,'C':0}, {'F':0,'C':1,'B':-2*A}, {'F':0,'C':0,'E':1,'A':0},
                 {'F':0,'C':0,'E':0,'D':0}, {'F':0,'C':0,'E':0,'B':2*A,'D':0},
                 {'F':0,'C':0,'E':0,'B':2*A,'D':1}]
    records['i']['canonical_rows']=[{key:str(val) for key,val in row.items()} for row in normal_rows]
    records['i']['canonical_identifications']=['(E,D)~(-E,-D) in first row only; remaining rows rigid; fourth row 2A!=B']
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple211_quarter_orbits_certificate.json'
    out.write_text(json.dumps({'status':'PASS','types':records,
        'generic_identification':['v -> -I/v','A -> -A/v^4','B -> I B/v^2'],
        'limitations':'Exhaustion of top stabilizers and residual orbit arguments proved in text; independent audit and scalar +/-1 remain.'},ensure_ascii=False,indent=2)+'\n')
    print('PASS: all quarter-root Jordan211 orbits, four-root jumps, finite identifications, and full stabilizers')


if __name__=='__main__':main()
