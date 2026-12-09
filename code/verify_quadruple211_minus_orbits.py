#!/usr/bin/env python3
"""Scalar -1 Jordan211: all rank jumps, full actions and orbit normalizations."""
import json
from pathlib import Path
import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple31_cy_regularity import schur
from verify_quadruple211_quarter_orbits import solve_linear
from verify_quadruple22_three_orbits import transform
from verify_unipotent_untwist import flatten


def main():
    basis,markers=coordinate_basis((2,1,1),-1);c=s.symbols('c0:34')
    m=s.Symbol('m',nonzero=True);r,t=s.symbols('r t',nonzero=True);p,q,z,h=s.symbols('p q z h')
    records={};vectors={};solutions={};tops={};matrices={}
    for name,value in [('generic',m),('one',1),('i',s.I),('mi',-s.I),('H',1),('Ji',s.I),('Jmi',-s.I)]:
        top={c[j]:s.S.Zero for j in [3,4,5,6,9,12,13,14,15,18]}
        top.update({c[13]:value,c[14]:1/s.sympify(value),c[18]:1})
        if name=='H':top.update({c[4]:1,c[6]:1})
        if name in ['Ji','Jmi']:top[c[12]]=1
        E,_,pivot=schur(flatten(basis,c).subs(top),[1,2,3,6,7,11]);variables=[x for x in c if x not in top]
        assert s.factor(pivot+s.sympify(value)**2)==0
        A,sol=solve_linear(E,variables);matrices[name]=(A,E,variables)
        assert len(sol)=={'generic':20,'one':15,'i':18,'mi':18,'H':19,'Ji':20,'Jmi':20}[name]
        cols=list(A.rref()[1]);rows=list(A[:,cols].T.rref()[1]);det=s.factor(A[rows,cols].det())
        if name=='generic':assert s.factor(det-(m-1)**5*(m+1)**5*(m*m+1)**2*(m**4+1)/m**18)==0
        else:assert det!=0 and not det.free_symbols
        vec=(basis*s.Matrix(c)).subs(top).subs(sol,simultaneous=True);vectors[name]=vec;solutions[name]=sol;tops[name]=top
        free=vec.free_symbols-{m}
        if name=='H':P=s.Matrix([[1,p,0,h],[0,1,0,0],[0,q,r,0],[0,z,0,1]]);mult=r
        elif name in ['Ji','Jmi']:P=s.Matrix([[1,p,0,0],[0,1,0,0],[0,q,r,h],[0,z,0,r]]);mult=r*r
        else:P=s.Matrix([[1,p,0,h if name=='one' else 0],[0,1,0,0],[0,q,r,0],[0,z,0,t]]);mult=r*t
        coords=transform(basis,markers,vec,P,mult)
        if name in ['generic','i','mi']:
            v=s.sympify(value)
            expected={c[10]:c[10],c[17]:c[17],c[24]:r*c[24]-q*(v+1)/v,c[26]:t*c[26]-z*(v-1)/v}
            if name!='generic':expected.update({c[16]:r*c[16]/t,c[23]:t*c[23]/r})
        elif name=='one':expected={
            c[1]:(c[1]+(2*c[10]+c[17])*h+(c[25]+2*c[26])*h*h+c[32]*h**3)/t,
            c[10]:c[10]+(c[25]+c[26])*h+c[32]*h*h,c[17]:c[17]+2*c[26]*h+c[32]*h*h,
            c[19]:r*r*(c[19]+c[29]*h)/t,c[24]:r*c[24]-2*q,
            c[25]:t*(c[25]+c[32]*h),c[26]:t*(c[26]+c[32]*h),c[29]:r*r*c[29],c[32]:t*t*c[32]}
        elif name=='H':expected={c[1]:c[1],c[17]:c[17]+2*c[26]*h-2*z,c[19]:r*r*c[19],c[24]:r*c[24]-2*q,c[26]:c[26]}
        else:
            v=s.sympify(value)
            expected={c[10]:c[10],c[16]:c[16],c[24]:r*c[24]-v*c[26]*h+q*(-1+v)+z,c[26]:r*c[26]-(1+v)*z}
        assert free==set(expected)
        assert all(s.expand(coords[c.index(k)]-v)==0 for k,v in expected.items())
        records[name]={'top':{str(k):str(v) for k,v in top.items()},'Schur_solution':{str(k):str(v) for k,v in sol.items()},
                       'uniform_rank_witness':{'rows':rows,'columns':cols,'minor':str(det)},
                       'full_action':{str(k):str(v) for k,v in expected.items()}}
    # The primitive eighth roots are treated simultaneously over Q[m]/(m^4+1).
    A,E,variables=matrices['generic'];rows=[0,1,2,3,4,5,6,7,9,10,11,12,13,15,16,17,18,19,20]
    cols=[0,1,2,3,4,6,7,9,10,11,12,13,15,17,18,19,20,22,23]
    minor=s.factor(A[rows,cols].det());assert s.factor(minor-2*(m-1)**5*(m+1)**5*(m*m+1)**2/m**16)==0
    assert s.gcd(s.fraction(minor)[0],m**4+1)==1
    sol=dict(solutions['generic']);sol.pop(c[31]);ev=(basis*s.Matrix(c)).subs(tops['generic']).subs(sol,simultaneous=True)
    for e in E:
        num=s.fraction(s.cancel(e.subs(sol,simultaneous=True)))[0]
        assert s.rem(num,m**4+1,m)==0
    P=s.Matrix([[1,p,0,0],[0,1,0,0],[0,q,r,0],[0,z,0,t]])
    coords=transform(basis,markers,ev,P,r*t)
    assert s.expand(coords[31]-r*t*c[31])==0
    records['primitive_eighth']={'relation':'m^4+1=0','rank':19,'rows':rows,'columns':cols,'minor':str(minor),'extra_free_coordinate':'c31','extra_action':'c31 -> r t c31'}
    # Swap is checked on every one of the 256 coefficients, including the extra coordinate.
    swap=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]])
    normal=ev.subs({c[24]:0,c[26]:0});coords=transform(basis,markers,normal,swap,-1)
    target=normal.subs({m:-1/m,c[10]:-m*m*c[10],c[17]:-c[17],c[31]:-c[31]},simultaneous=True)
    assert (basis*s.Matrix(coords)-target).applyfunc(s.expand)==s.zeros(256,1)
    # All GL2 generators at m=+/-i preserve the gauge and act on a determinant-twisted quadratic.
    for name in ['i','mi']:
        normal=vectors[name].subs({c[24]:0,c[26]:0})
        U,B,V=c[16],c[17],c[23];Q=s.Matrix([[U,B],[B,V]])
        for L in [s.Matrix([[1,h],[0,1]]),s.Matrix([[1,0],[h,1]]),s.diag(r,t),s.Matrix([[0,1],[1,0]])]:
            coords=transform(basis,markers,normal,s.diag(s.eye(2),L),L.det());newQ=L*Q*L.T/L.det()
            assert s.expand(coords[10]-c[10])==0
            assert all(s.expand(x-y)==0 for x,y in zip([coords[16],coords[17],coords[23]],[newQ[0,0],newQ[0,1],newQ[1,1]]))
            assert coords[24]==coords[26]==0
    # Highest affine shifts, including the exceptional m=1 vector.
    x,y=s.symbols('x y');top=dict(tops['generic']);top.update({c[4]:m*c[6],c[5]:-c[9]/m});top.pop(c[6]);top.pop(c[9])
    tv=(basis*s.Matrix(c)).subs(top).subs({k:0 for k in c if k not in top and k not in [c[6],c[9]]})
    P=s.Matrix([[1,0,x,y],[0,1,0,0],[0,0,1,0],[0,0,0,1]])
    coords=transform(basis,markers,tv,P,1)
    assert s.expand(coords[6]-c[6]-y*(m-1)/m)==0
    assert s.expand(coords[9]-c[9]+x*(m+1))==0
    # Exact normalization identities for all m=1 orbit strata.
    AA,BB,D,U,K,EE,V,F=s.symbols('A B D U K E V F')
    action={AA:AA+(K+EE)*h+F*h*h,BB:BB+2*EE*h+F*h*h,
            D:(D+(2*AA+BB)*h+(K+2*EE)*h*h+F*h**3)/t,
            K:t*(K+F*h),EE:t*(EE+F*h),F:t*t*F,U:r*r*(U+V*h)/t,V:r*r*V}
    assert s.expand(action[EE].subs(h,-EE/F))==0
    assert s.expand(action[AA].subs(h,-EE/F)-(AA-K*EE/F))==0
    for gauge,zero,one in [({F:0,t:1/EE,h:-BB/(2*EE)},BB,EE),({F:0,EE:0,t:1/K,h:-AA/K},AA,K)]:
        assert s.expand(action[zero].subs(gauge,simultaneous=True))==0
        assert s.expand(action[one].subs(gauge,simultaneous=True)-1)==0
    assert s.expand(action[D].subs({F:0,EE:0,K:0,h:-D/(2*AA+BB)},simultaneous=True))==0
    assert s.expand(action[U].subs({F:0,EE:0,K:0,BB:-2*AA,h:-U/V},simultaneous=True))==0
    # Residual action on the F=1,E=0 section is h=0,t^2=1.
    for key in [K,D,U]:
        plus=s.expand(action[key].subs({F:1,EE:0,h:0,t:1,r:1},simultaneous=True)-key)
        minus=s.expand(action[key].subs({F:1,EE:0,h:0,t:-1,r:1},simultaneous=True)+key)
        assert plus==minus==0
    records['one']['canonical_rows']=[
        'F=1,E=0,V=1: (K,D,U) simultaneous sign',
        'F=1,E=0,V=0,U=0 or 1: (K,D) simultaneous sign',
        'F=0,E=1,B=0: (U,V) in Omega; rigid',
        'F=E=0,K=1,A=0: (U,V) in Omega; rigid',
        'F=E=K=D=0,2A+B!=0: U,V each 0 or 1; rigid',
        'F=E=K=0,B=-2A,V=1,U=0: D=0 or 1; rigid',
        'F=E=K=0,B=-2A,V=0: D,U each 0 or 1; rigid']
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple211_minus_orbits_certificate.json'
    out.write_text(json.dumps({'status':'PASS','markers':markers,'types':records,
        'scope':'All scalar -1 Jordan211 isomorphisms and stabilizers; residual orbit exhaustion is proved in text; independent audit pending.'},ensure_ascii=False,indent=2)+'\n')
    print('PASS: all scalar -1 Jordan211 rank jumps, orbit actions, finite identifications and full stabilizers')


if __name__=='__main__':main()
