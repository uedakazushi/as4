#!/usr/bin/env python3
"""Scalar +1 Jordan211: every orbit outside the two alternating Q(-1) charts."""
import json
from pathlib import Path
import sympy as s
from verify_quadruple31_quarter import coordinate_basis
from verify_quadruple31_cy_regularity import schur
from verify_quadruple22_three_orbits import transform
from verify_unipotent_untwist import flatten


def solve_linear_rational(E,variables):
    eq=list(dict.fromkeys(s.expand(e) for e in E if e!=0));A=s.Matrix(eq).jacobian(variables)
    assert all(s.expand(x)==0 for x in s.Matrix(eq)-A*s.Matrix(variables))
    R,pivots=A.rref();sol={variables[j]:s.factor(variables[j]-(R[i,:]*s.Matrix(variables))[0]) for i,j in enumerate(pivots)}
    assert all(s.cancel(e.subs(sol,simultaneous=True))==0 for e in eq)
    return A,sol


def main():
    basis,markers=coordinate_basis((2,1,1),1);c=s.symbols('c0:32');m=s.Symbol('m',nonzero=True)
    r,t=s.symbols('r t',nonzero=True);p,q,z,h,y=s.symbols('p q z h y')
    base={c[j]:s.S.Zero for j in [0,3,4,5,6,9,12,13,14,15,18]};records={};vectors={};tops={}
    cases=[('generic0',m,0,'Q',17),('generic1',m,1,'Q',18),('i',s.I,0,'Q',16),
           ('one0',1,0,'Q',12),('one1',1,1,'Q',16),('minus0',-1,0,'Q',6),('minus1',-1,1,'Q',12),
           ('H',-1,0,'H',15),('Jplus0',1,0,'J',17),('Jplus1',1,1,'J',18),
           ('Jminus0',-1,0,'J',15),('Jminus1',-1,1,'J',17),('JminusH',-1,0,'JH',18)]
    for name,v,kap,typ,rank in cases:
        v=s.sympify(v);top=dict(base);top.update({c[0]:kap,c[13]:v,c[14]:-1/v,c[18]:1})
        if typ in ['J','JH']:top[c[12]]=1
        if typ=='H':top.update({c[4]:-1,c[6]:1})
        if typ=='JH':top.update({c[4]:-1,c[5]:-1,c[9]:1})
        E,_,pivot=schur(flatten(basis,c).subs(top),[1,2,3,6,7,11]);variables=[x for x in c if x not in top]
        assert s.factor(pivot+v*v)==0
        A,sol=solve_linear_rational(E,variables);assert len(sol)==rank
        cols=list(A.rref()[1]);rows=list(A[:,cols].T.rref()[1]);det=s.factor(A[rows,cols].det())
        if name=='generic0':assert s.factor(det+(m-1)**5*(m+1)**11*(m*m+1)/m**18)==0
        elif name=='generic1':assert s.factor(det-2*(m-1)**4*(m+1)**10/m**15)==0
        else:assert det!=0 and not det.free_symbols
        vec=(basis*s.Matrix(c)).subs(top).subs(sol,simultaneous=True);vectors[name]=vec;tops[name]=top
        records[name]={'top':{str(k):str(v) for k,v in top.items()},'Schur_solution':{str(k):str(v) for k,v in sol.items()},
                       'rank':rank,'uniform_rank_witness':{'rows':rows,'columns':cols,'minor':str(det)}}
    def check_action(name,P,mult,expected,mod=None):
        coords=transform(basis,markers,vectors[name],P,mult)
        assert vectors[name].free_symbols-{m}==set(expected)
        for k,v in expected.items():
            e=s.cancel(coords[c.index(k)]-v)
            if mod is None:assert e==0,(name,k,e)
            else:assert s.rem(s.fraction(e)[0],mod,r)==0,(name,k,e)
        records[name].setdefault('actions',[]).append({str(k):str(v) for k,v in expected.items()})
    for name in ['generic0','generic1','i']:
        v=s.I if name=='i' else m;tt=1/r if name=='generic1' else t
        P=s.Matrix([[1,p,0,0],[0,1,0,0],[0,q,r,0],[0,z,0,tt]])
        expected={c[17]:c[17],c[24]:r*c[24]-q*(v+1)/v,c[26]:tt*c[26]-z*(v+1)/v}
        if name!='generic1':expected[c[10]]=c[10]
        if name=='i':expected[c[30]]=r*t*c[30]
        check_action(name,P,r*tt,expected)
        normal=vectors[name].subs({c[24]:0,c[26]:0})
        P=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,-1 if name=='generic1' else 1,0]])
        co=transform(basis,markers,normal,P,P[2:,2:].det())
        if name!='i':
            target=normal.subs({m:1/m,c[10]:m*m*c[10],c[17]:-c[17]},simultaneous=True)
            assert all(s.cancel(e)==0 for e in basis*s.Matrix(co)-target)
        else:assert co[10]==-c[10] and co[17]==-c[17] and co[30]==c[30] and co[13]==-s.I
    # Pair of quadratic forms at Q(1), with exact GL2/SL2 actions after the u-shift gauge.
    for name in ['one0','one1']:
        tt=t if name=='one0' else 1/r;P=s.Matrix([[1,p,0,0],[0,1,0,0],[0,q,r,0],[0,z,0,tt]])
        expected={c[16]:r*c[16]/tt,c[17]:c[17],c[23]:tt*c[23]/r,c[24]:r*c[24]-2*q,c[26]:tt*c[26]-2*z}
        if name=='one0':expected.update({c[10]:c[10],c[28]:r*r*c[28],c[30]:r*tt*c[30],c[31]:tt*tt*c[31]})
        check_action(name,P,r*tt,expected)
        normal=vectors[name].subs({c[24]:0,c[26]:0});Q=s.Matrix([[c[16],c[17]],[c[17],c[23]]]);F=s.Matrix([[c[28],c[30]/2],[c[30]/2,c[31]]])
        generators=[s.Matrix([[1,h],[0,1]]),s.Matrix([[1,0],[h,1]]),s.diag(r,tt),s.Matrix([[0,1],[-1 if name=='one1' else 1,0]])]
        for L in generators:
            co=transform(basis,markers,normal,s.diag(s.eye(2),L),L.det());Qnew=L*Q*L.T/L.det()
            assert all(s.cancel(x-v)==0 for x,v in zip([co[16],co[17],co[23]],[Qnew[0,0],Qnew[0,1],Qnew[1,1]]))
            assert co[24]==co[26]==0
            if name=='one0':
                Fnew=L*F*L.T
                assert co[10]==c[10]
                assert all(s.expand(x-v)==0 for x,v in zip([co[28],co[30],co[31]],[Fnew[0,0],2*Fnew[0,1],Fnew[1,1]]))
    # All exceptional affine highest types and both Jordan signs.
    P=s.Matrix([[1,p,0,y],[0,1,0,0],[0,q,r,h],[0,z,0,1]])
    check_action('H',P,r,{c[1]:c[1],c[16]:r*c[16]+2*c[17]*h+s.Rational(4,3)*c[24]*r*y+4*c[26]*h*y+4*q,
       c[17]:c[17]+2*c[26]*y+2*z,c[19]:r*r*c[19]+s.Rational(8,3)*c[24]*h*r+4*c[26]*h*h,
       c[24]:r*c[24]+3*c[26]*h,c[26]:c[26]})
    for name in ['Jplus0','Jplus1']:
        P=s.Matrix([[1,p,0,0],[0,1,0,0],[0,q,r,h],[0,z,0,r]])
        expected={c[16]:c[16],c[24]:r*c[24]+h*c[26]-2*q+z,c[26]:r*c[26]-2*z}
        if name=='Jplus0':expected[c[10]]=c[10]
        check_action(name,P,r*r,expected,None if name=='Jplus0' else r*r-1)
    P=s.Matrix([[1,p,0,y],[0,1,0,0],[0,q,r,h],[0,z,0,r]])
    check_action('Jminus0',P,r*r,{c[1]:(c[1]+2*c[10]*y-c[25]*y*y)/r,c[10]:c[10]-c[25]*y,c[16]:c[16],
       c[19]:r*c[19]+2*c[24]*h+c[25]*h*h/r+c[25]*h+2*q,c[24]:r*c[24]+c[25]*h+z,c[25]:r*c[25]})
    check_action('Jminus1',P,r*r,{c[1]:r*c[1]+c[24]*h+q,c[16]:c[16],c[19]:r*c[19]+2*c[24]*h+2*q,c[24]:r*c[24]+z},r*r-1)
    P=s.Matrix([[1,p,-h,(h-h*h)/2],[0,1,0,0],[0,q,1,h],[0,z,0,1]])
    check_action('JminusH',P,1,{c[16]:c[16]+2*c[24]*h+2*q,c[19]:c[19]+2*c[24]*h+2*q,c[24]:c[24]+z})
    # Normalization identities used to exhaust the remaining solvable actions.
    AA,DD,EE,UU,FF=s.symbols('A D E U F')
    ep=r*EE+3*AA*h;up=r*r*UU+s.Rational(8,3)*EE*h*r+4*AA*h*h
    assert s.cancel(ep.subs(h,-r*EE/(3*AA)))==0
    assert s.cancel(up.subs(h,-r*EE/(3*AA))-r*r*(UU-4*EE*EE/(9*AA)))==0
    ap=AA-FF*y;dp=(DD+2*AA*y-FF*y*y)/r;fp=r*FF
    assert s.cancel(ap.subs(y,AA/FF))==0
    assert s.cancel(dp.subs({y:AA/FF,r:1/FF},simultaneous=True)-(FF*DD+AA*AA))==0
    assert s.cancel(fp.subs(r,1/FF)-1)==0
    # Quadratic pair rank-one normal form preserves UV-B^2; rank-two residual is torus plus swap.
    U,BB,V=s.symbols('U B V');Q=s.Matrix([[U,BB],[BB,V]])
    L=s.Matrix([[1,-BB/V],[0,1/V]]);out=L*Q*L.T/L.det()
    assert (out-s.diag(U*V-BB*BB,1)).applyfunc(s.cancel)==s.zeros(2)
    swap=s.Matrix([[0,1],[1,0]]);assert swap*Q*swap.T/swap.det()==s.Matrix([[-V,-BB],[-BB,-U]])
    records['minus0']['classification']='deferred: rank15 solution only'
    records['minus1']['classification']='deferred: rank9 solution only'
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple211_cy_outer_orbits_certificate.json'
    out.write_text(json.dumps({'status':'PASS','markers':markers,'types':records,
      'scope':'All scalar +1 Jordan211 highest types except the two Q(-1) zero-vector charts have full orbit classification in text. Those two charts only have linear Schur solutions here; independent audit pending.'},ensure_ascii=False,indent=2)+'\n')
    print('PASS: scalar +1 Jordan211 all outer orbits, pair-of-quadratic boundaries, exceptional stabilizers; two Q(-1) charts remain')


if __name__=='__main__':main()
