#!/usr/bin/env python3
"""Exact base tensors, eigenspaces, orbit moves and automorphism characters."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_triple31_jordan import act


def quantum(p,q,r):
    return {'xyz':1,'xzy':-r,'yxz':-p,'yzx':p*q,'zxy':q*r,'zyx':-p*q*r}


def tensors(b,u,a):
    v=b*a*a
    return {
      'D':{'xyz':b,'yzx':v,'zxy':b,'yxz':-b*v,'xzy':-b*b,'zyx':-b*v,'zzz':-b},
      'J':{'zyx':1,'yxz':b,'xzy':b*b,'zxy':-b,'yzx':-1,'xyz':-b*b,
           'zxz':u*b-1,'zzx':u,'xzz':u*b*b},
      'S':{'xyz':b*b,'yzx':1,'zxy':b,'xzy':-b*b,'zyx':-1,'yxz':-b,
           'xzz':b*b,'zzx':1,'zxz':b},
      'H':{'xxz':1,'xzx':b,'zxx':b*b,'yyz':1,'yzy':-b,'zyy':b*b},
      'X':{'zzy':1,'zyz':a*a,'yzz':-1,'yyx':1,'yxy':-1,'xyy':1,'xxx':1}}


def main():
    a,b,u,p,q,r=s.symbols('a b u p q r')
    def red(value):
        num,den=s.cancel(value).as_numer_denom()
        # a is algebraic; b,p,r are units in the base families. Group
        # parameters below are substituted before this reducer is called.
        assert den.free_symbols <= {a,b,p,q,r}
        denpoly=s.Poly(den,a)
        assert len(denpoly.terms())==1
        power=denpoly.monoms()[0][0];coefficient=denpoly.coeffs()[0]
        inv=s.invert(a**power,a**4+1,a)/coefficient
        return s.cancel(s.rem(s.Poly(s.expand(num*inv),a),s.Poly(a**4+1,a)).as_expr())
    words=list(itertools.product(range(3),repeat=3))
    pairs=list(itertools.product(range(3),repeat=2))
    def convert(fd):return {tuple('xyz'.index(j) for j in w):s.sympify(v) for w,v in fd.items()}
    def check(fd,theta):
        f=convert(fd)
        R=s.Matrix(9,3,lambda i,j:f.get(pairs[i]+(j,),0))
        L=s.Matrix(9,3,lambda i,j:f.get((j,)+pairs[i],0))
        assert all(red(v)==0 for v in L-R*theta.T)
        rows=R.T.rref()[1]
        minor=s.factor(R[list(rows),:].det())
        assert minor!=0
        return f,R,L,minor
    def character(f,P,chi):
        Pf=act(f,[P,P,P])
        assert all(red(Pf.get(w,0)-chi*f.get(w,0))==0 for w in words)
    data=tensors(b,u,a)
    theta={'D':s.diag(-a*a,a*a,1),
           'J':s.Matrix([[b*b,0,0],[0,1/b,0],[0,-1/b**2,1/b]]),
           'S':s.diag(b*b,1/b,1/b),'H':s.diag(1/b,-1/b,b*b),'X':s.diag(1,-1,-a*a)}
    checked={name:check(fd,theta[name]) for name,fd in data.items()}
    # Independently verify each stated presentation against the three
    # contraction relations; triangular coefficient tests retain all values.
    definitions={
      'D':[{'xy':1,'yx':-b*a*a,'zz':-1},{'zx':1,'xz':-b},{'yz':1,'zy':-b}],
      'J':[{'yx':1,'xy':-b,'xz':-(1-2*u*b)},{'zx':1,'xz':-b},{'yz':1,'zy':-1,'zz':-u}],
      'S':[{'yx':1,'xy':-b,'xz':-2*b},{'zx':1,'xz':-b},{'yz':1,'zy':-1,'zz':1}],
      'H':[{'xz':1,'zx':b},{'yz':1,'zy':-b},{'xx':1,'yy':1}],
      'X':[{'xx':1,'yy':1},{'xy':1,'yx':-1,'zz':1},{'zy':1,'yz':a*a}]}
    for name,rels in definitions.items():
        R=checked[name][1]
        M=s.Matrix(9,3,lambda i,j:rels[j].get(''.join('xyz'[v] for v in pairs[i]),0))
        rows=M.T.rref()[1]
        det=s.factor(M[list(rows),:].det())
        assert det.free_symbols <= {a,b}
        coefficients=M[list(rows),:].inv()*R[list(rows),:]
        assert all(red(v)==0 for v in R-M*coefficients)

    # Precise eigenspaces at every algebraic root, without generic b pivots.
    eigens=[]
    for name,bb,basis in [('J',a*a,[2]),('J',a**3,[0]),('J',-a**3,[0]),
                          ('S',a*a,[1,2]),('S',a**3,[0]),('S',-a**3,[0]),
                          ('H',a*a,[0]),('H',a**3,[2]),('X',b,[2])]:
        T=(theta[name].subs(b,bb)+a*a*s.eye(3)).applyfunc(red)
        for j in basis:assert T[:,j]==s.zeros(3,1)
        # A nonzero minor has only powers of a and factors coprime to a4+1.
        needed=3-len(basis);minors=[]
        for rows in itertools.combinations(range(3),needed):
            for cols in itertools.combinations(range(3),needed):
                val=s.cancel(T[list(rows),list(cols)].det())
                if val!=0:minors.append(s.fraction(val)[0])
        assert any(s.gcd(m,a**4+1)==1 for m in minors)
        eigens.append({'base':name,'b':str(bb),'basis':['xyz'[j] for j in basis]})

    # Characters of full centralizers/stabilizers used in the proof.
    R0,S0,H0,V0,C0=s.symbols('R0 S0 H0 V0 C0')
    for name in ['J','S']:
        P=s.Matrix([[R0,0,0],[0,S0,0],[0,V0,S0]])
        character(checked[name][0],P,R0*S0*S0)
    for sign in [1,-1]:
        character(checked['H'][0],s.diag(R0,sign*R0,H0),R0*R0*H0)
    # D: x -> h³/c² x, y -> c²/h y, z -> h z, t -> c t.
    # Clear group denominators before reducing algebraic a.
    def rational_character(f,P,chi):
        Pf=act(f,[P,P,P])
        assert all(red(s.fraction(s.cancel(Pf.get(w,0)-chi*f.get(w,0)))[0])==0 for w in words)
    rational_character(checked['D'][0],s.diag(H0**3/C0**2,C0**2/H0,H0),H0**3)
    omega=s.symbols('omega')
    P=s.diag(R0,omega**4*R0,omega**6*R0)
    Pf=act(checked['X'][0],[P,P,P])
    for w in words:
        residual=red(Pf.get(w,0)-R0**3*checked['X'][0].get(w,0))
        assert s.rem(s.Poly(residual,omega),s.Poly(omega**8-1,omega)).as_expr()==0
    assert s.rem((omega*R0)**2*omega**6*R0-R0**3,omega**8-1,omega)==0

    # Both quantum orbit involutions and their required t scaling squares.
    fq=convert(quantum(p,a*a/p,r))
    swap_yz=s.Matrix([[1,0,0],[0,0,1],[0,1,0]])
    target=convert(quantum(a*a/p,p,1/r))
    transformed=act(fq,[swap_yz]*3)
    assert all(red(transformed.get(w,0)+r*target.get(w,0))==0 for w in words)
    fm=convert(quantum(p,a*a/p,a*a*p))
    swap_xy=s.Matrix([[0,1,0],[1,0,0],[0,0,1]])
    target=convert(quantum(1/p,a*a*p,a*a/p))
    transformed=act(fm,[swap_xy]*3)
    assert all(red(transformed.get(w,0)+p*target.get(w,0))==0 for w in words)
    character(fq,s.diag(R0,S0,H0),R0*S0*H0)
    character(convert(quantum(1,a*a,a*a)),s.Matrix([[R0,V0,0],[0,S0,0],[0,0,H0]]),R0*S0*H0)
    m11,m12,m21,m22=s.symbols('m11 m12 m21 m22')
    M=s.Matrix([[m11,m12],[m21,m22]])
    for sign in [1,-1]:
        qq=sign*a
        fc=convert(quantum(qq,qq,1))
        P=s.diag(R0,1,1);P[1:,1:]=M
        character(fc,P,R0*M.det())
        fs=convert(quantum(qq,qq,-1))
        character(fs,swap_yz,1)
    character(convert(quantum(-1,-a*a,-a*a)),swap_xy,1)
    # T8 is omitted in one sentence of the source's eigenvalue summary;
    # check its all-one spectrum directly instead of using the omission.
    f8={'xzy':1,'zyx':1,'yxz':1,'xyz':-1,'yzx':-1,'zxy':-1,
        'yzy':-1,'yzz':1,'zzy':1,'zyz':1,'yyy':u}
    check(f8,s.Matrix([[1,0,0],[-1,1,0],[0,0,1]]))
    result={'status':'PASS','scope':'all nonzero curved semisimple triple eighth-root orbits',
            'base_minors':{name:str(v[3]) for name,v in checked.items()},
            'eigenspaces':eigens,'quantum_involutions':['(p,r)->(a²/p,1/r), top multiplier -r',
                                                     'p->1/p, top multiplier -p'],
            'automorphism_characters':['D:h³','J,S:r s²','H:r²h','X:r³'],
            'quantum_special_groups':['Gm³ semidirect Ga','Gm² times SL2','Gm³ semidirect C2'],
            'exceptional_group':'Gm times C8, diagonal (r,omega^-4 r,omega^-2 r,omega r)',
            'T8_twist':'[[1,0,0],[-1,1,0],[0,0,1]]',
            'class_set':'two quantum finite quotients, k*, three copies of k, seven points',
            'limitations':'Completeness uses cited cubic classification and the text normal-element argument; independent audit pending.'}
    out=Path(__file__).resolve().parents[1]/'certificates/triple31_eighth_orbits_certificate.json'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all curved semisimple orbit representatives and automorphism characters')


if __name__=='__main__':
    main()
