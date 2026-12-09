#!/usr/bin/env python3
"""Exact identities for the (2,1) unipotent triple-eigenvalue stratum."""
import itertools
import json
from pathlib import Path

import sympy as s


def add(*polys):
    out = {}
    for poly in polys:
        for word, value in poly.items():
            out[word] = out.get(word, 0)+value
    return {word:s.factor(value) for word,value in out.items() if s.expand(value)!=0}


def scale(poly, scalar):
    return {word:scalar*value for word,value in poly.items()}


def mul(left, right):
    out = {}
    for u,a in left.items():
        for v,b in right.items():
            out[u+v] = out.get(u+v,0)+a*b
    return out


def normalizer(rules):
    def word_normal(word):
        for i in range(len(word)-1):
            if word[i:i+2] in rules:
                return reduce_at(word,i)
        return {word:s.Integer(1)}
    def normal(poly):
        return add(*(scale(word_normal(word),value) for word,value in poly.items()))
    def reduce_at(word,i):
        return normal({word[:i]+pair+word[i+2:]:value
                       for pair,value in rules[word[i:i+2]].items()})
    return normal,reduce_at


def invariant_tensor(c):
    c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11,c12 = c
    data = {'xxx':c0,'xxy':-c2-c5,'xxz':c1,'xyx':c2,'xyz':-c6,
            'xzx':c3,'xzy':-c7,'xzz':c4,'yxx':c5,'yxz':c6,'yzx':c7,
            'zxx':c8,'zxy':-c10,'zxz':c9,'zyx':c10,'zzx':c11,'zzz':c12}
    return {word:data.get(''.join('xyz'[i] for i in word),0)
            for word in itertools.product(range(3),repeat=3)}


def check_family(name, q, h, dx, dz, tensor_coeffs, theta):
    x,z,y = {(0,):1},{(2,):1},{(1,):1}
    sigma_z = add(scale(z,1/q),scale(x,-h))
    rules = {(2,0):{(0,2):q,(0,0):q*h},
             (1,0):add({(0,1):1},dx),
             (1,2):add(mul(sigma_z,y),dz)}
    normal,reduce_at = normalizer(rules)
    overlaps = [word for word in itertools.product(range(3),repeat=3)
                if word[:2] in rules and word[1:] in rules]
    assert overlaps == [(1,2,0)]
    assert add(reduce_at(overlaps[0],0),scale(reduce_at(overlaps[0],1),-1)) == {}, name
    f = invariant_tensor(tensor_coeffs)
    for word in f:
        twisted = sum(theta[word[0],j]*f[(word[1],word[2],j)] for j in range(3))
        assert s.cancel(twisted-f[word]) == 0, (name,word)
    pairs = list(itertools.product(range(3),repeat=2))
    L = s.Matrix(9,3,lambda row,col:f[(col,)+pairs[row]])
    R = s.Matrix(9,3,lambda row,col:f[pairs[row]+(col,)])
    rows = [pairs.index(pair) for pair in ((1,2),(0,2),(0,1))]
    assert s.cancel(L[rows,:].det()-q**-2) == 0
    assert s.cancel(R[rows,:].det()-q**-2) == 0
    for col in range(3):
        assert normal({pair:L[i,col] for i,pair in enumerate(pairs)}) == {}
    N = s.Matrix([[0,1,0],[0,0,0],[0,0,0]])
    assert theta*N == N*theta
    return {'name':name,'overlap':'yzx','outer_minors':str(q**-2),'theta':str(theta)}


def main():
    words = list(itertools.product(range(3),repeat=3))
    positions = {word:i for i,word in enumerate(words)}
    infinitesimal = s.zeros(27)
    for col,word in enumerate(words):
        for place in range(3):
            if word[place] == 1:
                out=list(word);out[place]=0
                infinitesimal[positions[tuple(out)],col]+=1
    c = s.symbols('c0:13')
    fv=s.Matrix(list(invariant_tensor(c).values()))
    basis=fv.jacobian(c)
    assert infinitesimal.rank()==14 and basis.rank()==13
    assert infinitesimal*basis==s.zeros(27,13)
    alpha,b,g,d,epsilon=s.symbols('alpha b g d epsilon')
    general_theta=s.Matrix([[alpha,b,g],[0,alpha,0],[0,d,epsilon]])
    general_f=invariant_tensor(c)
    def cyclic_equation(word):
        return s.expand(sum(general_theta[word[0],j]*general_f[(word[1],word[2],j)]
                            for j in range(3))-general_f[word])
    assert cyclic_equation((0,1,2))==alpha*c[7]+c[6]
    assert cyclic_equation((0,2,1))==alpha*c[10]+c[7]
    assert cyclic_equation((2,0,1))==c[10]-epsilon*c[6]
    assert [s.sympify(general_f[(1,i,j)]).subs({c[6]:0,c[7]:0})
            for i,j in itertools.product(range(3),repeat=2)]==[c[5],0,0,0,0,0,0,0,0]

    q,h = s.symbols('q h',nonzero=True)
    A,B,C,D,E,F = s.symbols('A B C D E F')
    x,z = {(0,):1},{(2,):1}
    dx={(0,0):A,(0,2):B,(2,2):C}
    dz={(0,0):D,(0,2):E,(2,2):F}
    def compatibility(qv,hv):
        normal,_=normalizer({(2,0):{(0,2):qv,(0,0):qv*hv}})
        sigmaz=add(scale(z,1/qv),scale(x,-hv))
        return normal(add(mul(sigmaz,dx),mul(dz,x),
                          scale(mul(x,dz),-qv),scale(mul(dx,z),-qv),
                          scale(mul(x,dx),-qv*hv),scale(mul(dx,x),-qv*hv)))
    assert compatibility(q,0)=={
        (0,0,0):s.factor((1-q)*D),
        (0,2,2):s.factor((1-q)*(B-q*F)),
        (2,2,2):s.factor(C*(1/q-q))}
    assert add(compatibility(s.Integer(1),s.Integer(1)),scale({
        (0,0,0):-A-B-2*C+E+2*F,
        (0,0,2):-2*(B+C-F),
        (0,2,2):-3*C},-1))=={}
    assert compatibility(s.Integer(1),s.Integer(0))=={}
    base_normal,_=normalizer({(2,0):{(0,2):q,(0,0):q*h}})
    sigma_z=add(scale(z,1/q),scale(x,-h))
    assert base_normal(add(mul(sigma_z,x),scale(mul(x,sigma_z),-q),
                           scale(mul(x,x),-q*h)))=={}

    family_results=[]
    for eta,qv in [(s.Integer(0),q),(s.Integer(1),s.Integer(-1))]:
        coeff=[0,-A,0,(E+A)/qv,0,0,1,-1/qv,-A/qv**2,0,1/qv**2,0,-eta/qv**2]
        theta=s.Matrix([[qv,-qv*(2*A+E),0],[0,qv,0],[0,0,qv**-2]])
        family_results.append(check_family('quantum_'+str(eta),qv,0,
                                           {(0,0):A,(2,2):eta},{(0,2):E},coeff,theta))
    coeff=[D+B,2*B,-2,-B,B,1,1,-1,-B,-2*B,1,B,0]
    theta=s.Matrix([[1,6*B,-3],[0,1,0],[0,-3*B,1]])
    family_results.append(check_family('Jordan',s.Integer(1),s.Integer(1),
                                       {(0,2):B},{(0,0):D,(0,2):-B,(2,2):B},coeff,theta))
    coeff=[D,-A,0,E+A,F,0,1,-1,-A,-B-F,1,F,-C]
    theta=s.Matrix([[1,-2*A-E,0],[0,1,0],[0,-B-2*F,1]])
    family_results.append(check_family('commutative_all',s.Integer(1),0,dx,dz,coeff,theta))

    # Jordan-plane coordinate change, including the exceptional values B=0.
    u,v,t = s.symbols('u v t')
    jordan_normal,_=normalizer({(2,0):{(0,2):1,(0,0):1}})
    old_dx={(0,0):A,(0,2):B}
    old_dz={(0,0):D,(0,2):A-B,(2,2):B}
    newz=add(z,scale(x,u))
    Aprime=A+v-B*u
    dx_new=jordan_normal(add(old_dx,scale(mul(x,x),v)))
    dx_target=jordan_normal(add(scale(mul(x,x),Aprime),scale(mul(x,newz),B)))
    assert dx_new==dx_target
    dz_new=jordan_normal(add(old_dz,scale(old_dx,u),scale(mul(x,z),v),scale(mul(x,x),u*v)))
    dz_target=jordan_normal(add(scale(mul(x,x),D),scale(mul(x,newz),Aprime-B),scale(mul(newz,newz),B)))
    assert dz_new==dz_target

    # Quantum-plane change y -> y+v*z, z -> w*z; it removes F for every q!=1.
    w=s.symbols('w',nonzero=True)
    quantum_normal,_=normalizer({(2,0):{(0,2):q}})
    Fprime=(F+v*(q-1)/q)/w
    quantum_dx=quantum_normal(add({(0,0):A,(0,2):q*F,(2,2):C},
                                 scale(add(mul(z,x),scale(mul(x,z),-1)),v)))
    quantum_dx_target={(0,0):A,(0,2):q*Fprime*w,(2,2):C}
    assert add(quantum_dx,scale(quantum_dx_target,-1))=={}
    quantum_dz=quantum_normal(add({(0,2):E,(2,2):F},
                                 scale(mul(z,z),v*(1-1/q))))
    assert add(quantum_dz,scale({(0,2):E,(2,2):Fprime*w},-1))=={}
    assert s.cancel(Fprime.subs(v,-q*F/(q-1)))==0

    # Complete affine classification of the commutative-plane derivations.
    P=A+B*t+C*t*t
    Q=D+(E-A)*t+(F-B)*t*t-C*t**3
    transformedP=s.expand(P.subs(t,(t-u)/w))
    transformedQ=s.expand(w*Q.subs(t,(t-u)/w))
    assert s.expand(s.Poly(transformedQ,t).coeff_monomial(t**3)+s.Poly(transformedP,t).coeff_monomial(t**2))==0
    p,q0,q1,q2,ell,delta=s.symbols('p q0 q1 q2 ell delta')
    forms=[('quadratic',t*t+p,-t**3+q2*t*t+q1*t+q0),
           ('linear',t,q2*t*t+q1*t+q0),
           ('constant_quadratic',A,t*t+delta),
           ('constant_linear',A,ell*t),
           ('constant_nonzero',A,s.Integer(1)),
           ('constant_zero',A,s.Integer(0))]
    affine_equations={}
    for name,pv,qv in forms:
        pp=s.expand(pv.subs(t,(t-u)/w)-pv)
        qq=s.expand(w*qv.subs(t,(t-u)/w)-qv)
        affine_equations[name]=[str(s.factor(x)) for x in s.Poly(pp,t).all_coeffs()+s.Poly(qq,t).all_coeffs() if x!=0]
    # Quadratic P leaves only identity/reflection; reflection negates q0,q2.
    assert s.expand((-t)**2+p-(t*t+p))==0
    assert s.expand(-forms[0][2].subs(t,-t)-(-t**3-q2*t*t+q1*t-q0))==0
    assert s.expand(transformedP.subs({C:0,u:A,w:B})-t)==0
    assert s.cancel(transformedP.subs({C:w*w,u:B/(2*w)})-(t*t+A-B*B/(4*w*w)))==0
    # Constant P: completing the square in Q with w=q2,u=q1/2.
    quadraticQ=q2*t*t+q1*t+q0
    assert s.cancel((w*quadraticQ.subs(t,(t-u)/w)).subs({w:q2,u:q1/2})-(t*t+q2*q0-q1*q1/4))==0
    assert s.cancel((w*(q1*(t-u)/w+q0)).subs(u,w*q0/q1)-q1*t)==0
    assert s.cancel((w*q0).subs(w,1/q0)-1)==0
    # Necessary and sufficient residual stabilizers from coefficient equations.
    pp=s.Poly(s.expand(forms[0][1].subs(t,(t-u)/w)-forms[0][1]),t)
    assert s.cancel(pp.coeff_monomial(t*t)-(1/w**2-1))==0
    assert s.cancel(pp.coeff_monomial(t)+2*u/w**2)==0
    qq=s.expand((w*forms[0][2].subs(t,(t-u)/w)-forms[0][2]).subs({u:0,w:-1}))
    assert qq==-2*q2*t*t-2*q0
    assert s.expand(forms[1][1].subs(t,(t-u)/w)-forms[1][1])==t/w-u/w-t
    qq=s.Poly(s.expand(w*forms[2][2].subs(t,(t-u)/w)-forms[2][2]),t)
    assert s.cancel(qq.coeff_monomial(t*t)-(1/w-1))==0
    assert s.cancel(qq.coeff_monomial(t)+2*u/w)==0
    assert s.expand(w*forms[3][2].subs(t,(t-u)/w)-forms[3][2])==-ell*u
    assert w*forms[4][2]-forms[4][2]==w-1
    assert w*forms[5][2]-forms[5][2]==0
    u2,s1,s2=s.symbols('u2 s1 s2')
    assert s.expand((s1+s2+B*u*u2)-B*(u+u2)**2/2-
                    (s1-B*u*u/2)-(s2-B*u2*u2/2))==0

    result={'status':'PASS','scope':'a8!=1, rank(G-I)=1, (G-I)^2=0',
            'invariant_cubic_dimension':13,'base_plane_cases':['quantum q!=1','Jordan','commutative'],
            'families':family_results,'commutative_affine_stabilizer_equations':affine_equations,
            'all_orbit_cases':'quantum eta0/eta1, Jordan, and six commutative cases',
            'limitations':'Orbit exhaustiveness and automorphism groups are also proved in TRIPLE31_SUBREGULAR.tex; independent audit pending.'}
    path=Path(__file__).resolve().parents[1]/'certificates/triple31_subregular_certificate.json'
    path.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: subregular triple31 Ore compatibility, all families and affine normalizations')


if __name__=='__main__':
    main()
