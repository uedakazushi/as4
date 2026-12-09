#!/usr/bin/env python3
"""Exact identities for the complete rank-C-one, singular-K remainder.

The manuscript supplies the square obstruction, finite-dual openness and
closure argument.  This file checks the full coefficient reconstructions
and both etale smoothing equations; it does not infer AS regularity from
an apolar Frobenius candidate or from finite-degree computations.

Run: python3 code/verify_moduli_rank_one_degenerate.py
Dependency: SymPy.  No external assets.
"""
import json
from itertools import product
import sympy as s


def zero(matrix):
    assert all(s.cancel(x) == 0 for x in matrix)


def outer(q, r):
    return s.Matrix(9, 1, list(q)) * s.Matrix(1, 9, list(r))


def poladj(q, r):
    return (q+r).adjugate()-q.adjugate()-r.adjugate()


def curvature(a):
    pairs = [(1, 2), (2, 0), (0, 1)]
    return s.Matrix(3, 3, lambda i, j:
        a[3*pairs[i][0]+pairs[j][1], 3*pairs[i][1]+pairs[j][0]]
        - a[3*pairs[i][0]+pairs[j][0], 3*pairs[i][1]+pairs[j][1]])


def symbolic_identities():
    lam, rho, d, h, f, t = s.symbols('lambda rho d h f t')
    b00, b01, b11, beta = s.symbols('b00 b01 b11 beta')
    ell2 = s.diag(0, 0, 1)
    p = s.diag(1, 1, rho)
    r00, r01, r02, r11, r12, r22 = s.symbols(
        'r00 r01 r02 r11 r12 r22')
    r = s.Matrix([[r00,r01,r02],[r01,r11,r12],[r02,r12,r22]])
    explicit = s.Matrix([
        [r22+rho*r11, -rho*r01, -r02],
        [-rho*r01, r22+rho*r00, -r12],
        [-r02, -r12, r00+r11]])
    zero(poladj(p,r)-explicit)
    zero(curvature(outer(p,p)/d+outer(r,r))
         +p.adjugate()/d+r.adjugate())
    required = s.diag(-lam**2-rho/d, -lam**2-rho/d, -1/d)
    zero(required+s.diag(lam**2,lam**2,0)+p.adjugate()/d)
    # The d != 0 smoothing: the equation's derivative is a unit.
    equation = (rho+d*lam**2)*(lam**2-t*rho)+t*h*(f+lam**2*h)
    assert s.diff(equation,rho).subs(t,0) == lam**2
    assert equation.subs({t:0,rho:-d*lam**2}) == 0
    ht = lam**2-t*rho
    ct = -t/ht
    dt = d-h*h*ct
    zero(s.Matrix([rho-h*f*ct+lam**2*dt-equation/ht]))
    # Full Gram reconstruction, without imposing diagonalizability of B.
    pair = s.Matrix([[rho,lam],[lam,t]])
    w = s.Matrix([-t,lam])/ht
    zero(pair*w-s.Matrix([1,0]))
    zero(s.Matrix([(w.T*pair*w)[0]-ct]))
    assert s.cancel(pair.det()+ht) == 0
    gram = s.diag(s.eye(2),pair,dt,1)
    w6 = s.Matrix([0,0,w[0],w[1],0,0])
    e6, r6 = s.eye(6)[:,4], s.eye(6)[:,5]
    pv = h*w6+e6
    ll,jj,rr,ll2,jj2,rr2=s.symbols('l j r l2 j2 r2')
    qv=f*ll*w6+jj*e6/dt+rr*r6
    qv2=f*ll2*w6+jj2*e6/dt+rr2*r6
    zero(s.Matrix([(pv.T*gram*pv)[0]-d,
                   (pv.T*gram*qv)[0]-(h*f*ct*ll+jj),
                   (qv.T*gram*qv2)[0]
                   -(f*f*ct*ll*ll2+jj*jj2/dt+rr*rr2)]))
    b=s.Matrix([[b00,b01],[b01,b11]])
    rt=s.diag(b,0)
    jt=s.diag(1,1,-lam**2*dt)
    at=f*f*ct*outer(ell2,ell2)+outer(jt,jt)/dt+outer(rt,rt)
    target_det=-t-1/dt
    zero(curvature(at)-s.diag(lam**2,lam**2,t)
         -(target_det-b.det())*ell2)
    # d = 0, rho = 0: the complete arbitrary symmetric binary block.
    r_witt=s.diag(b,-lam**2)
    zero(-poladj(s.diag(1,1,0),r_witt)
         -s.diag(lam**2,lam**2,-s.trace(b)))
    bt=b+beta*s.eye(2)
    pt=s.diag(1,1,-t*lam**2)
    rt=s.diag(bt,-lam**2)
    aw=outer(pt,rt)+outer(rt,pt)-t*outer(rt,rt)
    zero(curvature(aw)
         -s.diag(lam**2,lam**2,-s.trace(bt)+t*bt.det()))
    witt_equation=s.trace(bt)-t*bt.det()
    assert s.diff(witt_equation,beta).subs({t:0,beta:0}) == 2
    assert witt_equation.subs({t:0,beta:0,b11:-b00}) == 0
    qgram=s.Matrix([[t,1],[1,0]])
    x,y,x2,y2=s.symbols('x y x2 y2')
    q=s.Matrix([y,x-t*y]); q2=s.Matrix([y2,x2-t*y2])
    zero(s.Matrix([(q.T*qgram*q2)[0]-(x*y2+y*x2-t*y*y2)]))
    assert qgram.det() == -1
    return {
        'general_symmetric_R_six_polar_adjugate_entries':True,
        'nonisotropic_curvature_and_Gram_reconstruction':True,
        'nonisotropic_etale_derivative':'lambda^2',
        'isotropic_full_symmetric_B_curvature':True,
        'isotropic_etale_derivative':2,
        'isotropic_Witt_Gram_reconstruction':True,
    }


def full_coefficient_check(gram, pvec, qvecs, lam, d, h, f, p, a):
    """Independently compare all Gram products with the cyclic template."""
    basis=s.eye(6)
    us=[basis[:,i] for i in range(3)]
    vs=[lam*us[0],lam*us[1],basis[:,3]]
    inputs={}
    for i,j in product(range(4),repeat=2):
        if i==j==0:
            inputs[i,j]=pvec
        elif i==0 or j==0:
            inputs[i,j]=us[max(i,j)-1]
        else:
            x,y=i-1,j-1
            inputs[i,j]=qvecs[x,y]+sum(
                (s.LeviCivita(x,y,k)*vs[k] for k in range(3)),
                s.zeros(6,1))
    n=s.Matrix.hstack(*(inputs[i,j] for i,j in product(range(4),repeat=2)))
    actual=n.T*gram*n

    def coefficient(word):
        nz=word.count(0)
        ws=[i-1 for i in word if i]
        if nz==4:
            return d
        if nz==3:
            return h*int(ws[0]==2)
        if nz==2:
            return p[ws[0],ws[1]]
        if nz==1:
            pos=word.index(0)
            ws=[i-1 for i in word[pos+1:]+word[:pos]]
            return f*int(ws==[2,2,2])+lam*s.LeviCivita(*ws)
        i,j,k,l=ws
        return a[3*i+j,3*k+l]+a[3*i+l,3*j+k]-a[3*i+k,3*j+l]
    expected=s.Matrix(16,16,lambda i,j:
                      coefficient([i//4,i%4,j//4,j%4]))
    zero(actual-expected)
    symmetric=s.Matrix.hstack(
        pvec,*us,*(qvecs[i,j] for i in range(3) for j in range(i,3)))
    assert gram.det()!=0
    assert actual.rank()==symmetric.rank()==6
    return {'all_256_coefficients':True,'flattening_rank':6,
            'symmetric_input_rank':6}


def samples():
    results=[]
    one=s.S.One
    b0=s.Matrix([[1,2],[2,3]])
    # One exact smoothing with B_t=2B_0, and a separate h != 0 sample.
    for t,rho,d,h,f,b in [
        (0,-one,one,0,one,b0),
        (3,-one,one,0,one,2*b0),
        (-s.Rational(3,4),2,one,2,3,s.Matrix([[1,2],[2,s.Rational(39,4)]])),
    ]:
        lam=one
        ht=lam**2-t*rho; ct=-s.sympify(t)/ht; dt=d-h*h*ct
        assert (rho+d)*(1-t*rho)+t*h*(f+h)==0
        assert b.det()==-t-1/dt
        gram=s.diag(s.eye(2),s.Matrix([[rho,lam],[lam,t]]),dt,1)
        w=s.Matrix([0,0,-t/ht,lam/ht,0,0])
        e,r=s.eye(6)[:,4],s.eye(6)[:,5]
        p=s.diag(1,1,rho); ell2=s.diag(0,0,1)
        j=p-h*f*ct*ell2; rr=s.diag(b,0)
        a=f*f*ct*outer(ell2,ell2)+outer(j,j)/dt+outer(rr,rr)
        q={(i,k):f*ell2[i,k]*w+j[i,k]*e/dt+rr[i,k]*r
           for i,k in product(range(3),repeat=2)}
        check=full_coefficient_check(gram,h*w+e,q,lam,d,h,f,p,a)
        results.append({'branch':'K smoothing','t':str(t),**check})
    # An arbitrary non-diagonal traceless binary B and its scalar shift.
    b0=s.Matrix([[1,2],[2,-1]])
    for t,beta in [(s.S.Zero,s.S.Zero),(s.Rational(3,2),s.Integer(3))]:
        lam,h,f=one,s.Integer(2),s.Integer(3)
        b=b0+beta*s.eye(2)
        assert s.trace(b)-t*b.det()==0
        gram=s.diag(s.eye(2),s.Matrix([[-t,lam],[lam,0]]),
                    s.Matrix([[t,1],[1,0]]))
        n,e,r=(s.eye(6)[:,i] for i in [3,4,5])
        p=s.diag(1,1,-t); ell2=s.diag(0,0,1); rr=s.diag(b,-one)
        a=outer(p,rr)+outer(rr,p)-t*outer(rr,rr)
        q={(i,k):f*ell2[i,k]*n/lam+rr[i,k]*e+(p-t*rr)[i,k]*r
           for i,k in product(range(3),repeat=2)}
        check=full_coefficient_check(gram,h*n/lam+e,q,lam,t,h,f,p,a)
        results.append({'branch':'d smoothing','t':str(t),**check})
    return results


if __name__=='__main__':
    print(json.dumps({'status':'PASS','symbolic':symbolic_identities(),
                      'samples':samples(),
                      'scope':'Exact coefficient identities and ranks only; '
                              'finite-dual and T2 containment use the proof.'},
                     ensure_ascii=False,indent=2))
