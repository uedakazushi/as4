#!/usr/bin/env python3
"""Exact, asset-free coefficient checks for the hyperplane amalgam descriptions.

The proof of all-degree freeness and AS regularity is in the accompanying TeX.
This script reconstructs the two quarter-cubic tensors from their published
coefficient rules, identifies their six relation planes without parameter
sampling, and checks the five quartic factor twists.  Requires SymPy.
"""
import itertools
import json
import sympy as s

I = s.I
PAIRS = tuple(itertools.product(range(4), repeat=2))
PI = {w:j for j,w in enumerate(PAIRS)}

def cyclic_extend(dst, word, coefficient):
    for _ in range(4):
        if word in dst:
            assert s.expand(dst[word] - coefficient) == 0, (word,dst[word],coefficient)
        dst[word] = s.expand(coefficient)
        coefficient *= I if word[-1] == 3 else -I
        coefficient = s.expand(coefficient)
        word = (word[-1],) + word[:-1]

def flatten(dst):
    return s.Matrix(16, 16, lambda i,j: dst.get(PAIRS[i] + PAIRS[j], 0))

def relation(*terms):
    ans = s.zeros(16,1)
    for word, coefficient in terms:
        ans[PI[word]] += coefficient
    return ans

def quarter_first(h, v):
    top = {}
    H = s.diag(h,-I/h)
    Q = s.Matrix([[0,1],[1,0]]) * H.T
    K = H.inv() * Q.T
    for j,k in itertools.product(range(2),repeat=2):
        if Q[j,k]: cyclic_extend(top,(j,k,3,3),-Q[j,k])
        if K[j,k]: cyclic_extend(top,(j,3,k,3),K[j,k])
    cyclic_extend(top,(0,2,2,2),1)
    C = [0,0,0,-1,0,-I/h**2,1,0]
    for word,c in zip(itertools.product(range(2),repeat=3), C):
        if c: cyclic_extend(top,word+(2,),c)
    cyclic_extend(top,(0,0,0,1) if h**2==1 else (0,1,1,1),v)
    M=flatten(top)
    eps=h**2
    r=[relation(((0,1),1),((1,0),I*eps)),
       relation(((0,2),1),((2,0),-I)),
       relation(((3,0),1),((0,3),-h)),
       relation(((2,2),1),((1,1),-1)),
       relation(((3,1),1),((1,3),I/h))]
    if eps==1:
        r.append(relation(((3,3),1),((0,0),I*v/h),((1,2),I/h),((2,1),-I/h)))
    else:
        r.append(relation(((3,3),1),((1,2),-I/h),((2,1),-I/h),((1,1),I*v/h)))
    R=s.Matrix.hstack(*r)
    rows=[PI[w] for w in [(0,1),(0,2),(3,0),(2,2),(3,1),(3,3)]]
    assert s.simplify(R[rows,:].det())==1
    N=R[rows,:].inv()*M[rows,:]
    assert all(s.simplify(e)==0 for e in M-R*N)
    # These columns are invertible for every v; no localization at v occurs.
    columns=[PI[w] for w in [(3,3),(1,1),(1,3),(0,2),(0,1),(0,3)]]
    minor=s.simplify(M[rows,columns].det())
    assert minor!=0 and not minor.has(v),minor
    return {'h':str(h),'relation_rank':6,'constant_minor':str(minor)}

def quarter_second(H, alpha, delta, h=None):
    top={}
    Q=s.diag(1,-I)
    # h^2=-i implies h^{-1}=i h; keep polynomial coefficients.
    K=I*h*Q if h is not None else H.inv()*Q.T
    for j,k in itertools.product(range(2),repeat=2):
        if Q[j,k]: cyclic_extend(top,(j,k,3,3),-Q[j,k])
        if K[j,k]: cyclic_extend(top,(j,3,k,3),K[j,k])
    cyclic_extend(top,(0,2,2,2),alpha)
    cyclic_extend(top,(1,2,2,2),delta)
    C=[delta,I*alpha,-I*alpha,-I*delta,I*alpha,I*delta,-I*delta,alpha]
    for word,c in zip(itertools.product(range(2),repeat=3),C):
        cyclic_extend(top,word+(2,),c)
    M=flatten(top)
    r=[relation(((0,0),1),((1,1),-I)),
       relation(((2,2),1),((0,1),I),((1,0),-I)),
       relation(((0,2),alpha),((1,2),delta),((2,0),-I*alpha),((2,1),-I*delta)),
       relation(((3,0),1),((0,3),-H[0,0]),((1,3),-H[1,0])),
       relation(((3,1),1),((0,3),-H[0,1]),((1,3),-H[1,1])),
       relation(((3,3),1),((0,2),-delta),((1,2),-I*alpha),((2,0),-I*delta),((2,1),alpha))]
    R=s.Matrix.hstack(*r)
    def reduce(e):
        num,den=s.fraction(s.cancel(e))
        if h is not None: num=s.rem(num,h*h+I,h)
        return s.factor(num/den)
    results=[]
    for chart, pivot, column in [('alpha',(0,2),(0,2)),('delta',(1,2),(1,2))]:
        a=alpha if chart=='alpha' else delta
        rows=[PI[w] for w in [(0,0),(2,2),pivot,(3,0),(3,1),(3,3)]]
        cols=[PI[w] for w in [(3,3),column,(2,2),(0,3),(1,3),(0,0)]]
        assert s.factor(R[rows,:].det())==a
        N=R[rows,:].inv()*M[rows,:]
        assert all(reduce(e)==0 for e in M-R*N)
        minor=reduce(M[rows,cols].det())
        ratio=reduce(minor/(a*a))
        assert ratio!=0 and not ratio.has(alpha,delta),minor
        results.append({'chart':chart,'minor':str(minor),'unit_after_dividing_coordinate_square':str(ratio)})
    return {'H':'scalar h, h^2=-i' if h is not None else 'antidiagonal','relation_rank':6,'charts':results}

def quartic_twists(a,m):
    # Relation matrices in x,y,z (z means Z=z-my for row 2).
    P3=tuple(itertools.product(range(3),repeat=2));ix={w:j for j,w in enumerate(P3)}
    def r(*terms):
        v=s.zeros(9,1)
        for w,c in terms:v[ix[w]]+=c
        return v
    xx,yy,zz,xy,yx,xz,zx,yz,zy=[r((w,1)) for w in [(0,0),(1,1),(2,2),(0,1),(1,0),(0,2),(2,0),(1,2),(2,1)]]
    models=[
       ('quartic 1',[xx+yy,zz+xx,xz+zx+a*xx+m*(xy+yx)],[1,1,1]),
       ('quartic 2 after shear',[xx+yy,xz-zx,zz+m*(yz+zy)-(1+m*m)*xx],[1,-1,-1]),
       ('quartic 3',[xy+yx,zz+xx,xz+zx+a*xx+m*yy],[1,1,1]),
       ('quartic 4',[xy-yx,zz+xx,xz+zx+a*xx+m*yy],[1,-1,1])]
    for p in [I,-I]:
        models.append(('quartic 5, p='+str(p),[xy-p*yx,zz-xx,xz-zx+m*yy],[1,p,-1]))
    records=[]
    flip=s.zeros(9)
    for j,(u,v) in enumerate(P3):flip[ix[(v,u)],j]=1
    for name,rels,lam in models:
        R=s.Matrix.hstack(*rels)
        auto=s.diag(*[lam[u]*lam[v] for u,v in P3])
        twist=s.diag(*[s.S(1)/lam[v] for u,v in P3])
        # Exact preservation and symmetry; parameters a,m remain indeterminates.
        assert R.row_join(auto*R).rank()==3
        Rt=twist*R
        assert all(s.simplify(e)==0 for e in flip*Rt-Rt)
        records.append({'case':name,'automorphism':list(map(str,lam)),'symmetric_relation_rank':3})
    # Canonical second cubic factor has the same symmetric-plane test.
    Rc=s.Matrix.hstack(xx-I*yy,xz-I*zx,zz+I*(xy-yx))
    lam=[1,-1,I]
    auto=s.diag(*[lam[u]*lam[v] for u,v in P3]);twist=s.diag(*[s.S(1)/lam[v] for u,v in P3])
    assert Rc.row_join(auto*Rc).rank()==3
    assert all(s.simplify(e)==0 for e in flip*twist*Rc-twist*Rc)
    records.append({'case':'canonical second cubic factor','automorphism':list(map(str,lam)),'symmetric_relation_rank':3})
    return records

def factor_normality():
    from itertools import product
    A,M,D,L,v=s.symbols('a m d l v')
    pairs=tuple(product(range(3),repeat=2));triples=tuple(product(range(3),repeat=3));pi={w:j for j,w in enumerate(pairs)};ti={w:j for j,w in enumerate(triples)}
    def mon(w):
        r=s.zeros(9,1);r[pi[w]]=1;return r
    xx,yy,zz,xy,yx,xz,zx,yz,zy=[mon(w) for w in [(0,0),(1,1),(2,2),(0,1),(1,0),(0,2),(2,0),(1,2),(2,1)]]
    cases=[
      ('quarter first eps=1',[xy+I*yx,xz-I*zx,zz-yy],v*xx+yz-zy,[1,-1,-1]),
      ('quarter first eps=-1',[xy-I*yx,xz-I*zx,zz-yy],yz+zy-v*yy,[-1,1,1]),
      ('quarter second',[xx-I*yy,xz-I*zx,zz+I*(xy-yx)],I*yz-zy,[-I,-I,I]),
      ('quartic 1',[xx+yy,zz+xx,xz+zx+A*xx+M*(xy+yx)],-D*xx-L*(xy+yx)-M*(yz+zy),[1,1,1]),
      ('quartic 2 Z',[xx+yy,xz-zx,zz+M*(yz+zy)-(1+M*M)*xx],yz+zy,[1,1,1]),
      ('quartic 3',[xy+yx,zz+xx,xz+zx+A*xx+M*yy],-D*xx-L*yy-M*(yz+zy),[1,1,1]),
      ('quartic 4',[xy-yx,zz+xx,xz+zx+A*xx+M*yy],-M*(yz-zy),[-1,-1,-1])]
    for p in [I,-I]: cases.append(('quartic 5 '+str(p),[xy-p*yx,zz-xx,xz-zx+M*yy],M*(yz-p*zy),[-p,p,-p]))
    records=[]
    for name,rs,G,signs in cases:
        cols=[]
        for r in rs:
            for j in range(3):
                for side in [0,1]:
                    vec=s.zeros(27,1)
                    for w,c in zip(pairs,r): vec[ti[(j,)+w if side==0 else w+(j,)]]+=c
                    cols.append(vec)
        X=s.Matrix.hstack(*cols);targets=[]
        for j,c in enumerate(signs):
            vec=s.zeros(27,1)
            for w,a in zip(pairs,G):vec[ti[w+(j,)]]+=a;vec[ti[(j,)+w]]-=c*a
            targets.append(vec)
        Y=s.Matrix.hstack(*targets)
        sol,free=X.gauss_jordan_solve(Y)
        sol=sol.subs({p:0 for p in free})
        assert all(s.cancel(e)==0 for e in X*sol-Y)
        denoms={str(s.factor(s.denom(s.cancel(e)))) for e in sol}
        assert denoms <= {'1', 'm'}, denoms
        records.append({'case':name,'coefficient_denominators':sorted(denoms),'identities':3})
    return records

def main():
    v,alpha,delta,h,a,m=s.symbols('v alpha delta h a m')
    result={'first_cubic':[quarter_first(H,v) for H in [s.S(1),s.S(-1),I,-I]],
            'second_cubic':[quarter_second(s.diag(h,h),alpha,delta,h),quarter_second(s.Matrix([[0,1],[-I,0]]),alpha,delta)],
            'factor_twists':quartic_twists(a,m),
            'factor_normality':factor_normality(),
            'scope':'Exact coefficient identities only. All-degree freeness and AS regularity require the accompanying proofs; no sampled parameters, stored certificates, or external assets used.'}
    print(json.dumps(result,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
