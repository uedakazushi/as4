#!/usr/bin/env python3
"""Uniform tensor checks and all three curved nonsemisimple boundary families."""
import itertools
import json
from pathlib import Path

import sympy as s
from verify_triple31_jordan import act, cyclic
from verify_triple31_subregular import invariant_tensor, normalizer, add, scale


def main():
    a=s.symbols('a')
    def red(value):
        num,den=s.cancel(value).as_numer_denom()
        assert den.free_symbols <= {a}
        inv=s.invert(den,a**4+1,a)
        return s.rem(s.Poly(s.expand(num*inv),a),s.Poly(a**4+1,a)).as_expr()
    triples=list(itertools.product(range(3),repeat=3))
    pairs=list(itertools.product(range(3),repeat=2))
    pos={word:i for i,word in enumerate(triples)}
    def build(f,G,g):
        nu=s.diag(1,1,1,-a);nu[:3,:3]=a*G
        term={(3,)+word:value for word,value in f.items()}
        w={}
        for power in range(4):
            w=add(w,scale(term,(-1)**power));term=cyclic(term,nu)
        for j,value in enumerate(g):
            for word,factor in [((j,3,3,3),1),((3,j,3,3),a),
                                ((3,3,j,3),a*a),((3,3,3,j),a**3)]:
                w[word]=w.get(word,0)+factor*value
        Tw=cyclic(w,nu)
        assert all(red(w.get(word,0)+Tw.get(word,0))==0
                   for word in itertools.product(range(4),repeat=4))
        return w
    dimensions=[]
    for N in [s.Matrix([[0,1,0],[0,0,0],[0,0,0]]),
              s.Matrix([[0,1,0],[0,0,1],[0,0,0]])]:
        G=s.eye(3)+N+N*N/2
        total=s.zeros(27)
        for col,word in enumerate(triples):
            for place in range(3):
                for j in range(3):
                    out=list(word);out[place]=j
                    total[pos[tuple(out)],col]+=N[j,word[place]]
        kernel=total.nullspace();dimensions.append(len(kernel))
        fv=s.Matrix.hstack(*kernel)*s.Matrix(s.symbols('c0:'+str(len(kernel))))
        f=dict(zip(triples,fv))
        gg=N.nullspace();g=s.Matrix.hstack(*gg)*s.Matrix(s.symbols('g0:'+str(len(gg))))
        assert G*g==g
        Gf=act(f,[G,G,G])
        assert all(s.expand(Gf[word]-f[word])==0 for word in triples)
        w=build(f,G,g)
        D=a*G
        R=s.Matrix(9,3,lambda i,j:f[pairs[i]+(j,)])
        L=s.Matrix(9,3,lambda i,j:f[(j,)+pairs[i]])
        M=(-a**3*R).row_join(a**3*L*D.inv().T).col_join((a*a*g.T).row_join(a**3*g.T))
        order=pairs+[(3,3)]+[(i,3) for i in range(3)]+[(3,i) for i in range(3)]
        F=s.Matrix(16,16,lambda i,j:w.get(order[i]+order[j],0))
        target=s.zeros(16);target[:10,10:]=M
        target[10:,:10]=a**-3*s.diag(D,D)*M.T
        assert all(red(value)==0 for value in F-target)
    assert dimensions==[13,7]

    # Degenerate support chart: retain both shear parameters, no localization.
    rho,eta,A0,B0,C0,H=s.symbols('rho eta A0 B0 C0 H')
    f={(0,0,1):-eta*A0,(0,0,2):A0,(0,1,1):-a*a*eta*H-eta*C0,
       (0,1,2):C0,(0,2,1):a*a*H-eta*B0,(0,2,2):B0,
       (1,0,1):-eta*H,(1,0,2):H}
    support=[word for word in triples if word[0] in (0,1) and word[2] in (1,2)]
    u=s.symbols('u0:12');general=dict(zip(support,u))
    equations=[general.get((1,i,j),0)+a*a*(general.get((i,j,1),0)+eta*general.get((i,j,2),0))
               for i,j in pairs]
    mat,_=s.linear_eq_to_matrix(equations,u)
    columns=mat.rref()[1];rows=mat.T.rref()[1]
    assert len(columns)==len(rows)==8
    minor=s.factor(mat[list(rows),list(columns)].det())
    assert minor.free_symbols <= {a}
    assert s.gcd(minor,a**4+1)==1
    subst={ui:f.get(word,0) for ui,word in zip(u,support)}
    assert all(red(eq.subs(subst))==0 for eq in equations)
    free_rows=[support.index(word) for word in ((0,0,2),(0,2,2),(0,1,2),(1,0,2))]
    family=s.Matrix([f.get(word,0) for word in support]).jacobian([A0,B0,C0,H])
    assert family[free_rows,:]==s.eye(4)
    NF={}
    for word,value in f.items():
        for place in range(3):
            if word[place]!=1:
                out=list(word);out[place]=1;out=tuple(out)
                NF[out]=NF.get(out,0)+value*(rho if word[place]==0 else eta)
    assert red(NF[(1,0,1)]+eta*NF[(1,0,2)]-eta*H)==0
    assert red(NF[(1,2,1)]+rho*NF[(0,2,1)]-a*a*rho*H)==0

    # All-parameter curved normal forms, including their t shear.
    A,E=s.symbols('A E');K=2*A+E
    G=s.Matrix([[1,1,0],[0,1,0],[0,0,1]])
    checks=[]
    for q,which in [(-a*a,0),(a,2),(-a,2)]:
        coeff=(0,-A,0,(E+A)/q,0,0,1,-1/q,-A/q**2,0,1/q**2,0,0)
        f=invariant_tensor(coeff)
        theta=s.Matrix([[q,-q*K,0],[0,q,0],[0,0,q**-2]])
        g=s.eye(3)[:,which]
        assert all(red(v)==0 for v in theta*g+a*a*g)
        assert G*g==g
        for word in triples:
            assert red(f[word]-sum(theta[word[0],j]*f[word[1:]+(j,)] for j in range(3)))==0
        sigma=a*G*theta.inv()
        expected=s.Matrix([[a/q,a*(K+1)/q,0],[0,a/q,0],[0,0,a*q*q]])
        assert all(red(v)==0 for v in sigma-expected)
        w=build(f,G,g)
        rules={(1,0):{(0,1):1,(0,0):A},(1,2):{(2,1):1/q,(0,2):E},
               (2,0):{(0,2):q},(0,3):{(3,0):q/a},
               (1,3):{(3,1):q/a,(3,0):-q*(K+1)/a},
               (2,3):{(3,2):1/(a*q*q)}}
        if which==0: rules[(1,2)][(3,3)]=-q/a
        else: rules[(1,0)][(3,3)]=1/a
        ordering={3:0,0:1,2:2,1:3}
        for lhs,rhs in rules.items():
            assert all(tuple(ordering[j] for j in word)<tuple(ordering[j] for j in lhs) for word in rhs)
        normal,at=normalizer(rules)
        overlaps=[word for word in itertools.product(range(4),repeat=3)
                  if word[:2] in rules and word[1:] in rules]
        assert len(overlaps)==4
        for word in overlaps:
            assert all(red(v)==0 for v in add(at(word,0),scale(at(word,1),-1)).values())
        allpairs=list(itertools.product(range(4),repeat=2))
        for col in allpairs:
            assert all(red(v)==0 for v in normal({row:w.get(row+col,0) for row in allpairs}).values())
        rr,ss,hh,cc=s.symbols('r s h c')
        P=s.Matrix([[rr,ss,0],[0,rr,0],[0,0,hh]])
        Pf=act(f,[P,P,P])
        assert all(red(Pf.get(word,0)-rr*rr*hh*f[word])==0 for word in triples)
        error=cc*cc*P*g-rr*rr*hh*g
        assert s.expand(error[which]-(rr*(cc*cc-rr*hh) if which==0 else hh*(cc*cc-rr*rr)))==0
        checks.append({'q':str(q),'g':'xyz'[which],'overlaps':4,
                       'automorphism_condition':'c²=rh' if which==0 else 'c²=r²'})
    result={'status':'PASS','scope':'all nonsemisimple triple eighth-root boundary',
            'invariant_tensor_dimensions':dimensions,'cyclic_equations':512,
            'degenerate_kernel_minor':str(minor),
            'shear_obstructions':['eta*H','a²*rho*H'],'necessary_unit':'H != 0 from outer rank2',
            'curved_families':checks,'denominators':'only powers of a and rational constants',
            'limitations':'Homological input and exhaustiveness proofs in the text; independent audit pending.'}
    out=Path(__file__).resolve().parents[1]/'certificates/triple31_eighth_jordan_certificate.json'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: both Jordan tensors, degenerate shear exclusion and three curved normal forms')


if __name__=='__main__':
    main()
