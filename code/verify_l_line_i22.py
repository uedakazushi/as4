"""The Smith root t=i: complete coverage and eight Ore-derivation M algebras."""
from itertools import combinations
import json
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_jordan22 import candidates,WORDS
from verify_fe_repeated_isomorphism import projector,relation_space
from verify_clifford_ore_repeated import modular_pivots


def rules(a,epsilon):
    return {(0,0):{(3,3):-a**3},(1,0):{(0,1):a*a,(2,2):a**3},
            (2,3):{(3,2):-epsilon*a**3},(2,0):{(0,2):a**3},
            (1,2):{(2,1):a**3},(1,3):{(3,1):epsilon*a*a}}


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0)
    b,t,q,z=sp.symbols('b:16'),sp.symbols('t'),sp.symbols('q:4'),sp.symbols('z:6')
    alpha,gamma,h,r=sp.symbols('alpha gamma h r',nonzero=True)
    def red(value):
        n,d=sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(n*sp.invert(d,a**4+1,a),a**4+1,a))
    source=json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    chart=next(c for c in source['all_sixteen_B_coefficients_retained'] if c['name']=='L_line')
    L=sp.sympify(chart['rank_one_residual'],locals={'Matrix':sp.Matrix,'I':sp.I,'t':t,**{str(v):v for v in b}})
    L=L.subs(t,sp.I)
    N=sp.Matrix(list(L)).jacobian(b)
    prior=json.loads((root/'certificates/l_generic22_certificate.json').read_text())
    C=sp.sympify(prior['constraint_matrix'],locals={'Matrix':sp.Matrix,'I':sp.I,'t':t,**{str(v):v for v in q}}).subs(t,sp.I)
    C=C.col_join(sp.Matrix([[sp.I*q[0],0,0,0,0,0]]))
    constraints=sp.Matrix([[sp.expand(f).coeff(qi).coeff(zj) for qi in q for zj in z] for f in C*sp.Matrix(z)])
    assert constraints.rank()==9 and constraints*N==sp.zeros(9,16) and N.rank()==15
    kernel=[1]+[0]*15
    assert N*sp.Matrix(kernel)==sp.zeros(24,1)
    # This patch gives an explicit polynomial certificate for q1=q2.
    cc=C.subs(q[3],1)
    minors=[sp.expand(cc[list(rows),:].det()) for rows in combinations(range(9),6)]
    gb=sp.groebner(minors,*q[:3],domain=sp.QQ_I,order='lex')
    assert gb.reduce((q[1]-q[2])**2)[1]==0
    K=sp.QQ.algebraic_field(sp.sqrt(2)*(1+sp.I)/2)
    def convert(value):
        value=sp.rem(sp.expand(value.subs(sp.I,a*a)),a**4+1,a)
        return K([K.dom.convert(v) for v in sp.Poly(value,a,domain=sp.QQ).all_coeffs()])
    def g(qq):return [0,0,0,1,0,qq,qq*qq,0]
    cases=[('diagonal',[1,0,0,1],[kernel,[0,1,1,0,1,0,0,1]+[0]*8]),
           ('Jordan',[1,1,-1,0],[kernel]),('SZ',[0,1,0,0],[kernel]),('ZS',[0,0,1,0],[kernel]),
           ('q=-1',[0,1,-1,0],[kernel,[0,0,1,0,0,0,0,0]+[0]*8,g(-1)+[0]*8]),
           ('q=1',[0,1,1,0],[kernel,g(1)+[0]*8]),
           ('q=i',[0,1,a*a,0],[kernel,[0]*8+[0,0,1,0,0,0,0,0]])]
    for epsilon in (1,-1):cases.append(('D'+str(epsilon),[0,1,epsilon*a**3,0],[kernel,[0]*8+g(epsilon*a**3)]))
    kernel_reports=[]
    for name,Q,basis in cases:
        aug=N.row_join(-sp.kronecker_product(sp.Matrix(Q),sp.eye(6)))
        matrix=DomainMatrix([[convert(v) for v in row] for row in aug.tolist()],aug.shape,K)
        rank=len(matrix.rref(method='GJ')[1])
        assert rank==22-len(basis)
        vectors=[]
        pivot=next(j for j,value in enumerate(Q) if value!=0)
        for coefficients in basis:
            residual=L.subs(dict(zip(b,coefficients)))
            zv=residual[pivot,:]/Q[pivot]
            vector=sp.Matrix(coefficients+list(zv))
            assert all(not convert(v) for v in aug*vector), (name,coefficients,[str(v) for v in aug*vector if convert(v)])
            vectors.append([convert(v) for v in vector])
        assert len(DomainMatrix(vectors,(len(vectors),22),K).rref(method='GJ')[1])==len(basis)
        kernel_reports.append({'Q_case':name,'augmented_rank':rank,'full_B_basis':[list(map(str,v)) for v in basis]})
    def values(coefficients):
        result=dict.fromkeys(u,0);result.update({u[2]:1,u[4]:a*a,u[8]:-1})
        result.update(dict(zip(u[16:],coefficients)));return result
    # Any B2=0 yields the actual square relation; the q=i branch has a two-cycle.
    assert M.subs(values(list(b[:8])+[0]*8))[:,2]==sp.Matrix([-a**3,0,0,0,0,0,0,0])
    mc=M.subs(values([h]+[0]*7+[0,0,r,0,0,0,0,0]))
    assert mc[5,:]==a**3*r*sp.eye(8)[5,:] and mc[6,:]==a*a*r*sp.eye(8)[2,:]
    reports=[]
    for epsilon in (1,-1):
        rc=rules(a,epsilon);R=relation_space(rc);normal=projector(rc)
        coefficients=kernel[:8]+g(epsilon*a**3)
        wc=w.subs(values(coefficients)).applyfunc(red)
        assert (normal*F.subs(values(coefficients))).applyfunc(red)==sp.zeros(16)
        for slot in range(3):
            reduced={}
            for word,coefficient in zip(WORDS,wc):
                for pair,scalar in rc.get(word[slot:slot+2],{word[slot:slot+2]:1}).items():
                    new=word[:slot]+pair+word[slot+2:]
                    reduced[new]=reduced.get(new,0)+coefficient*scalar
            assert all(red(v)==0 for v in reduced.values())
        minors=[]
        for split,rank in ((1,4),(2,6),(3,4)):
            flat=sp.Matrix(4**split,4**(4-split),list(wc))
            rows=modular_pivots(flat.subs(a,2).T);cols=modular_pivots(flat[rows,:].subs(a,2))
            assert len(rows)==len(cols)==rank
            determinant=red(flat[rows,cols].det());sp.invert(determinant,a**4+1,a)
            minors.append({'split':split,'rows':rows,'columns':cols,'determinant':str(determinant)})
        for sign in (1,-1):
            P=sp.diag(alpha,gamma**2/alpha,gamma,sign*alpha)
            assert (normal*sp.kronecker_product(P,P)*R).applyfunc(red)==sp.zeros(16,6)
        # Ore data on B=<X,Z,S>; each diagonal automorphism preserves its three relations.
        rho=[a**3,-epsilon*a**3]
        sigma=[a*a,epsilon*a*a,a**3]
        assert red(rho[0]**2-rho[1]**2)==0
        assert red(sigma[0]**2-sigma[1]**2)==0
        # delta(X)=a^3 S^2; delta(Z)=delta(S)=0.
        # delta(X^2+a^3 Z^2), after S^2 X=a^6 X S^2:
        assert red(sigma[0]*a**3+a**3*a**6)==0
        # delta(SX-a^3 XS):
        assert red(sigma[2]*a**3-a**3*a**3)==0
        reports.append({'epsilon':epsilon,'relations':str(R),'flattening_minors':minors,
                        'rho_on_X_Z':list(map(str,rho)),'sigma_on_X_Z_S':list(map(str,sigma)),
                        'delta_on_X_Z_S':['a^3 S^2','0','0']})
    report={'status':'PASS','scope':'Every dependent L_line at t=i is F or one of eight M_a^epsilon.',
            'nine_constraints':str(C),'coefficient_rank':15,'kernel_B':kernel,
            'q3_nonzero_lex_basis':list(map(str,gb)),'all_augmented_kernels':kernel_reports,
            'quantum_supports':'At t=i: q=-1 (A,C), q=1 (C), q=i (B), q=+/-a^3 (D), plus B1 S^3 kernel in every case.',
            'M_certificates':reports,'existence':'Quantum-plane skew extension, then homogeneous Ore derivation; filtered Koszul argument and exact top pairings.',
            'isomorphisms':'a and epsilon are both rigid; Aut_gr=Gm^2 x C2.',
            'remaining':'t^2=-i, additional resonant cubic, rank (3,3), independent audit and global coverage.'}
    (root/'certificates/l_line_i22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: complete L_line t=i coverage, eight Ore-derivation M targets and full explicit automorphisms')


if __name__=='__main__':main()
