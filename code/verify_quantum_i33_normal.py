"""All-fiber normalizing quadrics and finite-quotient Hilbert/regular-sequence input."""
from pathlib import Path
import json
from itertools import product
import sympy as sp
from verify_double_jordan22 import candidates,WORDS
from polynomial_quotient import quotient_with_fiber_certificate


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0);x=sp.symbols('lambda')
    K=sp.QQ.algebraic_field(sp.CRootOf(a**4+1,0));P=K.poly_ring(x);xx=P.gens[0]
    def red(e):return sp.rem(sp.expand(e),a**4+1,a)
    def cv(e):
        out=P.zero
        for (pa,px),co in sp.Poly(red(e),a,x,domain=sp.QQ).terms():
            out+=P.convert(K.convert(co)*K.unit**pa,K)*xx**px
        return out
    def coefficient_expression(v):
        return sum(sp.Rational(co.numerator,co.denominator)*a**(len(v.to_list())-1-j)
                   for j,co in enumerate(v.to_list()))
    def native(v):return str(sp.factor(sum(coefficient_expression(co)*x**power[0] for power,co in v.items())))
    A1=[1,0,0,-x,0,a*a*x,x,0];A2=[0,-1,a*a,0,1,0,0,1]
    BB=[0,a**3*(1-x),-a*(1+x),0,a**3*(x-1),0,0,0,a*x*(1-x),0,0,0,0,-2*a**3,0,0]
    values={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],BB))
    R=F.subs(values).applyfunc(red);wc=w.subs(values).applyfunc(red)
    q1=sp.zeros(16,1);q1[4]=2*x;q1[10]=-a*a*x*(x-1);q1[15]=a*a*(x-1)
    q2=sp.zeros(16,1);q2[6]=x+1;q2[9]=a*(x-1);q2[12]=2*a**3
    q3=sp.zeros(16,1);q3[11]=1;q3[14]=1
    q4=sp.zeros(16,1);q4[10]=x;q4[15]=-a*a
    g=[1,-1,-a*a,a*a]
    assert all(red(co*(sp.prod(g[j] for j in word)+a*a))==0 for word,co in zip(WORDS,wc))
    # The scalar multiples of g are therefore automorphisms of every quadratic relation space.
    sigma1=[red(a**6*v) for v in g];sigma2=[red(a**7*v) for v in g]
    action=sp.diag(*[sigma2[i]*sigma2[j] for i,j in product(range(4),repeat=2)])
    assert (action*q1-a*a*q1).applyfunc(red)==sp.zeros(16,1)
    reports=[]
    forbidden=cv(x*(x-1)*(x+1)*(x*x-6*x+1))
    for stage,relations,expected,quadrics,automorphisms,inverted in [
        ('original',R,20,[q1,q2],[sigma1,sigma2],P.one),
        ('modulo_q1_q2',R.row_join(q1).row_join(q2),12,[q3,q4],[[1]*4,[1]*4],forbidden)]:
        cubic=sp.Matrix.hstack(sp.kronecker_product(relations,sp.eye(4)),
                               sp.kronecker_product(sp.eye(4),relations)).T
        D,coordinates,rank_report=quotient_with_fiber_certificate(
            [[cv(e) for e in row] for row in cubic.tolist()],64,P,expected,inverted,native)
        for q,sigma in zip(quadrics,automorphisms):
            for letter in range(4):
                vector=[D.zero]*64
                for word,co in enumerate(q):
                    if co==0:continue
                    vector[4*word+letter]+=D.convert(cv(co),P)
                    vector[16*letter+word]-=D.convert(cv(co*sigma[letter]),P)
                assert all(sum((vector[row]*coordinates[row][col] for row in range(64)),D.zero)==D.zero
                           for col in range(expected))
        reports.append({'stage':stage,'rank_certificate':rank_report,'normality_residuals':'all zero'})
        print('PASS stage:',stage,'constant fiber cubic dimension',expected,flush=True)
    report={'status':'PASS','scope':'q1,q2 normal in every finite fiber; q3,q4 central modulo them on the stated open domain.',
            'g':list(map(str,g)),'sigma1':list(map(str,sigma1)),'sigma2':list(map(str,sigma2)),
            'sigma2_on_q1':'a² q1','polynomial_quotient_certificates':reports,
            'extension_argument':'A constant-rank polynomial relation module is saturated after localization; a polynomial vector vanishing in its rational quotient belongs to it in every retained fiber.',
            'consequence':'Combined with the generic Hilbert lower bound and the Sklyanin-dual finite quotient, H_A=(1-t)^-4 and q1,q2,q3,q4 form a normal regular sequence on the open domain.',
            'remaining':'Koszul lifting and finite global dimension are not asserted by this finite certificate; exceptional values and infinity remain separate.'}
    (root/'certificates/quantum_i33_normal_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: global normality, localized centrality and all polynomial rank certificates')


if __name__=='__main__':main()
