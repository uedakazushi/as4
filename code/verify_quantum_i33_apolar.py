"""Uniform quadraticity of the finite apolar dual; all retained fibers are exact."""
from pathlib import Path
from itertools import product
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_jordan22 import candidates, WORDS
from polynomial_quotient import quotient_with_fiber_certificate


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0);x=sp.symbols('lambda')
    K=sp.QQ.algebraic_field(sp.CRootOf(a**4+1,0));P=K.poly_ring(x);xx=P.gens[0];D=P.get_field()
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
    # A stronger domain than needed for the final regularity theorem: only +/-1 are inverted.
    forbidden=cv((x-1)*(x+1))
    def is_unit(value):
        if not value:return False
        while not value.is_ground:
            common=value.gcd(forbidden)
            if common.is_ground:return False
            value=value.exquo(common)
        return True
    A1=[1,0,0,-x,0,a*a*x,x,0];A2=[0,-1,a*a,0,1,0,0,1]
    BB=[0,a**3*(1-x),-a*(1+x),0,a**3*(x-1),0,0,0,a*x*(1-x),0,0,0,0,-2*a**3,0,0]
    values={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],BB))
    wc=w.subs(values).applyfunc(red)
    index={word:j for j,word in enumerate(WORDS)};eigen=[a,a,-a,-a]
    assert all(red(eigen[word[0]]*wc[index[word[1:]+word[:1]]]+co)==0 for word,co in zip(WORDS,wc))
    coords={0:[[D.one]]};basis={0:[0]};flats=[]
    choices={1:([0,1,2,3],[0,1,2,3]),2:([0,1,2,3,5,7],[0,1,2,3,5,7]),
             3:([0,1,2,3],[0,1,2,3]),4:([2],[0])}
    for n in range(1,5):
        rr,cc=choices[n];flat=sp.Matrix(4**n,4**(4-n),list(wc))
        small=DomainMatrix([[D.convert(cv(flat[r,c]),P) for c in cc] for r in rr],(len(rr),len(cc)),D)
        determinant=small.det();assert is_unit(determinant.numer) and is_unit(determinant.denom)
        left=DomainMatrix([[D.convert(cv(flat[r,c]),P) for c in cc] for r in range(flat.rows)],(flat.rows,len(cc)),D)
        coordinate=left*small.inv();C=coordinate.to_list()
        complete=DomainMatrix([[D.convert(cv(e),P) for e in row] for row in flat.tolist()],flat.shape,D)
        selected=DomainMatrix([[D.convert(cv(flat[r,c]),P) for c in range(flat.cols)] for r in rr],(len(rr),flat.cols),D)
        assert (coordinate*selected-complete).is_zero_matrix
        assert all(not (C[r][j]-(D.one if k==j else D.zero)) for k,r in enumerate(rr) for j in range(len(rr)))
        assert all(is_unit(e.denom) for row in C for e in row)
        coords[n]=C;basis[n]=rr
        flats.append({'degree':n,'rank':len(rr),'basis_words':rr,'minor_columns':cc,
                      'minor':native(determinant.numer),'minor_denominator':native(determinant.denom),
                      'factorization':'exact','all_coordinate_denominators':'units away from lambda=+/-1'})
    relations=[]
    for k in range(16):
        if k in basis[2]:continue
        row=[D.zero]*16;row[k]=D.one
        for j,b in enumerate(basis[2]):row[b]=-coords[2][k][j]
        relations.append(row)
    def polynomial_rows(rows):
        out=[]
        for row in rows:
            den=P.one
            for e in row:den=den.lcm(e.denom)
            assert is_unit(den)
            out.append([e.numer*den.exquo(e.denom) for e in row])
        return out
    reports=[]
    for n,expected in [(3,4),(4,1),(5,0)]:
        prev=coords[n-1];dimprev=len(basis[n-1]);rows=[]
        # Quotient first by all relations in the first n-1 positions.
        # Every remaining relation is a word of length n-2 followed by a quadratic relation.
        for word in range(4**(n-2)):
            for relation in relations:
                row=[D.zero]*(4*dimprev)
                for pair,co in enumerate(relation):
                    if not co:continue
                    i,j=divmod(pair,4)
                    for k,v in enumerate(prev[4*word+i]):row[4*k+j]+=co*v
                rows.append(row)
        _,_,certificate=quotient_with_fiber_certificate(
            polynomial_rows(rows),4*dimprev,P,expected,forbidden,native)
        reports.append({'degree':n,'dimension':expected,'rank_certificate':certificate})
    report={'status':'PASS','scope':'Finite apolar dual equals the quadratic dual for every finite lambda except +/-1.',
            'field':'Q[a]/(a4+1)','inverted_polynomial':native(forbidden),
            'all_twisted_cyclic_coefficients':'zero','flattenings':flats,
            'quadratic_quotient_steps':reports,'all_degree_hilbert':[1,4,6,4,1],
            'vanishing_reason':'Quadratic quotient degree five is zero; degree-one generation forces all higher degrees zero.',
            'consequence':'Frobenius quadratic dual on this domain. Koszulity on the smaller Sklyanin domain follows from the separate dual normal-sequence proof, not from this Hilbert series alone.',
            'remaining':'lambda=-1 and infinity require separate work; lambda=1 is outside rank-(3,3). Independent audit pending.'}
    (root/'certificates/quantum_i33_apolar_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: uniform finite quadratic apolar dual, exact rank certificates and degree-five vanishing')


if __name__=='__main__':main()
