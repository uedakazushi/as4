#!/usr/bin/env python3
"""Check the nine phase generators and a nonzero discriminant of the true monic cover."""
import hashlib
from itertools import combinations_with_replacement
from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat, nmod_poly
from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_qplus_parent_monic_ell_eight import BASE, CERT

P, K = 65537,4079
N, S, R = 7,11,13
EXPECTED = [37885,23912,54884,61584,60008,10525,9870,53655,1]
OLD_SHA = '86c9a2798dd42b18055fcc65bb8dac8c30c276f0885a89a608d089981b89f19c'
COVER_SHA = 'b2f39fda7fa1d11263e4952178de0c8e523e149680998633b8b3cc3481a084e2'


def scalar(c):
    q=fmpq(c)
    return int(q.p)*pow(int(q.q),-1,P)%P


def phase_columns(mons):
    # (x0,X,Y,b) <-> (h,X,Y,b) is a shear over the genuine parent unit ring.
    C=fmpq_mpoly_ctx.get(('h','x','y','b','alpha','delta'))
    h,x,y,b,alpha,delta=C.gens()
    shift=alpha*x+delta*b
    expected={tuple(int(j==a)+int(j==b) for j in range(4))
              for a,b in combinations_with_replacement(range(4),2) if (a,b)!=(2,2)}
    assert set(map(tuple,mons))==expected
    for m in mons:
        term=h**m[0]*x**m[1]*y**m[2]*b**m[3]
        image=term.compose(h-shift,x,y,b,alpha,delta)
        assert all(tuple(e[:4]) in expected for e in image.to_dict())
        assert image.compose(h+shift,x,y,b,alpha,delta)==term


def entry(encoded):
    assert not encoded['imag'] and encoded['den']==[[[0,0,0,0,0],'1']]
    values={}
    for (a,b,c,d,k),coef in encoded['real']:
        v=scalar(coef)*pow(N,a,P)*pow(S,b,P)*pow(R,c,P)*pow(K,k,P)
        values[d]=(values.get(d,0)+v)%P
    return nmod_poly([values.get(j,0) for j in range(max(values,default=-1)+1)],P)


def in_base(expr):
    C=fmpq_mpoly_ctx.get(('n','s','r','l','k'))
    poly=fmpq_mpoly(expr,C)
    assert all(not(a or c or d) for a,b,c,d,k in poly.to_dict())
    return sum(scalar(v)*pow(S,int(b),P)*pow(K,int(k),P)
               for (a,b,c,d,k),v in poly.to_dict().items())%P


def main():
    assert (K*K+2*K-1)%P==0
    for path,sha in ((BASE,OLD_SHA),(CERT,COVER_SHA)):
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==sha
    cover=archive(CERT)
    source=archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    phase_columns(source['actual_phase2_monomials'])
    matrix=[[entry(q) for q in row] for row in source['actual_original_physical_closed_Q']]
    assert cover['ambient_monic_ell_degree']==8
    t=nmod_poly([0,1],P)
    J=t*t+(R+1)*(N-3)*t+R*N*N-(R*R+4*R+1)*N+3*(R*R+R+1)
    result=nmod_poly([],P)
    for record,weight in zip(cover['leading_records'],cover['bezout_weights_in_K_s'],strict=True):
        ids=record['rows']
        # The pinned monic-cover calculation proves the total ell degree is at most 14.
        interpolated=nmod_poly([],P)
        factor=nmod_poly([1],P)
        for z in range(15):
            det=int(nmod_mat([[int(q(z)) for q in matrix[i]] for i in ids],P).det())
            interpolated+=factor*((det-int(interpolated(z)))*pow(int(factor(z)),-1,P)%P)
            factor*=t-z
        quotient,remainder=divmod(interpolated,t*t*J*J)
        assert not remainder
        scale=scalar(record['rational_scale'])
        for v,e in zip((S,R,S-1,S+1,R-1),record['base_unit_powers'],strict=True):
            scale=scale*pow(v,e,P)%P
        assert int(quotient.leading_coefficient())==scale*in_base(record['primitive_leading_polynomial'])%P
        result+=quotient*(in_base(weight)*pow(scale,-1,P)%P)
    assert result==nmod_poly(EXPECTED,P)
    assert int(result.resultant(result.derivative()))==49065
    print('PASS nine-generator shear; true degree-eight cover has discriminant 49065 modulo 65537 at (7,11,13)')


if __name__=='__main__':
    main()
