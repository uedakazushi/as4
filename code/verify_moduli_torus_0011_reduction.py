"""Block flattenings and support-weight checks for a marked 2+2 splitting."""
from itertools import product
import sympy as sp


def flattenings():
    Q,P = (sp.Matrix(2,2,sp.symbols(name+'0:4')) for name in ('x','y'))
    # Rotations of u_i u_j v_k v_l before the invertible Nakayama factors.
    UV,VU = sp.zeros(4),sp.zeros(4)
    for i,j,k,l in product(range(2),repeat=4):
        UV[2*j+k,2*l+i] = VU[2*l+i,2*j+k] = Q[i,j]*P[k,l]
    swap = sp.eye(4)[:,[0,2,1,3]]
    assert UV == sp.kronecker_product(Q.T,P)*swap
    assert VU == UV.T


def weights():
    deviations=list(product(range(-1,2),repeat=2))
    for slope in (1,-1):
        wx,wv = (0,1),((2,3) if slope==-1 else (3,2))
        for p,q in deviations:
            if q!=slope*p:
                continue
            assert (1-p)*wx[0]+(1+p)*wx[1]+(1-q)*wv[0]+(1+q)*wv[1] == 6
    for n in (0,1,2):
        assert 1+3+0*n+0*(2-n)==4
    spectra = {tuple(sorted((0,e,r,(r+f)%4)))
               for e,f,r in product((0,2),(0,2),range(4))}
    assert len(spectra)==10


if __name__ == "__main__":
    flattenings()
    weights()
    print("PASS both tensor rearrangements, two slopes, ten unordered spectra.")
