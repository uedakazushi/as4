"""Check both regular charts, their intrinsic reflection line, and two base-point boundaries."""
from itertools import combinations_with_replacement
import sympy as sp
from verify_scalar_clifford import multiplication_matrix

def check_chart(variables,quadrics,sign):
    assert multiplication_matrix(quadrics,variables,5).rank()==56
    pair=list(combinations_with_replacement(range(4),2))
    # Evaluation of a polynomial on a symmetric relation with entries r_ij.
    pairing=sp.Matrix([[sp.Poly(q,*variables).coeff_monomial(variables[i]*variables[j])
                        for i,j in pair] for q in quadrics])
    raw=[]
    for vector in pairing.nullspace():
        r=sp.zeros(4)
        for v,(i,j) in zip(vector,pair):r[i,j]=r[j,i]=v
        raw.append(r*sign)
    assert len(raw)==6
    swap=sp.Matrix.hstack(*(r.reshape(16,1) for r in raw))
    plus=sp.Matrix.hstack(*((r+r.T).reshape(16,1) for r in raw))
    minus=sp.Matrix.hstack(*((r-r.T).reshape(16,1) for r in raw))
    assert (swap.rank(),plus.rank(),minus.rank())==(6,4,2)
    entries=sp.symbols('t:16')
    T=sp.Matrix(4,4,entries)
    linear=sp.Matrix([a for r in raw for a in T*r-r.T*T.T]).jacobian(entries)
    assert linear.rank()==15 and linear*sign.reshape(16,1)==sp.zeros(96,1)

def main():
    x,y,z,t=sp.symbols('x y z t')
    v=(x,y,z,t)
    check_chart(v,[x*y,x*x+y*y,z*z,t*t],sp.diag(1,-1,-1,-1))
    check_chart(v,[x*x+z*z,y*y+t*t,x*z,y*t],sp.diag(1,1,-1,-1))
    # In the first boundary the two mixed marks have coincident map values.
    for qs in ([x*x+t*t,y*y+z*z,x*z,y*t],[x*x+z*z,y*y+t*t,x*z,x*t]):
        assert multiplication_matrix(qs,v,5).rank()<56
    print('PASS. Both even two-commutator Clifford charts have regular fibers with a unique reflection line.')

if __name__=='__main__':main()
