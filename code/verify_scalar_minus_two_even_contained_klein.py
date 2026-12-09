"""Exact top, relation recognition and quadratic-dual dimensions in all six Artin types."""
from itertools import product
import sympy as sp

E=sp.eye(4)
vectors=E.columnspace()

def artin(blocks):
    # Each ordinary integer labels k[x]/x^n. The pair (2,2) is the local
    # binary complete intersection with basis 1,b,c,bc.
    monomials=[]
    for j,block in enumerate(blocks):
        if block==(2,2):monomials.extend((j,i,k) for i,k in ((0,0),(1,0),(0,1),(1,1)))
        else:monomials.extend((j,i,0) for i in range(block))
    unit=sp.Matrix([int(i==k==0) for _,i,k in monomials])
    def mul(x,y):
        z=sp.zeros(4,1)
        for i,(a,p,q) in enumerate(monomials):
            for j,(b,r,s) in enumerate(monomials):
                key=a,p+r,q+s
                if a==b and key in monomials:z[monomials.index(key)]+=x[i]*y[j]
        return z
    return unit,mul

def check(blocks,values):
    t,mul=artin(blocks)
    ell=sp.Matrix([values])
    scalar=lambda x:(ell*x)[0]
    assert scalar(t)==0
    form=sp.Matrix(4,4,lambda i,j:scalar(mul(vectors[i],vectors[j])))
    assert form.det()
    # A unit with nonconstant components where the local ring permits them.
    w=sp.Matrix([1,2,3,4])
    reg=sp.Matrix.hstack(*(mul(w,x) for x in vectors))
    winv=reg.inv()*t
    gram=sp.Matrix(4,4,lambda i,j:scalar(mul(winv,mul(vectors[i],vectors[j]))))
    def star(i,j):return mul(vectors[i],vectors[j])+values[i]*values[j]*w
    eta=[star(i,j) for i,j in product(range(4),repeat=2)]
    sym=sp.Matrix.hstack(*eta)
    assert sum((t[i]*sym[:,4*i:4*i+4] for i in range(4)),sp.zeros(4))==E
    pair=sym.T*gram*sym
    omega=[pair[4*i+j,4*k+l]+pair[4*i+l,4*j+k]-pair[4*i+k,4*j+l]
           for i,j,k,l in product(range(4),repeat=4)]
    value=lambda i,j,k,l:omega[64*i+16*j+4*k+l]
    assert all(value(i,j,k,l)==value(l,i,j,k)==value(j,i,l,k)
               for i,j,k,l in product(range(4),repeat=4))
    flat=sp.Matrix(16,16,omega)
    assert flat.rank()==6 and (flat-pair).rank()==2
    maps=[sp.eye(1),E,flat,sp.Matrix(4,64,omega),sp.Matrix([omega])]
    maps=[m[list(m.T.rref()[1]),:] for m in maps]
    assert [m.rows for m in maps]==[1,4,6,4,1]
    basis=[list(m.rref()[1]) for m in maps]
    quadratic=sp.Matrix.hstack(*maps[2].nullspace())
    for n in (3,4,5):
        previous=maps[n-1]
        words=[4*j+l for j in basis[n-2] for l in range(4)]
        reduce_words=previous[:,basis[n-1]].inv()*previous[:,words]
        relations=sp.kronecker_product(reduce_words,E)*sp.kronecker_product(sp.eye(len(basis[n-2])),quadratic)
        assert 4*previous.rows-relations.rank()==([1,4,6,4,1,0][n])
    # In the four-dimensional central-multiplication branch the intrinsic
    # Clifford involution line is zero.
    v=sp.symbols('t:16')
    T=sp.Matrix(4,4,v)
    rows=[maps[2][i,:].reshape(4,4) for i in range(6)]
    assert sp.Matrix([p for q in rows for p in T*q-q.T*T.T]).jacobian(v).rank()==16

def main():
    cases=[((1,1,1,1),(1,2,3,-6)),((2,1,1),(-3,1,1,2)),((2,2),(1,2,-1,3)),
           ((3,1),(1,0,2,-1)),((4,),(0,0,0,1)),(((2,2),),(0,0,0,1))]
    for blocks,ell in cases:check(blocks,ell)
    print('PASS. All six Artin types yield original rank six, the full quadratic-dual dimensions, and zero intrinsic Clifford line.')

if __name__=='__main__':main()
