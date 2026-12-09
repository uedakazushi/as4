"""Uniform six-step Koszul filtration on every degenerate tangent coefficient."""

from itertools import product
from sympy.polys.matrices import DomainMatrix
import sympy as sp

from verify_semisimple_direct345_mixed_rank_two_pencils import adjacent
from verify_semisimple_direct347_sparse_secants import lower_by_units
from verify_semisimple_direct348_diagonal_secant_filtration import compressed


def verify(b):
    a,d=sp.symbols("a d")
    i4=sp.eye(4)
    j=i4[:,1]-i4[:,2]
    s=i4[:,1]+i4[:,2]
    p0=a*i4[:,0]+i4[:,3]
    d0=d*i4[:,0]+i4[:,3]
    e=i4[:,0].row_join(i4[:,1]+i4[:,2])
    f=i4[:,0].row_join(i4[:,1]-i4[:,2])
    h=sp.Matrix([[0,b],[b,0]])
    j0=sp.Matrix([[0,1],[-1,0]])
    g=adjacent(e,f,h)
    ev=(j*p0.T+p0*j.T).row_join(g).col_join(g.T.row_join(s*d0.T+d0*s.T))
    od=(e*j0*e.T).row_join(e*h*f.T).col_join((-f*h.T*e.T).row_join(-f*j0*f.T))
    flat=sp.zeros(16)
    for ids,mat in [((0,1,4,5,10,11,14,15),ev),((2,3,6,7,8,12,9,13),od)]:
        for i,k in product(range(8),repeat=2):
            flat[ids[i],ids[k]]=mat[i,k]
    rel=sp.zeros(16,6)
    ds=[{1:1,4:-1},{0:a,5:1,10:-b},{11:1,14:1},{10:d,15:1,0:-b},
        {2:1,8:-b},{3:1,6:1,12:b,9:-b}]
    for m,row in enumerate(ds):
        for i,cf in row.items():
            rel[i,m]=cf
    pivot=[1,5,11,15,2,3]
    coeff=rel*rel[pivot,:].inv()
    assert (flat-coeff*flat[pivot,:]).applyfunc(sp.expand)==sp.zeros(16)
    rules=[[(k,1)]+[(p,-coeff[k,j]) for j,p in enumerate(pivot) if coeff[k,j]!=0]
           for k in range(16) if k not in pivot]
    m2=[coeff[[4*i+j for i in range(4)],:] for j in range(4)]
    m3=[sp.Matrix([[flat[p,4*j+l] for l in range(4)] for p in pivot]) for j in range(4)]
    # The dummy variable never occurs, so only nonzero rational constants are used.
    unit=sp.Symbol("unit")
    lower_by_units(compressed(m2,rules),20,unit)
    lower_by_units(compressed(m3,rules),15,unit)
    trace=[(2,0,1,8),(8,0,3,2),(10,8,1,12),(12,8,2,10),(14,12,1,14),(15,14,0,15)]
    ideals={0:(0,0,0,0,0)}
    spans={0:sp.zeros(0,6)}
    for m,_,_,_ in trace:
        ids=[j for j in range(4) if m>>j&1]
        prod=coeff[[4*j+l for j in ids for l in range(4)],:]
        left=sp.Matrix.hstack(*(m2[j] for j in ids))
        r,l=prod.rank(),left.rank()
        lower_by_units(prod,r,unit)
        lower_by_units(left,l,unit)
        ideals[m]=(0,len(ids),r,l,1)
        spans[m]=prod
    for m,p,i,c in trace:
        assert m==p|(1<<i) and not(p>>i&1)
        inc=sp.Matrix.vstack(spans[p],coeff[[4*i+j for j in range(4) if c>>j&1],:])
        assert inc.rank()==ideals[p][2]
        for n,h0 in enumerate((1,4,6,4,1)):
            assert h0-ideals[c][n]==(ideals[m][n+1]-ideals[p][n+1] if n<4 else 0)



def exclude_open_signs():
    eye=sp.eye(4)
    j=sp.Matrix([[0,1],[-1,0]])
    h=sp.diag(-1,1)
    e=eye[:,0].row_join(eye[:,1]+eye[:,2])
    f=eye[:,0].row_join(eye[:,1]-eye[:,2])
    g=adjacent(e,f,h)
    for b in (-1,1):
        pp=sp.Matrix([[0,b,-b,1],[b,0,-1,b],[-b,-1,0,-b],[1,b,-b,0]])
        mat=sp.zeros(16,6)
        for k,l in product(range(4),repeat=2):
            mat[(0,1,4,5)[k],l]=pp[k,l]
            mat[(10,11,14,15)[k],l]=g[l,k]
        # Embed E and E-prime into the actual UV/VU order.
        mixed=(2,3,6,7,8,12,9,13)
        real=(e*j).col_join(-f*h.T)
        for k,l in product(range(8),range(2)):
            mat[mixed[k],4+l]=real[k,l]
        rows={}
        n=0
        for pos in range(4):
            for pre in range(4**pos):
                for suf in range(4**(3-pos)):
                    for r in range(6):
                        for i in range(16):
                            v=mat[i,r]
                            if v:
                                rows[n,(16*pre+i)*4**(3-pos)+suf]=v
                        n+=1
        assert DomainMatrix.from_Matrix(sp.SparseMatrix(n,1024,rows)).to_field().rank()==966
if __name__=="__main__":
    verify(1)
    verify(-1)
    exclude_open_signs()
    print("PASS both tangent signs, all coefficients: constant-pivot Frobenius ranks and six-step Koszul filtration")
