"""Check the three-entry and anti-diagonal rank-two secant pencils."""

from itertools import product
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_semisimple_direct348_diagonal_secant_filtration import compressed

from verify_semisimple_direct345_mixed_rank_two_pencils import A,B,F,c,adjacent,cyclic_defects


def exclusions():
    eye=sp.eye(4)
    es,es1=eye[:,[0,3]],eye[:,[1,2]]
    j=sp.Matrix([[0,1],[-1,0]])
    h=sp.Matrix([[0,1],[-1,1]])
    g=adjacent(es,es1,h)
    eq=cyclic_defects(g.T*F.adjugate()*g)
    assert any(s*2*A*A in eq for s in (-1,1))
    assert any(s*(2*A*B-1) in eq for s in (-1,1))
    h=sp.Matrix([[0,1],[-1,0]])
    g=adjacent(es,es1,h)
    assert cyclic_defects(g.T*F.adjugate()*g)=={0,2*A*B-1,1-2*A*B}
    f=F.subs({A:1,B:sp.Rational(1,2)})
    rel=sp.zeros(16,6)
    up=(0,1,4,5)
    vp=(10,11,14,15)
    for i,l in product(range(4),repeat=2):
        rel[up[i],l]=f[i,l]
        rel[vp[i],l]=g[l,i]
    em=j.col_join(-h.T)
    for i,l in product(range(4),range(2)):
        rel[(2,7,12,9)[i],4+l]=em[i,l]
    # The 288-by-256 insertion matrix over QQ(c). No regular fiber can
    # have fewer relations, so this generic upper rank serves all c.
    rows={}
    n=0
    for slot in range(3):
        for pre in range(4**slot):
            for suf in range(4**(2-slot)):
                for r in range(6):
                    for i in range(16):
                        val=rel[i,r]
                        if val:
                            rows[n,(16*pre+i)*4**(2-slot)+suf]=val
                    n+=1
    matrix=sp.SparseMatrix(288,256,rows)
    assert DomainMatrix.from_Matrix(matrix).to_field().rank()==218
    print("PASS sparse secants: native inverse constraints and exact generic anti-diagonal fourth dimension 38")


def anti_native(C,D,E):
 J=sp.Matrix([[0,1],[-1,0]])
 i=sp.eye(4); es=i[:,[0,3]]; es1=i[:,[1,2]]
 h=sp.Matrix([[0,1],[-1,0]])
 g=adjacent(es,es1,h)
 f0=i[:,1]-i[:,2];q=i[:,0]+i[:,3]+C*(i[:,1]+i[:,2])
 t=(i[:,3]-i[:,0])/2;d=D*(i[:,0]+i[:,3])+E*(i[:,1]+i[:,2])
 ev=(f0*q.T+q*f0.T).row_join(g).col_join(g.T.row_join(t*d.T+d*t.T))
 od=(es*J*es.T).row_join(es*h*es1.T).col_join((-es1*h.T*es.T).row_join(es1*J*es1.T))
 pure=(0,1,4,5,10,11,14,15); mixed=(2,3,6,7,8,12,9,13);flat=sp.zeros(16)
 for o,mat in [(pure,ev),(mixed,od)]:
  for x,y in product(range(8),repeat=2):flat[o[x],o[y]]=mat[x,y]
 rel=sp.zeros(16,6)
 ds=[{1:1,4:-1},{0:2,5:2,1:2*C,4:2*C,10:1,15:1},{10:1,15:-1},
     {1:1,4:1,10:D,11:E,14:E,15:D},{2:1,12:1},{7:1,9:1}]
 for j,r in enumerate(ds):
  for q,v in r.items():rel[q,j]=v
 piv=[4,0,10,11,2,7]
 coeff=(rel*rel[piv,:].inv()).applyfunc(sp.cancel)
 assert (flat-coeff*flat[piv,:]).applyfunc(sp.cancel)==sp.zeros(16)
 return flat,coeff,piv,rel

def lower_by_units(m, rank, e):
    """Eliminate on localized unit monomials; every step works on all e != 0."""
    rem=m
    for _ in range(rank):
        options=[]
        rows=[sum(v!=0 for v in rem.row(i)) for i in range(rem.rows)]
        cols=[sum(v!=0 for v in rem.col(j)) for j in range(rem.cols)]
        for i,j in product(range(rem.rows),range(rem.cols)):
            v=rem[i,j]
            if v==0:
                continue
            n=v.as_powers_dict().get(e,0)
            if (v/e**n).is_Rational:
                options.append((rows[i]*cols[j],rows[i]+cols[j],abs(n),i,j))
        assert options
        *_,i,j=min(options)
        r=[x for x in range(rem.rows) if x!=i]
        c=[x for x in range(rem.cols) if x!=j]
        rem=(rem[r,c]-rem[r,[j]]*rem[[i],c]/rem[i,j]).applyfunc(sp.cancel)


def anti_regular():
    C,D,E=sp.symbols("C D E")
    flat,coeff,piv,rel=anti_native(C,D,E)
    for i,j,k,h in product(range(4),repeat=4):
        assert sp.expand(flat[4*i+j,4*k+h]-(1 if h>=2 else -1)*flat[4*h+i,4*j+k])==0
    rules=[[(k,1)]+[(p,-coeff[k,j]) for j,p in enumerate(piv) if coeff[k,j]!=0]
           for k in range(16) if k not in piv]
    mat2=[coeff[[4*i+j for i in range(4)],:] for j in range(4)]
    mat3=[sp.Matrix([[flat[p,4*j+l] for l in range(4)] for p in piv]) for j in range(4)]
    lower_by_units(compressed(mat2,rules),20,E)
    lower_by_units(compressed(mat3,rules),15,E)
    trace=[(1,0,0,8),(2,0,1,4),(4,0,2,1),(8,0,3,2),
           (9,8,0,12),(12,8,2,9),(14,12,1,14),(15,14,0,15)]
    ideals={0:(0,0,0,0,0)}
    spans={0:sp.zeros(0,6)}
    for m,_,_,_ in trace:
        ids=[j for j in range(4) if m>>j&1]
        prod=coeff[[4*j+l for j in ids for l in range(4)],:]
        left=sp.Matrix.hstack(*(mat2[j] for j in ids))
        r,l=prod.rank(),left.rank()
        lower_by_units(prod,r,E)
        lower_by_units(left,l,E)
        ideals[m]=(0,len(ids),r,l,1)
        spans[m]=prod
    for m,p,i,h in trace:
        assert m==p|(1<<i) and not(p>>i&1)
        inc=sp.Matrix.vstack(spans[p],coeff[[4*i+j for j in range(4) if h>>j&1],:])
        assert inc.rank()==ideals[p][2]
        for n,dn in enumerate((1,4,6,4,1)):
            assert dn-ideals[h][n]==(ideals[m][n+1]-ideals[p][n+1] if n<4 else 0)
    nil=rel.subs(E,0)
    ins=sp.kronecker_product(nil,sp.eye(4)).row_join(sp.kronecker_product(sp.eye(4),nil))
    assert DomainMatrix.from_Matrix(ins).to_field().rank()==42
    print("PASS anti-diagonal rank two: full E!=0 three-parameter family, eight Koszul filtration steps and all E=0 excluded")


if __name__=="__main__":
    exclusions()
    anti_regular()
