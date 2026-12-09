"""Regular locus and exact growth obstructions for the opposite balanced lines."""
from functools import lru_cache
from itertools import product

import sympy as sp

from exact_multivariate_hilbert import FractionField,hilbert
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,native_tensor,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_opposite import coefficients,x
from verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive import off
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank
from verify_scalar_minus_zero_rank_five_three_generic_regular import check_rank

s = sp.Symbol("s")
T = s-1/s
H = s+1/s
y0,z0 = (x-T)/2,(H**2/x-T)/2
pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
indices = (["123,015"]*2+["023,235"]*2+["012,012 012,013 012,014 012,015 012,023"]*4
           +["12346,01234","01234,01245","02345,01234 02345,01235","01267,01234 01267,01235"])


keys = (R,a,b,c,d,g,i,l,m,p,f,k,o,r,t,u,beta,gamma)


@lru_cache(maxsize=1)
def native_evaluator():
    W = native_tensor(off,beta,gamma,R,{key:key for key in keys})
    cols = sp.Matrix.hstack(*[W[:,4*j+h]+W[:,4*h+j] for j,h in pairs])
    assert all(sp.Poly(w,*keys,domain=sp.ZZ).as_expr()==sp.expand(w) for w in cols)
    return sp.lambdify(keys,list(cols),modules="math",cse=True)


def table(params,field):
    return native_table({key:field.from_sympy(sp.factor(params[key])) for key in keys},field)


def native_table(params,field):
    entries = [field(w) for w in native_evaluator()(*(params[key] for key in keys))]
    return [entries[j:j+6] for j in range(0,len(entries),6)]


def check_positive():
    variables = (s,x,d)
    field = FractionField(variables)
    C = table(coefficients(T,y0,z0,d),field)
    def vec(*entries):
        return [field.from_sympy(sp.sympify(w)) for w in entries]
    X,E,P,Q = [vec(*(1 if j==k else 0 for j in range(4))) for k in range(4)]
    z,partner = vec(0,0,H/x,1),vec(0,0,-H/x,1)
    w1 = vec(-T*y0,0,-z0-1,y0+1)
    w2 = vec(-x*(s+1)*y0/(x+H),-x*(s-1)/(s*(x-H)),1,0)
    planes = [(X,E),(P,Q),(E,w1),(z,w2)]
    matrices = []
    for pt,other in [(X,X),(E,E),(z,partner),(partner,z)]:
        left = product_rows(C,pt)
        assert all(not dot(other,col) for col in zip(*left))
        matrices.extend([left,product_rows(C,pt,False)])
    for first,last in planes:
        matrices.append(product_rows(C,first)+product_rows(C,last))
    for source,extra,plane in [(X,E,planes[2]),(E,w1,planes[1]),(z,P,planes[3]),(z,w2,planes[0])]:
        rows = product_rows(C,extra)
        assert rank(product_rows(C,source)+[[dot(pt,col) for col in zip(*rows)] for pt in plane],field)==3
    y,zeta = vec(y0,z0)
    blocks = [[y-1,y*(y-1),1-zeta,-y*(1-zeta)],[y+1,-(zeta+1),-y*(y+1),-y*(zeta+1)]]
    for j,(block,ids) in enumerate(zip(blocks,[(8,9,12,13),(2,3,6,7)])):
        v, = nullspace(matrices[8+j],field)
        tensor = [dot(row,v) for row in C]
        target = [field.zero]*16
        for idx,val in zip(ids,block):
            target[idx] = val
        assert tensor[ids[0]] and all(a0*block[0]==b0*tensor[ids[0]] for a0,b0 in zip(tensor,target))
        assert block[0]*block[3]-block[1]*block[2]==[2*y*(y-1)*(zeta-1),-2*y*(y+1)*(zeta+1)][j]
    factors = [s,T,x,y0,z0,y0-z0,y0-1,y0+1,z0-1,z0+1,d-T,d-T/2]
    units = set()
    for value in factors:
        num,den = sp.fraction(sp.factor(value))
        units.update(sp.Poly(factor,*variables).monic().as_expr() for factor,_ in sp.factor_list(num)[1])
        assert all(sp.Poly(factor,*variables).monic().as_expr() in units for factor,_ in sp.factor_list(den)[1])
    def polynomial(native):
        return sp.Poly.from_dict({mon:sp.Rational(int(v.p),int(v.q))
                                  for mon,v in native.to_dict().items()},*variables).as_expr()
    for j,(mat,witness) in enumerate(zip(matrices,indices)):
        check_rank(mat,3 if j<8 else 5,witness,units,coefficients=field,variables=variables,
                   parts=lambda w:(polynomial(w.n),polynomial(w.d)))


def check_hilbert():
    for y,D,variables,expected in [
        (sp.S.One,d,(t,d),[1,4,10,20,37]),(-sp.S.One,d,(t,d),[1,4,10,20,37]),
        ((x-t)/2,t/2,(t,x),[1,4,10,20,35,60]),
    ]:
        z = (2-t*y)/(t+2*y)
        field = FractionField(variables)
        C = table(coefficients(t,y,z,D),field)
        rels = [[(j//4,j%4,C[j][h]) for j in range(16) if C[j][h]] for h in range(6)]
        assert hilbert(rels,field,len(expected)-1)[0]==expected


def check_growth():
    field = FractionField([s,x])
    C = table(coefficients(T,y0,z0,T),field)
    ratio = field.from_sympy(H/x)
    point = [field.zero,field.zero,ratio,field.one]
    partner = [field.zero,field.zero,-ratio,field.one]
    for first,last in [(point,partner),(partner,point)]:
        assert all(not dot(last,col) for col in zip(*product_rows(C,first)))
    outgoing = nullspace(list(map(list,zip(*product_rows(C,point)))),field)
    incoming = nullspace(list(map(list,zip(*product_rows(C,point,False)))),field)
    assert len(outgoing)==len(incoming)==2
    rows = [[dot(last,col) for col in zip(*product_rows(C,first))] for first,last in product(outgoing,incoming)]
    block, = nullspace(list(map(list,zip(*rows))),field)
    assert block[0]*block[3]-block[1]*block[2]


if __name__=="__main__":
    check_positive()
    check_hilbert()
    check_growth()
    print("PASS: all regular opposite balanced lines, degenerate base coefficients and both excluded sections")
