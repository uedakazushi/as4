"""Regularity, Hilbert obstruction and both exchanges on every nonresonant conic."""
import sympy as sp

from exact_multivariate_hilbert import FractionField,hilbert
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,native_tensor,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_negative_mixed_conic import (
    A,B,L,bad_parameter,base_units,finite,infinity,q,sol,support,
)
from verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive import off
from verify_scalar_minus_zero_rank_five_four_zero_opposite import exchange
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank
from verify_scalar_minus_zero_rank_five_three_generic_regular import check_rank

variables = (R,L,q)
field = FractionField(variables)
pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
choices = [
    "123,015","123,015","023,235","023,235",
    "012,012 012,013 012,014 012,024","012,012 012,013 012,014",
    "012,012 012,013 012,014","012,012 012,013 012,014 012,023 012,024",
    "12346,01234 12346,01245 12346,01345",
    "01234,01234 01234,01245 01234,01345 01235,01234 01235,01245 01235,01345",
    "02345,01234","01267,01234",
]
choices_infinity = [
    "123,012 123,013","123,012 123,014","023,012 023,013 023,014","023,012 023,014 023,024",
    "012,012 012,014","012,012 012,024","012,012 012,024","012,012 012,013 012,014",
    "12346,01234 12346,01245","01234,01245","02345,01234","01267,01234",
]


def columns(pair):
    values = {**support,**{key:sp.factor(w.subs(pair,simultaneous=True)) for key,w in sol.items()},**pair}
    coeffs = (R,a,b,c,d,g,i,l,m,p,f,k,o,r,t,u,beta,gamma)
    proto = {key:key for key in coeffs}
    W = native_tensor(off,beta,gamma,R,proto)
    table = sp.Matrix.hstack(*[W[:,4*j+h]+W[:,4*h+j] for j,h in pairs])
    # Twice the symmetric columns have integral coefficients, so the compiled
    # polynomial operations use only exact fraction-field addition and multiplication.
    assert all(sp.Poly(w,*coeffs,domain=sp.ZZ).as_expr()==sp.expand(w) for w in table)
    evaluate = sp.lambdify(coeffs,list(table),modules="math",cse=True)
    entries = [field(w) for w in evaluate(*(field.from_sympy(values.get(key,key)) for key in coeffs))]
    return [entries[j:j+6] for j in range(0,len(entries),6)]


def polynomial(native):
    return sp.Poly.from_dict({powers:sp.Rational(int(value.p),int(value.q))
                              for powers,value in native.to_dict().items()},*variables).as_expr()


def chart(at_infinity):
    one,zero = field.one,field.zero
    rr = field.from_sympy(R)
    C = columns(infinity if at_infinity else finite)
    x,y,P,Q = [[one if j==h else zero for j in range(4)] for h in range(4)]
    z,other = [zero,zero,rr,one],[zero,zero,-rr,one]
    w1 = [field.from_sympy(-(L**2-1)*R*(R-1)/2),zero,field.from_sympy(R*(L*R-1)),field.from_sympy(R-L)]
    w2 = [field.from_sympy(-(L-1)*(R-1)/(2*(R+1))),field.from_sympy(-(L+1)/2),one,zero]
    planes = [(x,y),(P,Q),(y,w1),(z,w2)]
    matrices = []
    for pt,partner in [(x,x),(y,y),(z,other),(other,z)]:
        left = product_rows(C,pt)
        assert all(not dot(partner,col) for col in zip(*left))
        matrices.extend([left,product_rows(C,pt,False)])
    for first,last in planes:
        matrices.append(product_rows(C,first)+product_rows(C,last))
    for src,extra,plane in [(x,y,planes[2]),(y,w1,planes[1]),(z,P,planes[3]),(z,w2,planes[0])]:
        rows = product_rows(C,extra)
        assert rank(product_rows(C,src)+[[dot(pt,col) for col in zip(*rows)] for pt in plane],field)==3
    t0,e = (one,zero) if at_infinity else (field.from_sympy(q),one)
    H = field.from_sympy(A/B)
    blocks = [(rr*t0+e,rr*t0-e,rr*e+H*t0,rr*e-H*t0),
              (rr*e+H*t0,H*(rr*t0+e),rr*e-H*t0,H*(rr*t0-e))]
    for index,(block,ids) in enumerate(zip(blocks,[(8,9,12,13),(2,3,6,7)])):
        vec, = nullspace(matrices[8+index],field)
        actual = [dot(row,vec) for row in C]
        target = [zero]*16
        for j,val in zip(ids,block):
            target[j] = val
        assert actual[ids[0]] and all(w*block[0]==v*actual[ids[0]] for w,v in zip(actual,target))
        det = block[0]*block[3]-block[1]*block[2]
        assert det==2*rr*(e*e-H*t0*t0)*([one,-H][index])
    units = list(base_units)
    if not at_infinity:
        units += [B-A*q**2,*[R*(L-1)*(L*R+1)*q+sig*(L+1)*(L-R) for sig in (-1,1)]]
    allowed = [sp.Poly(f,*variables).monic().as_expr() for f in units]
    for j,(matrix,indices) in enumerate(zip(matrices,choices_infinity if at_infinity else choices)):
        check_rank(matrix,3 if j<8 else 5,indices,allowed,coefficients=field,
                   parts=lambda w:(polynomial(w.n),polynomial(w.d)),variables=variables)


def verify_exchanges():
    # Use the nine original coefficients freely, before imposing the conic.
    vals = {**support,**{key:key for key in (a,b,c,d,g,i,l,m,p)}}
    W = native_tensor(off,vals[beta],vals[gamma],R,vals)
    row = {**support,a:l,b:-m,c:c,d:-d,g:p,i:i,l:a,m:-b,p:g}
    col = {**{key:sp.cancel(sp.sympify(w).subs(R,1/R)) for key,w in support.items()},
           a:g/R,b:b/R,c:-i/R,d:-d/R,g:a/R,i:-c/R,l:p/R,m:m/R,p:l/R}
    for sub,ratio,perm,scale,odd in [(row,R,[1,0,2,3],[-1,-1,-1,1],-1),
                                      (col,1/R,[0,1,3,2],[R,-R,1,1],-R)]:
        target = native_tensor(off,sub[beta],sub[gamma],ratio,sub)
        assert (exchange(W,perm,scale,odd)-target).applyfunc(sp.cancel).is_zero_matrix


def verify_boundary():
    pair = {key:sp.factor(w.subs(q,bad_parameter)) for key,w in finite.items()}
    C = columns(pair)
    relations = [[(j//4,j%4,C[j][h]) for j in range(16) if C[j][h]] for h in range(6)]
    assert hilbert(relations,field,5)[0]==[1,4,10,20,35,63]


if __name__=="__main__":
    verify_exchanges()
    chart(False)
    chart(True)
    verify_boundary()
    print("PASS: two excluded points per nonresonant conic, all regular fibers and all isomorphisms")
