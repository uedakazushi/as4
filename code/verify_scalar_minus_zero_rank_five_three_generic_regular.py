"""Localized rank certificates for every admissible nonexceptional three-entry conic."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_three_generic_growth import (
    H,U,columns,dot,field,h,nullspace,one,other,p,parameter,product_rows,
    q,r,rank,ratio,sheet,v,x,y,z,zero,
)


def polynomial(native):
    return sum((sp.Rational(int(c.numerator),int(c.denominator))*r**i*h**j*v**k
                for (i,j,k),c in native.to_dict().items()),sp.S.Zero)


def determinant(matrix,coefficients=field):
    rows = [row[:] for row in matrix]
    result = coefficients.one
    for i in range(len(rows)):
        pivot = next((j for j in range(i,len(rows)) if rows[j][i]),None)
        if pivot is None:
            return coefficients.zero
        if pivot!=i:
            rows[pivot],rows[i] = rows[i],rows[pivot]
            result = -result
        leading = rows[i][i]
        result = result*leading
        for j in range(i+1,len(rows)):
            if rows[j][i]:
                scale = rows[j][i]/leading
                for k in range(i+1,len(rows)):
                    rows[j][k] = rows[j][k]-scale*rows[i][k]
    return result


def units(at_infinity):
    base = r*(h*h-1)
    factors = [r,h,r-1,r+1,h-1,h+1,r*r+1,base-2*h,base+2*h]
    if at_infinity:
        factors += [r*(h*h-h+1)+h,r*(h*h+h+1)-h]
    else:
        factors += [
            v,base*(v*v+1)-4*h*v,r*base*v-h*(r+1)**2,
            (r*(h**3+1)+h*(h+1))*v-h*(r+1)*(h-1),
            (r*(h**3-1)-h*(h-1))*v-h*(r+1)*(h+1),
        ]
    return [sp.Poly(f,r,h,v).monic().as_expr() for f in factors]


def strip_units(value,allowed,variables=(r,h,v),domain=sp.QQ):
    return sp.prod([f**k for f,k in sp.factor_list(value,*variables,domain=domain)[1]
                    if sp.Poly(f,*variables,domain=domain).monic().as_expr() not in allowed],start=sp.S.One)


def localized_generators(generators,allowed,variables,domain):
    # Each replacement preserves the ideal on the stated localization.
    for _ in range(16):
        gb = sp.groebner(generators,*variables,domain=domain,order="grevlex")
        original = [f.as_expr() for f in gb.polys]
        reduced = [strip_units(f,allowed,variables,domain) for f in original]
        if any(not f.free_symbols for f in reduced):
            return []
        if all(sp.Poly(a,*variables,domain=domain).monic()==sp.Poly(b,*variables,domain=domain).monic()
               for a,b in zip(original,reduced)):
            return reduced
        generators = reduced
    raise AssertionError("localized generators did not stabilize")


def rational_parts(value):
    return polynomial(value.n),polynomial(value.d)


def check_rank(matrix,size,indices,allowed,*,coefficients=field,parts=rational_parts,
               variables=(r,h,v),domain=sp.QQ):
    assert rank(matrix,coefficients)==size
    generators = []
    for text in indices.split():
        rows,cols = ([int(c) for c in part] for part in text.split(","))
        assert len(rows)==len(cols)==size
        value = determinant([[matrix[i][j] for j in cols] for i in rows],coefficients)
        assert value
        # The chart is regular. Verify the reduced denominator before using its numerator.
        numerator,denominator = parts(value)
        assert strip_units(denominator,allowed,variables,domain)==1
        new = strip_units(numerator,allowed,variables,domain)
        if generators:
            gb = sp.groebner(generators,*variables,domain=domain,order="grevlex")
            new = gb.reduce(new)[1]
            if new==0:
                continue
        generators = localized_generators(generators+[new],allowed,variables,domain)
        if not generators:
            return
    gb = sp.groebner(generators,*variables,domain=domain,order="grevlex")
    remainder = sp.S.One
    for factor in allowed:
        remainder = gb.reduce(remainder*gb.reduce(factor)[1])[1]
        if remainder==0:
            return
    raise AssertionError("the selected minors do not generate the localized unit ideal")


def graph(C):
    w1 = [-(ratio-1)*(ratio*ratio-1+2*U)/(2*U*(U-1)),zero,H/(2*(U-1)),one]
    w2 = [(ratio-1)*(ratio-sheet)*(ratio-sheet)/(ratio*(sheet*sheet-1)),
          (ratio-1)*H*sheet*sheet/(ratio*(sheet*sheet-1)),zero,ratio-sheet]
    planes = [(x,y),(p,q),(y,w1),(z,w2)]
    points = [x,y,z,other]
    matrices = []
    for a,b in zip(points,[x,y,other,z]):
        left = product_rows(C,a)
        assert all(not dot(b,col) for col in zip(*left))
        matrices.extend([left,product_rows(C,a,False)])
    for a,b in planes:
        matrices.append(product_rows(C,a)+product_rows(C,b))
    for source,target,space in [(x,y,planes[2]),(y,w1,planes[1]),
                                (z,q,planes[3]),(z,w2,planes[0])]:
        extra = [[dot(row,col) for col in zip(*product_rows(C,target))] for row in space]
        assert rank(product_rows(C,source)+extra)==3
    return matrices


def pure_tensors(C,matrices,allowed):
    for matrix,support in zip(matrices[8:10],[(8,9,12,13),(2,3,6,7)]):
        vector, = nullspace(matrix)
        tensor = [dot(row,vector) for row in C]
        assert all(not t for i,t in enumerate(tensor) if i not in support)
        denom = field.onepoly
        for t in tensor:
            denom = denom*(t.d//denom.gcd(t.d))
        entries = [tensor[i].n*(denom//tensor[i].d) for i in support]
        common = entries[0]
        for f in entries[1:]:
            common = common.gcd(f)
        a,b,c,e = [f//common for f in entries]
        det = polynomial(a*e-b*c)
        assert det!=0 and strip_units(det,allowed)==1


def verify(at_infinity):
    C = columns(None if at_infinity else parameter)
    assert rank(C)==6
    matrices = graph(C)
    allowed = units(at_infinity)
    pure_tensors(C,matrices,allowed)
    indices = INFINITY if at_infinity else FINITE
    for j,(matrix,witness) in enumerate(zip(matrices,indices.splitlines(),strict=True)):
        check_rank(matrix,3 if j<8 else 5,witness,allowed)


FINITE = """123,015
123,015
023,012 023,013 023,014 023,015 023,023 023,024 023,025 023,034 023,035 023,045 023,123
023,012 023,013 023,014 023,015 023,023 023,024 023,025 023,034 023,035 023,045 023,123
012,012 012,013 012,014 012,015 012,024 013,012 013,013 013,015
012,012 012,013 012,014 012,015 013,012 013,013 013,015
012,012 012,013 012,014 012,015 013,012 013,013 013,015
012,012 012,013 012,014 012,015 012,024 013,012 013,013 013,015
12346,01234 12346,01245
01234,01234 01234,01245 01235,01234 01235,01245 01235,01345 01245,01234 01245,01245 01245,01345 01345,01234 01345,01245 01345,01345 01347,01234 01457,01234
02345,01235
01367,01235"""

INFINITY = """123,012 123,013 123,014
123,012 123,013 123,014
023,012 023,013 023,014 023,024 023,045
023,012 023,013 023,014 023,024 023,045
012,012 012,013 012,014 013,012
012,012 012,013 012,014 013,012
012,012 012,013 012,014 013,012
012,012 012,013 012,014 013,012
12346,01245
01234,01234 01234,01245 01235,01234 01235,01245 01245,01234 01245,01245 01345,01234 01345,01245
02345,01235
01367,01235"""


if __name__=="__main__":
    verify(False)
    verify(True)
    print("PASS: four-plane filtration covers every point off the four forbidden sections")
