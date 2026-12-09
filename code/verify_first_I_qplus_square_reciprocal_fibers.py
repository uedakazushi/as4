"""Exclude vertical curves above s=r^2 and s=r^(-1) using exact binary resultants."""
import hashlib
import resource
import signal
from math import comb, factorial

from flint import fmpq_mpoly, fmpq_mpoly_ctx, fmpz_poly, nmod_poly

from first_I_reflected_regular_points import ROOT, archive
from verify_first_I_qplus_infinity_parent_dimension_one import CERT

P, KVAL = 65537, 4079


def integer_coefficients(forms, exponent):
    tables = []
    for form, multiplicity in zip(forms,(3,2,3)):
        terms = form.to_dict()
        shift = max(0,-min(exponent*i+j for i,j,h,z in terms))
        columns = [{} for _ in range(2*(1+form.degrees()[2]))]
        for (i,j,h,z),value in terms.items():
            assert value.denominator==1 and z in (0,1)
            degree = exponent*i+j+shift
            col = columns[2*h+z]
            col[degree] = col.get(degree,0)+int(value)
        table = []
        unit = fmpz_poly([-1,1])**multiplicity
        for col in columns:
            polynomial = fmpz_poly([col.get(i,0) for i in range(max(col,default=-1)+1)])
            quotient,remainder = divmod(polynomial,unit)
            assert not remainder and quotient*unit==polynomial
            table.append(quotient)
        tables.append(table)
    return tables


def interpolation_weights(degree):
    weights = []
    for h in range(degree+1):
        a,b = 1,0
        for j in range(degree+1):
            if j!=h:
                a,b = -j*a+b,a-(j+2)*b
        scale = (-1)**(degree-h)*comb(degree,h)
        weights.append((scale*a,scale*b))
    return weights


def evaluate_resultant(tables, rvalue, index, weights):
    def row(table):
        return [(table[i](rvalue),table[i+1](rvalue)) for i in range(0,len(table),2)]
    A,B = row(tables[0]),row(tables[index])
    d,e = len(A)-1,len(B)-1
    first, second = 0,0
    for z,(w0,w1) in enumerate(weights):
        f = fmpz_poly([x+y*z for x,y in A])
        g = fmpz_poly([x+y*z for x,y in B])
        df,dg = f.degree(),g.degree()
        if df<0 or dg<0 or (df<d and dg<e):
            continue
        value = f.resultant(g)
        if df<d:
            value *= (-1)**((d-df)*e)*g[e]**(d-df)
        if dg<e:
            value *= f[d]**(e-dg)
        first += w0*value
        second += w1*value
    scale = factorial(d+e)
    assert not first%scale and not second%scale
    return first//scale,second//scale


def residual(tables,index,raw_degree,zero_order,minus_order):
    a,b = len(tables[0])//2-1,len(tables[index])//2-1
    bound = b*max(f.degree() for f in tables[0])+a*max(f.degree() for f in tables[index])
    degree = raw_degree-zero_order-minus_order
    assert 0<=degree and raw_degree<=bound
    weights = interpolation_weights(a+b)
    values = [[],[]]
    modular = []
    for rv in range(2,bound+3):
        u,v = evaluate_resultant(tables,rv,index,weights)
        gate = rv**zero_order*(rv+1)**minus_order
        assert not u%gate and not v%gate
        u,v = u//gate,v//gate
        assert max(abs(int(z)).bit_length() for z in (u,v))<40000
        values[0].append(u)
        values[1].append(v)
        modular.append((int(u)+KVAL*int(v))%P)
    # A degree <= degree interpolation at these consecutive integers matches
    # the exact resultant after multiplication by gate at more than bound nodes.
    for sequence in values:
        for _ in range(degree+1):
            sequence = [b-a for a,b in zip(sequence,sequence[1:])]
        assert not any(sequence)
    poly = nmod_poly([],P)
    basis = nmod_poly([1],P)
    x = nmod_poly([0,1],P)
    for i in range(degree+1):
        poly += modular[0]*basis
        modular = [(b-a)%P for a,b in zip(modular,modular[1:])]
        basis = basis*(x-i-2)*pow(i+1,-1,P)
    assert poly.degree()==degree
    return poly


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    ctx = fmpq_mpoly_ctx.get(('s','r','t','k'))
    assert hashlib.sha256((ROOT/CERT).read_bytes()).hexdigest()=='4f730ee4db230fd3cf93e436fbc1f6a3302bdbdffe8a8d75af3619f5b91d8073'
    forms = [fmpq_mpoly(q,ctx) for q in archive(CERT)['normalized_top_forms']]
    data = [(2,(210,286),70,6,34766),(-1,(145,194),7,7,32655)]
    for exponent,degrees,zero,minus,expected in data:
        tables = integer_coefficients(forms,exponent)
        U,V = [residual(tables,j,d,zero,minus) for j,d in enumerate(degrees,start=1)]
        assert int(U.resultant(V))==expected
        print(f'PASS s=r^{exponent}: homogeneous directions have no common admissible root, residue {expected}')


if __name__=='__main__':
    main()
