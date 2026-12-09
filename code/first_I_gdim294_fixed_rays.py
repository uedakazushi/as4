"""Detect surfaces above the five parent ratios coming from the infinite slope."""
import math

from flint import fmpq_poly, fmpz_mpoly_ctx, nmod_mpoly_ctx

import first_I_gdim289_parent_infinity as geo
import verify_first_I_gdim280_unrestricted_parent as source
import verify_first_I_gdim291_parent_dimension_two as parent

RING = fmpz_mpoly_ctx.get(("d","t","l"))
D,T,L = RING.gens()
W = fmpq_poly([1605,11644,10622,11644,1605])
PRIME = 65519
MOD = nmod_mpoly_ctx.get(("d","t"),PRIME)
MD,MT = MOD.gens()


def plane_equations(rows,n,k):
    matrix = []
    for row in rows:
        terms = [{(c,u+a-c,a):q for (_,u,a,c,_),q in p.subs({"n":n,"k":k}).to_dict().items()}
                 for p in row]
        shift = min(j for entry in terms for i,j,l in entry)
        assert all((j-shift)%2==0 for entry in terms for i,j,l in entry)
        entries = [{(i,(j-shift)//2,l):q for (i,j,l),q in entry.items()} for entry in terms]
        matrix.append(parent.integer_row(RING,entries))
    gates = [T,L,T-1,T+1,L*T-1,L-1]
    for g in gates:
        for row in matrix:
            while any(row) and all(not p%g for p in row):
                row[:] = [p//g for p in row]
        for j in range(9):
            while any(row[j] for row in matrix) and all(not row[j]%g for row in matrix):
                for row in matrix:
                    row[j] //= g
    divisor = ((L*T+D+1)*(D*D+(L*T+1)*(n-1)*D+L*T*(n-1)**2+(L*T-1)**2))**2
    out = []
    for indices in (geo.J,geo.K):
        p,rem = divmod(parent.primitive_determinant(matrix,indices),divisor)
        assert not rem
        for g in gates:
            while not p%g:
                p //= g
        out.append(p)
    return out


def coefficient_field(p):
    result = {}
    for (i,j,l),q in p.to_dict().items():
        block = result.setdefault((i,j),{})
        block[l] = q
    out = {}
    for key,terms in result.items():
        value = fmpq_poly([terms.get(i,0) for i in range(1+max(terms))])%W
        if value:
            out[key] = value
    return out


def eval_jet(p,dx,tx,dd,dt):
    dp = [fmpq_poly([1])]
    tp = dp[:]
    for i in range(max(x for x,y in p)):
        dp.append((dp[-1]*dx)%W)
    for i in range(max(y for x,y in p)):
        tp.append((tp[-1]*tx)%W)
    return sum((c*math.comb(i,dd)*math.comb(j,dt)*dp[i-dd]*tp[j-dt]
                for (i,j),c in p.items() if i>=dd and j>=dt),fmpq_poly())%W


def residue(p,root):
    out = {}
    for m,h in p.items():
        q = h(root)
        out[m] = int(q.numerator)*pow(int(q.denominator),-1,PRIME)%PRIME
    return MOD.from_dict(out)


def check(rows):
    # l=A/u=r/s, t=s, d=uC. The quartic is irreducible and reciprocal.
    assert [(f.degree(),e) for f,e in W.factor()[1]]==[(4,1)]
    ell = fmpq_poly([0,1])
    one = fmpq_poly([1])
    zero = fmpq_poly()
    inverse = -fmpq_poly([11644,10622,11644,1605])/1605
    assert (ell*inverse)%W==one
    lc = 60509
    roots = [lc,pow(lc,-1,PRIME)]
    assert all(int(W(v))%PRIME==0 for v in roots)
    hminus = None
    finite = [[],[]]
    for n,k in ((2,3),(4,5)):
        source_forms = plane_equations(rows,n,k)
        pair = [p.subs({"l":-1}) for p in source_forms]
        assert [p.degrees()[0] for p in pair]==[10,11]
        scalar = pair[0].resultant(pair[1],0)
        assert scalar and scalar.degrees()[1]<=378 and len(scalar)<=379
        assert all(abs(q).bit_length()<=40000 for q in scalar.coeffs())
        hminus = scalar if hminus is None else hminus.gcd(scalar)
        forms = [coefficient_field(p) for p in source_forms]
        for p,orders in zip(forms,([2,1,1,1,0,0,0,0,0,0,0],[3,2,2,1,1,1,0,0,0,0,0,0])):
            assert [min(j for (i,j) in p if i==m) for m in range(len(orders))]==orders
            for dx,tx in ((-inverse,zero),((1-n)*one,inverse)):
                assert all(not eval_jet(p,dx,tx,a,b) for a,b in ((0,0),(1,0),(0,1)))
            rev = {(len(orders)-1-i,j):c for (i,j),c in p.items()}
            assert all(not eval_jet(rev,zero,one,a,b) for a in range(3) for b in range(3-a))
        for i,v in enumerate(roots):
            f,g = [residue(p,v) for p in forms]
            assert (f.degrees()[0],g.degrees()[0])==(10,11)
            out = f.resultant(g,0)
            gate = MT**13*(MT-1)**9*(v*MT-1)**4
            norm,rem = divmod(out,gate)
            assert not rem
            finite[i].append(norm)
    for g in [T,T-1,T+1]:
        while not hminus%g:
            hminus //= g
    assert hminus.is_constant()
    assert finite[0][0].gcd(finite[0][1]).is_constant()
    assert any(p(0,0) for p in finite[1])


if __name__=="__main__":
    check(source.source_matrix())
    print("PASS: no two-dimensional fixed-parent fibre on any of the five infinite-slope ratios")
