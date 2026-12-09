"""All coordinate-pair projections of the fixed boundary miss their generic points."""
from math import comb,prod

from flint import nmod_mpoly_ctx,nmod_poly

import verify_first_I_unrestricted_beta_fixed_n_finite as previous

Q,n,s,r,k = previous.Q,previous.n,previous.s,previous.r,previous.k
zero,one = previous.zero,previous.one
prime = 1073741789
plane = nmod_mpoly_ctx.get(("n","z"),prime)
row_sets = ((0,1,2,3,4,5),(0,1,2,3,4,6),(0,1,2,3,5,7),
            (0,1,2,3,4,12),(1,2,4,6,8,9))


def primitive_minor(matrix,indices):
    rows = [matrix[j] for j in indices]
    denominator = one
    while len(rows)>1:
        _,i,j = min((len(q),i,j) for i,row in enumerate(rows) for j,q in enumerate(row) if q)
        pivot = rows.pop(i)
        new_rows = []
        for row in rows:
            new_row = []
            for h,q in enumerate(row):
                if h==j:
                    continue
                quotient,remainder = divmod(pivot[j]*q-row[j]*pivot[h],denominator)
                assert not remainder
                new_row.append(quotient)
            new_rows.append(new_row)
        denominator,rows = pivot[j],new_rows
    q = previous.strip(rows[0][0])
    assert q
    return q/q.leading_coefficient()


def initial(q,variable,n_num,n_den,z_num,order,reverse_n=False,reverse_z=False):
    """Coefficients in the two translated local coordinates, with a common denominator."""
    n_deg,z_deg = q.degrees()[0],q.degrees()[variable]
    data = q.to_dict()
    for total in range(order+1):
        pieces = []
        for h in range(total+1):
            j = total-h
            groups = {}
            for t,c in data.items():
                a = n_deg-t[0] if reverse_n else t[0]
                b = z_deg-t[variable] if reverse_z else t[variable]
                if a<h or b<j or (not n_num and a>h) or (not z_num and b>j):
                    continue
                row = groups.setdefault((a-h,b-j),{})
                m = list(t)
                m[0],m[variable] = 0,0
                m = tuple(m)
                row[m] = row.get(m,0)+c*comb(a,h)*comb(b,j)
            value = sum((Q.from_dict(row)*n_num**a*n_den**(n_deg-a)*z_num**b
                         for (a,b),row in groups.items()),zero)
            pieces.append(value)
        if total<order:
            assert not any(pieces)
        else:
            return sum((part*n**h for h,part in enumerate(pieces)),zero)


def common_n_part(forms,variable,value):
    args = list(Q.gens())
    args[variable] = value
    common = previous.content([q.compose(*args) for q in forms])
    return prod((factor**e for factor,e in common.factor()[1] if factor.degrees()[0]>0),start=one)


def check_contacts(forms):
    anchor = forms[:3]
    numerator = r*r+r+1
    m = n*r-numerator
    ell = n*r*(k*k+1)-r*r*k*k+r*r-r*k*k-5*r-k*k+1
    assert common_n_part(anchor,1,one)==(n-3)*m
    assert common_n_part(anchor,1,r)==m*m*ell
    assert common_n_part(anchor,1,r*r)==m*m
    for q in anchor:
        initial(q,1,zero,one,zero,3,reverse_n=True)
        initial(q,1,numerator,r,r,2)
        initial(q,1,numerator,r,r*r,2)
    r_tangents = [initial(q,2,zero,one,zero,d,reverse_n=True) for q,d in zip(anchor,(4,4,3))]
    assert previous.content(r_tangents).degrees()[0]>=1
    k_tangents = [initial(q,3,numerator,r,one,2) for q in anchor]
    assert previous.content(k_tangents).degrees()[0]>=1
    for q in anchor[:2]:
        initial(q,3,numerator,r,zero,2,reverse_z=True)
    assert common_n_part(anchor,3,-one)==m*(n*n*s-2*n*s-s*s-s-1)


def specialize(q,variable):
    values = (None,5,7,17)
    coeffs = {}
    for t,a in q.to_dict().items():
        m = t[0],t[variable]
        v = int(a.p)*pow(int(a.q),-1,prime)
        v *= prod(pow(values[j],t[j],prime) for j in range(1,4) if j!=variable)
        coeffs[m] = (coeffs.get(m,0)+v)%prime
    return plane.from_dict(coeffs)


def resultant(a,b):
    q = a.resultant(b,0)
    return nmod_poly([int(q[(0,i)]) for i in range(q.degrees()[1]+1)],prime)


def sylvester_degree_bound(a,b,variable):
    profiles = []
    for q in (a,b):
        profile = [-1]*(q.degrees()[0]+1)
        for t in q.to_dict():
            profile[t[0]] = max(profile[t[0]],t[variable])
        profiles.append(profile)
    used = {0:0}
    for i,profile in enumerate(profiles):
        for offset in range(len(profiles[1-i])-1):
            extensions = {}
            for mask,value in used.items():
                for j,degree in enumerate(profile):
                    bit = 1<<(offset+j)
                    if degree>=0 and not mask&bit:
                        extensions[mask|bit] = max(extensions.get(mask|bit,-1),value+degree)
            used = extensions
    return max(used.values())


def main():
    matrix = previous.source_matrix()
    forms = [primitive_minor(matrix,indices) for indices in row_sets]
    check_contacts(forms)
    x = nmod_poly([0,1],prime)
    expected = (x**9*(x-1)**2*(x-7)**5*(x-49)**4,
                x**13*(x-5)**5*(x*x-5)**4,(x-1)**5*(x+1)**3)
    for variable,extra,target in ((1,3,117),(2,4,132),(3,1,128)):
        polys = [specialize(q,variable) for q in forms]
        assert all(u.degrees()[0]==q.degrees()[0] for u,q in zip(polys,forms))
        first = resultant(polys[0],polys[1])
        second = resultant(polys[0],polys[2])
        assert first.gcd(second)==expected[variable-1]
        bound = sylvester_degree_bound(forms[0],forms[extra],variable)
        if variable==3:
            assert bound==132 and all(forms[j].degrees()[3]==12 for j in (0,1))
            bound -= 4
        assert resultant(polys[0],polys[extra]).degree()==bound==target
    print("PASS all three generic parent pairs are excluded on L; the fixed-divisor AS incidence has dimension at most one.")


if __name__=="__main__":
    main()
