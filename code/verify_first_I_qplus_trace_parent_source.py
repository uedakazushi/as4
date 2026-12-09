"""Certify three characteristic-zero (s,r,H) necessary equations on n=1+s/r+r/s."""
import hashlib
import math
import resource
import signal
import time
from functools import lru_cache

from flint import fmpq, fmpz_mpoly, fmpz_mpoly_ctx
from first_I_reflected_regular_points import archive, ROOT
from verify_first_I_qplus_gdim269_sr_projection import BASE, PINS, SETS, max_assignment

CERT = 'certificates/first_I_qplus_original_trace_parent.json.gz'
EXPONENTS = ((15,33,8,19),(15,32,8,19),(13,30,8,18))
C = fmpz_mpoly_ctx.get(('r','w'))
r,w = C.gens()
ZERO,ONE = C.constant(0),C.constant(1)


def integer_rows(source):
    out = []
    for row in source:
        assert all(e['den']==[[[0,0,0,0,0],'1']] and not e['imag'] for e in row)
        den = math.lcm(*(int(fmpq(z).denominator) for e in row for _,z in e['real']))
        entries = [[(m,int(fmpq(z)*den)) for m,z in e['real']] for e in row]
        degree = max(m[0]+m[3] for e in entries for m,_ in e)
        out.append((degree,entries))
    return out


def slice_rows(S,indices,source):
    N = S*S+S*r+r*r
    L = w-(S-r)*(S-r*r)
    d = S*r
    J = r*N*N+((r+1)*L-(r*r+4*r+1)*d)*N+L*L-3*(r+1)*L*d+3*(r*r+r+1)*d*d
    @lru_cache(None)
    def monomial(degree,i,h,e):
        return N**i*L**e*d**(degree-i-e)*r**h
    result = []
    for index in indices:
        degree,entries = source[index]
        row = []
        for terms in entries:
            ds = [{},{}]
            for (i,j,h,e,k),val in terms:
                key = i,h,e
                ds[k][key] = ds[k].get(key,0)+S**j*val
            row.append(tuple(sum((a*monomial(degree,*m) for m,a in block.items() if a),ZERO)
                             for block in ds))
        result.append(row)
    monomial.cache_clear()
    return result,L*L*J*J*w*w


def determinant(matrix):
    old = {0:(ONE,ZERO)}
    base = sum(len(v) for row in matrix for pair in row for v in pair)
    for row in matrix:
        new = {}
        old_terms = sum(len(a)+len(b) for a,b in old.values())
        new_terms = 0
        # Release a partial minor after all its extensions have been evaluated.
        while old:
            mask,(a,b) = old.popitem()
            for j,(c,d) in enumerate(row):
                if mask&(1<<j):
                    continue
                dest = mask|(1<<j)
                bd = b*d
                p,q = a*c+bd,a*d+b*c-2*bd
                u,v = new.get(dest,(ZERO,ZERO))
                z = (u-p,v-q) if (mask>>j).bit_count()%2 else (u+p,v+q)
                new_terms += len(z[0])+len(z[1])-len(u)-len(v)
                new[dest] = z
            old_terms -= len(a)+len(b)
            assert base+old_terms+new_terms <= 100000
        old = new
    return old[511]


def main():
    start = time.monotonic()
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    packet = archive(CERT)
    assert packet['source']==BASE and packet['sha256']==PINS[BASE]
    assert hashlib.sha256((ROOT/BASE).read_bytes()).hexdigest()==PINS[BASE]
    data = archive(BASE)['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations']
    matrix = integer_rows(data['actual_original_physical_closed_Q'])
    ring = fmpz_mpoly_ctx.get(('s','r','w'))
    for i,(indices,encoded) in enumerate(zip(SETS,packet['primitive_forms'],strict=True)):
        polynomials = [fmpz_mpoly(z,ring) for z in encoded]
        a,b,c,h = EXPONENTS[i]
        weights = [[max(d+en+ew+es for (en,es,er,ew,k),z in e) for e in entries]
                   for d,entries in (matrix[idx] for idx in indices)]
        bound = max_assignment(weights)
        assert bound==(93,93,98)[i]
        assert max(f.degrees()[0] for f in polynomials)+8+a+b+c<=bound
        scale = None
        for S in range(2,bound+3):
            if (S-2)%20==0:
                signal.alarm(120)
            rows,base_gate = slice_rows(S,indices,matrix)
            expected_unit = base_gate*(S**a*(S-1)**b*(S+1)**c)*r**h
            raw = determinant(rows)
            reduced = [C.from_dict({m[1:]:v for m,v in f.subs({'s':S}).to_dict().items()})
                       for f in polynomials]
            bound_forms = [expected_unit*q for q in reduced]
            if scale is None:
                scale,rem = divmod(raw[0].leading_coefficient(),bound_forms[0].leading_coefficient())
                assert not rem and scale
            assert all(z==scale*g for z,g in zip(raw,bound_forms))
            assert max(abs(int(c)).bit_length() for hsum in raw for c in hsum.coeffs())<40000
        print(f'PASS trace parent original determinant {i}: exact K identities at {bound+1} nodes',flush=True)
    signal.alarm(0)
    assert time.monotonic()-start<600


if __name__=='__main__':
    main()
