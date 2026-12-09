"""Exact support, coefficient, twist and automorphism checks for orders five and ten."""
from functools import cache
from itertools import combinations, product

import sympy as S
from flint import fmpz_mat

from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_direct321_rank_one_support import binomial_consistency, cyclic_orbits
from verify_semisimple_direct321_bounded_spectra import koszul_positive, quadratic_characters


WEIGHTS = {5: (4, 1, 2, 3), 10: (3, 7, 9, 1)}
COMMON = (952, 953, 956, 957, 1017, 1020, 1983, 2044, 10175)
DENSE = (2047, 8191, 10239, 16383)
WORDS = "aaad aabb abab abcd abdc acbd accc acdb adbc adcb bbbc bddd ccdd cdcd".split()
u, H, Q, T = S.symbols("u H Q T")
rho = u**4
phi = S.cyclotomic_poly(10, u)


def indices(mask):
    return [i for i in range(14) if mask >> i & 1]


@cache
def source(n):
    weights = WEIGHTS[n]
    orbits = cyclic_orbits((1,)*4, n, weights)
    assert ["".join("abcd"[i] for i in o[2][0][0]) for o in orbits] == WORDS
    pairs = {}
    for i, j in product(range(4), repeat=2):
        pairs.setdefault((weights[i]+weights[j]) % n, []).append((i, j))
    ranks = tuple((ch, 1 if ch else 2) for ch in sorted(pairs))
    candidates = quadratic_characters((1,)*4, n, weights)
    assert tuple(r for r in candidates if koszul_positive((1,)*4, n, weights, r)) == (ranks,)
    return orbits, pairs, ranks


def normalize(orbits, mask):
    chosen = []
    for j in indices(mask):
        if fmpz_mat([orbits[i][0] for i in [*chosen, j]]).rank() > len(chosen):
            chosen.append(j)
    return chosen


def exponential_quotient(absent):
    reach = [[i == j or (i, j) in absent for j in range(4)] for i in range(4)]
    for k, i, j in product(range(4), repeat=3):
        reach[i][j] |= reach[i][k] and reach[k][j]
    return any(sum((i, j) in absent and reach[j][i] for j in range(4)) > 1 for i in range(4))


def representative_supports(n):
    orbits, pairs, ranks = source(n)
    weights = WEIGHTS[n]
    keys = [o[2][0][0] for o in orbits]
    perms = [[weights.index(t*a % n) for a in weights] for t in range(n)
             if sorted(t*a % n for a in weights) == sorted(weights)]
    perm_bits = [[1 << keys.index(min(tuple(p[j] for j in w) for w, _ in o[2]))
                  for o in orbits] for p in perms]
    seen = set()
    eligible = {}
    count = [0, 0]
    for mask in range(1, 2**14):
        if mask in seen:
            continue
        ii = indices(mask)
        images = {sum(bits[i] for i in ii) for bits in perm_bits}
        seen.update(images)
        picked = [orbits[i] for i in ii]
        if not binomial_consistency(picked, weights, n, ranks[1:]):
            continue
        words = {w for o in picked for w, _ in o[2]}
        if len({w[0] for w in words}) != 4:
            continue
        rect = [(a,b) for a in pairs[0] for b in pairs[0] if a+b in words]
        if not any(i != j and p != q for (i,p),(j,q) in combinations(rect,2)):
            continue
        count[0] += 1
        count[1] += len(images)
        absent = set(product(range(4), repeat=2))-{w[:2] for w in words}
        if not exponential_quotient(absent):
            eligible[mask] = len(images)
    assert count == [74,272] and len(eligible) == 44 and sum(eligible.values()) == 152
    return eligible


def dense_coefficients():
    return {0:1, 1:1, 2:u*H, 3:1, 4:-u**3, 5:-u**3, 6:1, 7:rho, 8:rho,
            9:u**2, 10:rho, 11:-rho*Q, 12:u*Q, 13:T/u}


def phase_equations(mask, c, e):
    z, r, s = c[9], c[7], c[8]
    equations = []
    if mask in (952,953,956,957,1017,1020,1021):
        equations.extend([c[4]*r-z,c[5]*s-z])
        if mask in (953,957,1017,1021):
            equations.append(s-rho)
        if mask in (1017,1020,1021):
            equations.append(r-s)
        if mask in (956,957,1020):
            equations.append(r**2+e*u**3)
    elif mask in (1983,10175):
        equations.extend([c[10]-rho,s-rho,z+e*u**2,c[5]-e*u**3,c[4]*r-z])
        if mask == 1983:
            equations.append(c[2]*(r**2+e*u**3)-2*r)
        else:
            equations.extend([c[13]-2*r, r**2-e*u**3,c[2]+e*u**2*r])
    elif mask == 2044:
        equations.extend([s-r,r**2+e*u**3,z-e*u**3*r,c[4]-e*u**3,c[5]-e*u**3])
    else:
        assert mask in DENSE and e == -1
        changes = {H:c[2]/u, Q:c[12]/u, T:u*c[13]}
        for i, val in dense_coefficients().items():
            equations.append(c[i]-S.sympify(val).subs(changes))
        if mask == 16383:
            conditions = [(Q-T)*(Q+T+2),(H+1)*(Q-T),(H+1)*((H-1)*T-2)]
        else:
            q, t = {2047:(0,0),8191:(-2,0),10239:(0,-2)}[mask]
            conditions = [H+1,Q-q,T-t]
        equations.extend([x.subs(changes) for x in conditions])
    return [S.fraction(S.cancel(x))[0] for x in equations if x != 0]


def cmd(p):
    return str(p).replace("**","^").replace(" ","")


def phase_check(n, mask, valid):
    orbits, pairs, ranks = source(n)
    chosen = normalize(orbits,mask)
    free = {i:S.Symbol("v"+str(i)) for i in indices(mask) if i not in chosen}
    c = [free.get(i,S.Integer(i in chosen)) for i in range(14)]
    coeff = {w:c[i]*u**(ph//(n//5)) for i in indices(mask) for w,ph in orbits[i][2]}
    lines = ["ring R=(0,u),("+",".join([*map(str,free.values()),"sat"])+"),dp;",
             "minpoly=u^4-u^3+u^2-u+1;"]
    minors = []
    for ch, rank in ranks:
        ps, qs = pairs[ch], pairs[-ch % n]
        mat = "M"+str(ch)
        lines.append(f"matrix {mat}[{len(ps)}][{len(qs)}];")
        for i,p in enumerate(ps,1):
            for j,q in enumerate(qs,1):
                if p+q in coeff:
                    lines.append(f"{mat}[{i},{j}]="+cmd(coeff[p+q])+";")
        minors.append(f"minor({mat},{rank+1})")
    sat = "sat*"+(cmd(S.prod(free.values())))+"-1"
    lines.append("ideal E="+",".join([*minors,sat])+";ideal G=std(E);")
    if not valid:
        lines.append('if (reduce(1,G)==0){print("AGREE");}')
    else:
        eqs = phase_equations(mask,c,1 if n==5 else -1)
        lines += ["ideal P="+",".join([sat,*map(cmd,eqs)])+";ideal B=std(P);",
                  'if (size(reduce(P,G))==0 && size(reduce(E,B))==0){print("AGREE");}']
        if mask == 10175:
            # (ba,dc) are the descending columns; at least one two-row pivot is a unit locally.
            lines += ["matrix C[4][2];int i;for(i=1;i<=4;i++){C[i,1]=M0[i,2];C[i,2]=M0[i,4];}",
                      "ideal L=P,minor(C,2);",
                      'if (reduce(1,std(L))!=0){print("PIVOT FAILED");}']
    try:
        singular_reduction(lines,"AGREE")
        if mask == 10175:
            singular_reduction(lines+['if (reduce(1,std(L))==0){print("PIVOT");}'],"PIVOT")
    except AssertionError as failure:
        raise AssertionError((n,mask,str(failure))) from failure


def check_degrees(n,mask):
    orbits = source(n)[0]
    chosen = normalize(orbits,mask)
    degrees = [orbits[i][0] for i in indices(mask)]
    columns = S.Matrix([orbits[i][0] for i in chosen]).T
    for deg in degrees:
        solution,_ = columns.gauss_jordan_solve(S.Matrix(deg))
        assert all(c.is_Integer for c in solution) and sum(solution)==1
    snf = fmpz_mat([[a-b for a,b in zip(row,degrees[0])] for row in degrees]).snf()
    diag = [int(snf[i,i]) for i in range(min(snf.nrows(),snf.ncols())) if snf[i,i]]
    assert diag == {1:[],2:[1],3:[1,1],4:[1,1,5]}[len(chosen)]
    if mask not in DENSE and mask != 10175:
        assert mask & 952 == 952 and not mask & (7<<11)


def check_twist():
    orbits,pairs,ranks = source(10)
    w = WEIGHTS[10]
    vals = dense_coefficients()
    co = {word:u**((ph//2-w[word[-1]])%10)*val for i,val in vals.items()
          for word,ph in orbits[i][2]}
    central = [[H,-1,-1,-1],[1,-H,1,1],[1,1,-T,-Q],[1,1,-Q,-T]]
    targets = {2:[1,rho,1],4:[1,rho,rho],6:[1,rho,1],8:[1,1,Q*u]}
    for ch,rank in ranks:
        for i,p in enumerate(pairs[ch]):
            row = [co.get(p+v,0) for v in pairs[-ch%10]]
            expected = central[i] if not ch else targets[ch]
            for j in range(1,len(row)):
                num = S.fraction(S.cancel(row[j]*expected[0]-row[0]*expected[j]))[0]
                assert S.rem(num,phi,u) == 0
        # When Q=0 some rows vanish, but both mixed products always occur.
        assert any(p[0]!=p[1] and all(co.get(p+v,0)!=0 for v in pairs[-ch%10] if v[0]!=v[1])
                   for p in pairs[ch])


def main():
    counts = {952:1,953:4,956:2,957:4,1017:4,1020:4,1021:4,1983:2,2044:4,
              2047:4,8191:2,10175:2,10239:4,16383:1}
    for n in (5,10):
        eligible = representative_supports(n)
        valid = set(COMMON) | ({1021} if n==5 else set(DENSE))
        for mask,count in eligible.items():
            phase_check(n,mask,mask in valid)
            if mask in valid:
                assert mask&952 == 952 and count == counts[mask]
                check_degrees(n,mask)
        assert valid <= eligible.keys()
        print(f"order {n}: all 16383 supports, {len(valid)} coefficient charts verified")
    check_twist()
    print("PASS: orders five and ten, including all dense closed values")


if __name__ == "__main__":
    main()
