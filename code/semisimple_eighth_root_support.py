"""Order-eight twisted quartic support and native rank equations over Q(zeta_8)."""
from functools import cache
from itertools import combinations, product

import sympy as S
from flint import fmpz_mat

from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_direct321_rank_one_support import binomial_consistency, supported_orbits
from verify_semisimple_direct321_bounded_spectra import koszul_positive, quadratic_characters
from verify_semisimple_orders_five_ten import exponential_quotient


WEIGHTS = ((0,1,2,5),(0,1,3,4),(0,1,4,7),(0,1,5,6),(1,2,3,6),
           (1,2,4,5),(1,2,6,7),(1,3,5,7),(1,4,5,6))
u = S.Symbol("u")


@cache
def ranks(index):
    w = WEIGHTS[index]
    return tuple(r for r in quadratic_characters((1,)*4,8,w) if koszul_positive((1,)*4,8,w,r))


@cache
def source(index, pos=0):
    w = WEIGHTS[index]
    rank = ranks(index)[pos]
    orbits = supported_orbits((1,)*4,8,w,rank)
    pairs = {h:[p for p in product(range(4),repeat=2) if sum(w[i] for i in p)%8==h] for h,_ in rank}
    return orbits, pairs, rank


def support_masks(index,pos=0):
    orbits,pairs,ranks_here = source(index,pos)
    good = []
    for mask in range(1,1<<len(orbits)):
        picked = [o for j,o in enumerate(orbits) if mask>>j&1]
        words = {word for o in picked for word,_ in o[2]}
        if len({w[0] for w in words}) != 4:
            continue
        if not binomial_consistency(picked,WEIGHTS[index],8,[x for x in ranks_here if x[1]==1]):
            continue
        if exponential_quotient(set(product(range(4),repeat=2))-{w[:2] for w in words}):
            continue
        if any(rank==2 and not any(a[:2]!=b[:2] and a[2:]!=b[2:]
               for a,b in combinations((w for w in words if w[:2] in pairs[h]),2)) for h,rank in ranks_here):
            continue
        good.append(mask)
    return good


def normalized(orbits,mask):
    ii = [i for i in range(len(orbits)) if mask>>i&1]
    basis = []
    for i in ii:
        if fmpz_mat([orbits[j][0] for j in basis+[i]]).rank()>len(basis):
            basis.append(i)
    return ii,basis


def as_singular(f):
    return str(f).replace("**","^").replace(" ","")


def native_ideal(index,pos,mask):
    orbits,pairs,ranks_here = source(index,pos)
    ii,basis = normalized(orbits,mask)
    c = [S.Integer(1) if i in basis else S.Symbol("v"+str(i)) if i in ii else S.Integer(0)
         for i in range(len(orbits))]
    free = [c[i] for i in ii if i not in basis]
    coeff = {word:c[i]*u**(ph//2) for i in ii for word,ph in orbits[i][2]}
    commands = ["ring R=(0,u),("+",".join([*map(str,free),"sat"])+"),dp;","minpoly=u^4+1;"]
    minors = []
    for h,rank in ranks_here:
        ps,qs = pairs[h],pairs[-h%8]
        mat = "M"+str(h)
        commands.append(f"matrix {mat}[{len(ps)}][{len(qs)}];")
        for i,p in enumerate(ps,1):
            for j,q in enumerate(qs,1):
                if p+q in coeff:
                    commands.append(f"{mat}[{i},{j}]="+as_singular(coeff[p+q])+";")
        if min(len(ps),len(qs))>rank:
            minors.append(f"minor({mat},{rank+1})")
    sat = "sat*"+as_singular(S.prod(free))+"-1"
    commands.append("ideal E="+",".join([*minors,sat])+";ideal G=std(E);")
    return commands,sat,c


def check_phase(index,pos,mask,condition):
    commands,sat,c = native_ideal(index,pos,mask)
    if condition is None:
        commands.append('if (reduce(1,G)==0){print("AGREE");}')
    else:
        eqs = condition(c)
        commands.extend(["ideal P="+",".join([sat,*map(as_singular,eqs)])+";ideal B=std(P);",
                         'if (size(reduce(P,G))==0 && size(reduce(E,B))==0){print("AGREE");}'])
    try:
        singular_reduction(commands,"AGREE")
    except AssertionError as failure:
        raise AssertionError((index,pos,mask)) from failure
