"""All centrally symmetric four-root spectra, with zero binary alternating terms."""
from collections import Counter
from itertools import combinations,permutations
import sympy as sp

from exact_multivariate_hilbert import FractionField,hilbert
from verify_scalar_minus_zero_simple_no_binary import (
    ARROWS,EDGES,Q,VERTICES,Z,arrow,forest,native_blocks,run_singular,
)

roots=(0,1,Z,1-Z)
discriminant=Z*(Z-1)*(2*Z-1)
exception=((0,2),(0,3),(1,2),(1,3))


def centered_supports(diagonal):
    variables=tuple(arrow(e) for e in ARROWS)
    pairs=[]
    for expr in diagonal:
        terms=[]
        for powers,coefficient in sp.Poly(expr,*variables).terms():
            assert all(factor in (Z,Z-1,2*Z-1) for factor,power in sp.factor_list(coefficient)[1])
            assert sum(powers)==2 and max(powers)==1
            terms.append({edge for edge,active in zip(ARROWS,powers) if active})
        pairs.append(terms)
    permutations_of_pairs=[p for p in permutations(VERTICES) if set(p[:2]) in ({0,1},{2,3})]
    found=set()
    for count in range(2,len(ARROWS)+1):
        for arrows in combinations(ARROWS,count):
            edges=set(arrows)
            if min(len({edge[side] for edge in arrows}) for side in range(2))<2:
                continue
            if any(sum(term<=edges for term in terms)==1 for terms in pairs):
                continue
            found.add(min(tuple(sorted((p[a],p[b]) for a,b in arrows)) for p in permutations_of_pairs))
    return sorted(found,key=lambda graph:(len(graph),graph))


def check_exclusions():
    names,G,O,C=native_blocks(roots)
    fixed={sp.Symbol(n):0 for n in names if n.startswith('u')}
    residual=G.xreplace(fixed)*O.inv().T*C.xreplace(fixed)-O
    equations=[sp.cancel(f).as_numer_denom()[0] for f in residual]
    graphs=centered_supports([equations[7*i] for i in range(6)])
    assert Counter(map(len,graphs))=={2:6,3:19,4:33,5:30,6:19,7:7,8:2}
    immediate=0
    iv=sp.Symbol('iv')
    for graph in graphs:
        tree=forest(graph)
        sub={arrow(edge):int(edge in tree) for edge in ARROWS if edge in tree or edge not in graph}
        remaining=[arrow(edge) for edge in graph if edge not in tree]
        units={Z,Z-1,2*Z-1,*remaining}
        eqs=[]
        for expr in equations:
            value=expr.xreplace(sub)
            if value==0:
                continue
            stripped=sp.prod(fac**power for fac,power in sp.factor_list(value)[1] if fac not in units)
            if stripped==1:
                immediate+=1
                break
            eqs.append(stripped)
        else:
            eqs.append(iv*discriminant*sp.prod(remaining)-1)
            targets=[1] if graph!=exception else [
                Q[0]-Q[1]-Q[2],Z*Q[2]-(Z-1)*Q[1],Q[1]**2-Z**2,Z*arrow((1,3))+Z-1]
            run_singular(remaining+list(Q)+[Z,iv],list(dict.fromkeys(eqs)),targets)
    assert immediate==89


def exceptional_dimensions():
    names,G,O,C=native_blocks(roots)
    field=FractionField([Z])
    for sign in (-1,1):
        fixed={sp.Symbol(n):0 for n in names}
        fixed.update({arrow(edge):1 for edge in exception})
        fixed.update({arrow((1,3)):(1-Z)/Z,Q[0]:sign*(2*Z-1),Q[1]:sign*Z,Q[2]:sign*(Z-1)})
        gram=G.xreplace(fixed)
        assert (gram*O.inv().T*C.xreplace(fixed)-O).applyfunc(sp.cancel).is_zero_matrix

        def sym(a,b,c,d):
            if a==b or c==d:
                return 0
            return gram[EDGES.index(tuple(sorted((a,b)))),EDGES.index(tuple(sorted((c,d))))]

        def word(a,b,c,d):
            odd=sp.LeviCivita(a,b,c,d)*(roots[a]-roots[b]+roots[c]-roots[d])
            return sym(a,b,c,d)+sym(a,d,b,c)-sym(a,c,b,d)+odd

        data=[]
        for c,d in EDGES:
            values=[sp.cancel(word(row//4,row%4,c,d)+word(row//4,row%4,d,c)) for row in range(16)]
            data.append([(row//4,row%4,field.from_sympy(val)) for row,val in enumerate(values) if val])
        assert hilbert(data,field,3)[0]==[1,4,10,22]


if __name__=="__main__":
    check_exclusions()
    exceptional_dimensions()
    print("PASS: all 116 centered supports, two surviving coefficient arrays, degree three at least 22")
