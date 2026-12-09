"""Complete exactly through degree five over the generic in-plane coefficient field."""
from functools import lru_cache
from itertools import product

import sympy as sp

from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_one_odd_star_graph_rank_two_in_plane import anisotropic


def generic_dimensions():
    c,s,d = sp.symbols('c s d')
    J = c*(1+c*s**2)/d**2
    relations = anisotropic(c,s,d,(1-d)/s,(1-d/c)/s,J,(1-J)/s)
    field = FractionField([c,s,d])
    alphabet = 'ytxz'
    table = {}
    result = []

    def order(word):
        return tuple(alphabet.index(letter) for letter in word)

    def accumulate(row, terms, factor):
        for word, coeff in terms.items():
            value = row.get(word,field.zero)+factor*coeff
            if value:
                row[word] = value
            else:
                row.pop(word,None)

    for degree in range(2,6):
        @lru_cache(None)
        def normal(word):
            for tip, rhs in table.items():
                i = word.find(tip)
                if i>=0:
                    out = {}
                    for term,coeff in rhs.items():
                        accumulate(out,normal(word[:i]+term+word[i+len(tip):]),coeff)
                    return out
            return {word:field.one}

        if degree==2:
            rows = [{w:field.from_sympy(sp.sympify(b)) for w,b in row.items() if b!=0} for row in relations]
        else:
            rows = []
            for left,ls in table.items():
                for right,rs in table.items():
                    i = len(left)+len(right)-degree
                    if i not in range(1,min(len(left),len(right))) or left[-i:]!=right[:i]:
                        continue
                    row = {}
                    for term,coeff in ls.items():
                        accumulate(row,normal(term+right[i:]),coeff)
                    for term,coeff in rs.items():
                        accumulate(row,normal(left[:-i]+term),-coeff)
                    if row:
                        rows.append(row)

        new = {}
        while rows:
            row = rows.pop(min(range(len(rows)),key=lambda j:len(rows[j])))
            if not row:
                continue
            tip = max(row,key=order)
            pivot = row.pop(tip)
            rhs = {w:-b/pivot for w,b in row.items()}
            new[tip] = rhs
            for other in rows:
                if tip in other:
                    accumulate(other,rhs,other.pop(tip))
        assert all(not any(old in w for old in table) for w in new)
        table.update(new)
        dim = sum(all(tip not in ''.join(word) for tip in table) for word in product(alphabet,repeat=degree))
        result.append((len(new),dim))
    return result


if __name__=='__main__':
    assert generic_dimensions()==[(6,10),(4,20),(8,35),(7,57)]
    print('PASS generic ranks via degree-five diamond completion: dimensions 10,20,35,57')
