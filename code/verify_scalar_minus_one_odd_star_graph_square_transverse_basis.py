"""Uniform central-square basis in the transverse square-coupling chart."""
from functools import lru_cache

from sympy.polys.domains import QQ
from sympy.polys.fields import field

from verify_scalar_minus_one_odd_star_graph_square_singular_core import rules as singular_rules

ring, e, K, C = field('e,K,C', QQ)


def accumulate(out, row, scalar):
    for word, value in row.items():
        result = out.get(word, 0) + value*scalar
        if result:
            out[word] = result
        else:
            out.pop(word, None)


def word_order(word):
    return len(word), tuple('tzxy'.index(c) for c in word)


def initial(square):
    return {
        'yz':{'zy':1,'tx':-2,'tz':e,'zt':e}, 'yt':{'ty':-1,'zx':-1,'xz':1},
        'yx':{'xy':1,'tz':-K,'zt':-K}, 'xt':{'tx':1,'tz':-e,'zt':-e},
        'xx':{'zx':e,'xz':-e,'tt':e**2-K}, 'yy':{**square,'zx':-e,'xz':e,'tt':-e**2}}


def reductions(tab, one=ring.one):
    @lru_cache(None)
    def normal(word):
        for left, rhs in tab.items():
            i = word.find(left)
            if i >= 0:
                out = {}
                for term, coeff in rhs.items():
                    accumulate(out, normal(word[:i]+term+word[i+len(left):]), coeff)
                return out
        return {word:one}

    def overlaps():
        for left in tab:
            for right in tab:
                for i in range(1, min(len(left),len(right))):
                    if left[-i:] != right[:i]:
                        continue
                    out = {}
                    for term, value in tab[left].items():
                        accumulate(out, normal(term+right[i:]), value)
                    for term, value in tab[right].items():
                        accumulate(out, normal(left[:-i]+term), -value)
                    yield (left, right, i), out
    return normal, overlaps


def centrality():
    norm, overlaps = reductions(initial({'zz':-1}))
    rows = dict(overlaps())
    comm = []
    for letter in 'xyt':
        row = dict(norm('zz'+letter))
        accumulate(row, norm(letter+'zz'), -1)
        comm.append(row)
    for desc, w, pivot in [(('yx','xt',1),'ttz',2*(e**2-K)),
                           (('xx','xx',1),'xzz',-e**2),
                           (('yx','xx',1),'txz',2*(e**2-K))]:
        row = rows.pop(desc)
        assert row[w] == pivot
        for other in [*rows.values(), *comm]:
            if w in other:
                accumulate(other, row, -other[w]/pivot)
    first = rows['xx','xt',1]
    second = rows['yy','yt',1]
    difference = dict(second)
    accumulate(difference, first, (K+1)/e**2)
    assert difference == {'zzt':-e**2/(e**2-K), 'tzz':e**2/(e**2-K)}
    for row in comm:
        accumulate(row, difference, -row.get('zzt',0)/difference['zzt'])
        assert not row


def complete_rules():
    tab = initial({'':-C})
    tab['zz'] = {'':C}
    for left, desc, pivot in [
        ('ztx', ('yz','zz',1), -2), ('xzx', ('yx','xt',1), -2),
        ('zttt', ('yx','xzx',1), e*(e**2-K)), ('ztzt', ('yz','ztx',1), 2*e**2),
        ('xztt', ('xx','xzx',1), K-e**2)]:
        _, overlaps = reductions(tab)
        row = next(row for key,row in overlaps() if key == desc)
        assert max(row, key=word_order) == left and row.pop(left) == pivot
        tab[left] = {word:-coeff/pivot for word,coeff in row.items()}
    assert set(tab) == set(singular_rules)
    for left, rhs in tab.items():
        assert all(word_order(word) < word_order(left) for word in rhs)
        assert all(tip not in left for tip in tab if tip != left)
    _, overlaps = reductions(tab)
    assert not any(row for _,row in overlaps())
    return tab


if __name__ == '__main__':
    centrality()
    complete_rules()
    print('PASS central square and 12-word basis at every allowed transverse parameter')
