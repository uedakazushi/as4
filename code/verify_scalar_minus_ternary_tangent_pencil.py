"""Exact overlap and derivation coefficients for all tangent-pencil branches."""
import sympy as sp

from verify_scalar_minus_ternary_crossed_pencil import (
    a, m, n, b, j, c, h, k, t, ambiguity, cubic_rows, check, quartic_remainders,
)


def verify():
    alpha = sp.symbols('alpha', nonzero=True)
    A,B,D,q,d = sp.symbols('A B D q d')
    narrow = {'yy':{'xy':t,'xx':h},
              'zy':{'yz':alpha,'xy':A,'xz':B,'zx':D,'xx':k}}
    triples = [ambiguity(narrow,l,'yy') for l in ('yy','zy')]
    parts = [{w:sp.factor(v) for w,v in row.items() if w.count('x') == 1} for row in triples]
    expected = [{'yxy':-t}, {'xyz':alpha*(B+alpha*t),'yxy':alpha*A,
                              'yxz':alpha*B,'yzx':alpha*D,'zxy':D-t}]
    for row, target in zip(parts,expected):
        assert row.keys() == target.keys()
        for word,v in row.items():
            check(v-target[word])
    C = sp.symbols('C')
    quartic = {'xx':{}, 'yy':{'zx':1,'yx':q,'xz':C,'xy':d},
               'zy':{'yz':alpha,'xz':A,'xy':B}}
    count,words,M = quartic_remainders(quartic,'xyz')
    pivot = words.index('zxyx')
    assert count == 16 and M[2,pivot] == 1
    row = M[3,:]-M[3,pivot]*M[2,:]
    conditions = {}
    for word, variable, value, factor in [
            ('zxzx',C,alpha**2,-1),('yxzx',A,alpha*(d-q),alpha),
            ('yxyx',B,d*(d-q)/alpha,alpha)]:
        check(row[words.index(word)].subs(conditions)-factor*(variable-value))
        conditions[variable] = value
    check(row[words.index('xzxy')].subs(conditions)-
          alpha**2*(alpha+1)*((2-alpha)*d-(alpha**2-alpha+1)*q))
    transverse = {'zy':{'yz':alpha,'xz':alpha*(d-q),'xy':d*(d-q)/alpha,'xx':h},
                  'yy':{'zx':1,'yx':q,'xz':alpha**2,'xy':d,'xx':k}}
    square, first, second = cubic_rows(transverse,[('yy','yy','yzx'),('zy','yy','zzx')])
    check(square['zxy']+a*(alpha-1))
    check(square['xzx'].subs(a,0)+2*m)
    check(square['xyx'].subs(a,0)-2*n)
    special = {alpha:1,d:q}
    check(square['xzx'].subs(special)+2*m)
    check(square['xyx'].subs(special)-2*n)
    special.update({m:0,n:0})
    for word,coeff in [('yxz',2*b),('yxy',-2*j),('xyx',-2*c)]:
        check(second[word].subs(special)-coeff)
    special.update({b:0,j:0,c:0})
    for row in (square,first,second):
        for v in row.values():
            check(v.subs(special))


if __name__ == '__main__':
    verify()
    print('PASS tangent quartic conditions, overlaps, general transverse pivot, and specialized cubic equations')
