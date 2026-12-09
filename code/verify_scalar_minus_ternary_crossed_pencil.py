"""Cubic reductions and square-zero obstructions for the crossed pencil."""
from functools import lru_cache
from itertools import product

import sympy as sp
from verify_scalar_minus_ternary_one_square_projection import add, bracket, multiply, scale

a,m,n,b,j,c = sp.symbols('a m n b j c')
h,k,t = sp.symbols('h k t')
x,y,z = ({letter:1} for letter in 'xyz')


def normal_form(table):
    @lru_cache(None)
    def reduce(word):
        for left, right in table.items():
            i = word.find(left)
            if i >= 0:
                return add(*(scale(coeff, reduce(word[:i]+w+word[i+len(left):]))
                             for w,coeff in right.items()))
        return {word:1}

    return lambda row: add(*(scale(coeff,reduce(word)) for word,coeff in row.items()))


def ambiguity(table, left, right):
    assert left[-1] == right[0]
    first = multiply(table[left], {right[-1]:1})
    second = multiply({left[0]:1}, table[right])
    return normal_form(table)(add(first,scale(-1,second)))


def cubic_rows(quadratics, overlaps):
    table = dict(quadratics, yxx={'xxy':1}, zxx={'xxz':1})
    for left,right,pivot in overlaps:
        remainder = ambiguity(table,left,right)
        coeff = sp.sympify(remainder.pop(pivot))
        assert coeff in (-1,1)
        table[pivot] = scale(-1/coeff,remainder)
    normal = normal_form(table)
    comms = [bracket(y,z),bracket(z,x),bracket(x,y)]
    deriv = {u:add(*(scale(v,row) for v,row in zip(vector,comms)))
             for u,vector in zip('xyz',[(a,m,n),(m,b,j),(n,j,c)])}

    def differential(relation):
        row = {}
        for (u,v),coeff in relation.items():
            row = add(row,scale(coeff,multiply(deriv[u],{v:1})),
                      scale(-coeff,multiply({u:1},deriv[v])))
        return normal(row)

    relations = [{'xx':1}]+[add({w:1},scale(-1,rhs)) for w,rhs in quadratics.items()]
    return [differential(rel) for rel in relations]


def check(poly):
    assert sp.cancel(poly) == 0, poly


def quartic_remainders(quadratics, letters):
    """Orient the cubic overlaps, then compare all reductions of quartic words."""
    table = {w:{u:v for u,v in row.items() if v != 0} for w,row in quadratics.items()}

    def order(w):
        return (len(w), -w.count('x'), tuple(c != 'x' for c in w),
                tuple(letters.index(c) for c in w))

    def conflicts():
        normal = normal_form(table)
        for left, lhs in table.items():
            for right, rhs in table.items():
                for size in range(1, min(len(left),len(right))):
                    if left[-size:] != right[:size] or len(left)+len(right)-size > 4:
                        continue
                    first = {w+right[size:]:v for w,v in lhs.items()}
                    second = {left[:-size]+w:-v for w,v in rhs.items()}
                    row = normal(add(first,second))
                    if row:
                        yield row

    for row in list(conflicts()):
        row = normal_form(table)(row)
        if row:
            pivot = max(row,key=order)
            coeff = sp.sympify(row.pop(pivot))
            assert not coeff.free_symbols and coeff != 0
            table[pivot] = scale(-1/coeff,row)
    words = [''.join(w) for w in product('xyz',repeat=4)]
    words = [w for w in words if all(left not in w for left in table)]
    rows = list(conflicts())
    columns = [w for w in words if any(row.get(w,0) for row in rows)]
    return len(words),columns,sp.Matrix([[row.get(w,0) for w in columns] for row in rows])


def crossed_quartics():
    A,B,C,D = sp.symbols('A B C D')

    def reduced(P,Q,A,B,C,D):
        return quartic_remainders(
            {'xx':{},'yz':{'zx':P,'xy':A,'xz':B},'zy':{'yx':Q,'xy':C,'xz':D}},'xzy')

    count,words,M = reduced(1,1,A,B,C,D)
    assert count == 16 and M.rows == 2
    assert M[0,words.index('zxyx')] == 1
    residual = M[1,:]+A*M[0,:]
    for w,value in [('zxyx',0),('yxzx',1-A*D),('zxzx',-B),('yxyx',-A*C),
                    ('xzxy',A**2-A*D)]:
        check(residual[words.index(w)]-value)

    def minor(M,words,cols):
        return sp.factor(M[:3,[words.index(w) for w in cols]].det())

    count,words,M = reduced(0,1,0,B,C,D)
    assert count == 17
    assert minor(M,words,['yxyx','zxzz','xzzx']) in (D**3,-D**3)
    u = minor(M,words,['yxyx','xzxz','zxyx']).subs(D,0)
    assert u in (B**2*C**2,-B**2*C**2)
    count,words,M = reduced(0,1,A,B,C,0)
    assert count == 17
    assert minor(M,words,['zxyy','zzxy','xyxy']) in (A**3*C,-A**3*C)

    from verify_scalar_minus_ternary_nonsquare import degree_dimension
    boundary = [{(0,0):1},{(1,2):1},{(2,1):1,(0,1):-1,(0,2):-1}]
    assert degree_dimension(boundary,4) == 15


def crossed_families():
    matrices = [
        sp.Matrix([[1,-1,-1],[-1,1,1],[-1,1,1]]),
        sp.Matrix([[1,0,0],[0,-1,-1],[0,-1,-1]]),
        sp.Matrix([[2,1,-1-t],[1,0,-1],[-1-t,-1,2*t]])/2,
    ]
    for family, G in zip((1,-1,0),matrices):
        if family:
            R = {'yz':{'zx':1,'xy':family,'xx':h},'zy':{'yx':1,'xz':family,'xx':k}}
            last_pivot = 'zzx'
        else:
            R = {'yz':{'xy':t,'xz':1,'xx':h},'zy':{'yx':1,'xx':k}}
            last_pivot = 'yxz'
        square, first, second = cubic_rows(R,[('yz','zy','yyx'),('zy','yz',last_pivot)])
        values = {m:a*G[0,1],n:a*G[0,2],b:a*G[1,1],j:a*G[1,2],c:a*G[2,2]}
        check(square['xzx']+2*(m-values[m]))
        check(square['xyx']-2*(n-values[n]))
        low = {m:values[m],n:values[n]}
        if family:
            check(first['zxz'].subs(low)-(b-values[b]))
            check(first['yxz'].subs(low)+family*(c-values[c]))
            check(first['xzx'].subs(low).subs(b,values[b])-2*(j-values[j]))
        else:
            check(second['zxz'].subs(low)-b)
            check(second['xyy'].subs(low)-(c-values[c]))
            check(second['xyx'].subs(low)+2*(j-values[j]))
        for row in (square,first,second):
            for coeff in row.values():
                check(coeff.subs(values))
        kernel = (sp.zeros(3,1) if family == 1 else
                  sp.Matrix([0,1,-1]) if family == -1 else sp.Matrix([1,t-1,1])/2)
        assert all(sp.expand(v)==0 for v in G*kernel)
        assert all(sp.expand(v)==0 for v in G.adjugate()+kernel*kernel.T)


if __name__ == '__main__':
    crossed_quartics()
    crossed_families()
    print('PASS crossed-pencil quartic minors, boundary dimension 15, cubic coefficients and adjugate identities, including t=0')
