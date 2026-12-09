"""The inner and three exceptional outer phase directions for a complete intersection net."""
from collections import Counter
from itertools import combinations,product

from flint import fmpq_mpoly_ctx

C = fmpq_mpoly_ctx.get(("p","q","I"))
p,q,I = C.gens()
MOD = I*I+1
ZERO,ONE = C.constant(0),C.constant(1)
ALPHABET = range(3)


def mul(a,b):
    return (a*b)%MOD


def cyclic_cubic(word):
    if len(set(word))==1:
        return ONE
    if len(set(word))!=3:
        return ZERO
    return p if (word[1]-word[0])%3==1 else q


def necklaces():
    seen = set()
    column = []
    for word in product(ALPHABET,repeat=4):
        orbit = [word[j:]+word[:j] for j in range(4)]
        if len(set(orbit))<4 or word in seen:
            continue
        seen.update(orbit)
        column.append({w:I**j%MOD for j,w in enumerate(orbit)})
    return column


def kernel_words(x,y):
    third = (-x-y)%3
    return {(x,y):ONE,(third,third):-cyclic_cubic((third,x,y))}


def pairing(left,table,right):
    return sum((mul(mul(a,b),table.get(u+v,ZERO))
                for u,a in left.items() for v,b in right.items()),ZERO)


def check():
    tables = necklaces()
    assert Counter(sum(next(iter(g)))%3 for g in tables)=={0:6,1:6,2:6}
    columns = [g for g in tables if sum(next(iter(g)))%3==0]
    assert [min(g) for g in columns]==[(0,0,1,2),(0,0,2,1),(0,1,0,2),
                                         (0,1,1,1),(0,2,2,2),(1,1,2,2)]
    null = [kernel_words(a,b) for a,b in product(ALPHABET,repeat=2) if a!=b]
    for z in null:
        assert all(not sum((v*cyclic_cubic((i,)+w) for w,v in z.items()),ZERO)
                   for i in ALPHABET)
    groups = [(a,b) for a,b in combinations(null,2) if (sum(next(iter(a)))+sum(next(iter(b))))%3==0]
    matrix = [[pairing(a,g,b) for g in columns] for a,b in groups]
    assert matrix==[[0,0,1,-q,p,-p*q],[I,0,0,-p,-I*p,-p*p],
                    [0,I,0,-I*q,-q,q*q],[0,0,I,I*p,-I*q,-p*q],
                    [q,-p,0,0,0,I]]
    residual = []
    for row in matrix[3:]:
        row = list(row)
        for j,i,inv in ((0,1,-I),(1,2,-I),(2,0,ONE)):
            factor = mul(row[j],inv)
            row = [a-mul(factor,b) for a,b in zip(row,matrix[i])]
        assert row[:3]==[0,0,0]
        residual.append(row[3:])
    s = p+q
    r = p*q
    F = r*(p*p+q*q)-s
    assert residual==[[I*s,-I*s,(I-1)*r],[-(1+I)*r,(1+I)*r,I*(1-r*s)]]
    minors = [mul(residual[0][i],residual[1][j])-mul(residual[0][j],residual[1][i])
              for i,j in combinations(range(3),2)]
    assert minors==[0,F,-F]
    # At p=q=0 the last entry is I, so the rank never drops to zero.
    assert residual[1][2].compose(ZERO,ZERO,I)==I
    assert F.compose(p,p,I)==2*p*(p**3-1) and F.compose(p,-p,I)==-2*p**4
    assert F.compose(p,ZERO,I)==-p and F.compose(ZERO,q,I)==-q

    def vector(z3,z4,z5):
        z = [ZERO,ZERO,ZERO,z3,z4,z5]
        for i,j,factor in ((0,2,-ONE),(1,0,I),(2,1,I)):
            z[j] = mul(factor,sum((mul(a,b) for a,b in zip(matrix[i][3:],z[3:])),ZERO))
        return z

    inner = vector(ONE,ONE,ZERO)
    outer = vector(-(1+I)*r,ZERO,s)
    for z,is_inner in ((inner,True),(outer,False)):
        a = [sum((mul(k,v) for k,v in zip(z,row)),ZERO) for row in matrix]
        assert (not any(a)) if is_inner else all(not x%F for x in a)
    for z,entry in zip(inner,columns):
        word = min(entry)
        shear = sum((mul(((-I)**j)%MOD,cyclic_cubic(word[j+1:]+word[:j]))
                     for j in range(4) if word[j]==0),ZERO)
        assert z==shear
    assert outer[-1]==s
    print("PASS. The zero-top CI case has only inner phases off pq(p²+q²)=p+q, and three additional directions on the regular curve.")


if __name__=="__main__":
    check()
