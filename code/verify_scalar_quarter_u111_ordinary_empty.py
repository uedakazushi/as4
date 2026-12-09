"""Native global unit certificate for conjugate ordinary U111 ratios on the main chart."""
from flint import fmpq_mpoly_ctx

from scalar_quarter_u111_ordinary_mark import base,pfaffians


def verify():
    ring = fmpq_mpoly_ctx.get(('x','a','h','k','q'))
    x,a,h,k,q = ring.gens()
    z,o = ring.constant(0),ring.constant(1)
    y = -3*h-x*a
    Q = k*k+2*k-1
    B = x*x*a*a+x*a**3+3*x*a*h-x+3*a*a*h+3*a+3*h*h
    def md(f):
        return f%Q
    def red(f):
        f = md(f)
        while f and f.degrees()[2]>=2:
            d = f.degrees()[2]
            lead = ring.from_dict({e[:2]+(0,)+e[3:]:p for e,p in f.to_dict().items() if e[2]==d})
            f -= lead*h**(d-2)*B/3
        return f
    def conjugate(f):
        return md(f.compose(x,a,h,-k-2,q))
    def other_h(f):
        return red(f.compose(x,a,-x*a-a*a-h,k,q))
    def inverse(f):
        con = conjugate(f)
        norm = md(con*f)
        assert norm.is_constant() and norm
        return con/norm
    def normalize(row):
        first = next((f for f in row if f),None)
        return [f/first.leading_coefficient() for f in row] if first else row
    native = [[[f.compose(x,y) for f in col] for col in row] for row in base.matrix()]
    free = (0,1,2,4,6,9)
    fixed = {3:z,5:-a,7:-h,8:a,10:o,11:-o}
    rows = {}
    for mark,other,ratio in ((2,3,k),(3,2,-k-2)):
        frame = [(ratio if i<6 else o)*sum((f.compose(x,y)*v for f,v in zip(col,(o,a,h))),z)
                 for i,col in enumerate(zip(*(base.word(mark,j) for j in (0,1,other))))]
        for row in native:
            r = [md(sum((f*v for f,v in zip(col,frame)),z)) for col in zip(*row)]
            rows[len(rows)] = normalize([r[j] for j in free]+[md(sum((r[j]*v for j,v in fixed.items()),z))])
    pivots = []
    for i,j in ((10,4),(15,3),(0,2),(18,5)):
        pivot = rows.pop(i)
        inverse(pivot[j])
        pivots.append((j,pivot))
        for label,row in rows.items():
            if row[j]:
                rows[label] = normalize([md(pivot[j]*f-row[j]*g) for f,g in zip(row,pivot)])
    assert not any(rows[6][:-1]) and not red(rows[6][6])
    assert inverse(rows[6][6]/B)
    # Use the unimodular pair a^3+1,a^3 in row 2 to solve with q=b0+b1.
    row = rows[2]
    coef = row[0]-row[1]
    assert row[0]==(a**3+1)*coef and row[1]==a**3*coef
    b0 = red(-(row[1]*q+row[6])*inverse(coef))
    vals = {0:b0,1:q-b0,6:o}
    assert all(not red(sum((r[j]*v for j,v in vals.items()),z)) for r in rows.values())
    for j,row in reversed(pivots):
        vals[j] = red(-sum((row[l]*v for l,v in vals.items()),z)*inverse(row[j]))
    phase = fixed|{free[j]:vals[j] for j in range(6)}
    matrix = [[red(sum((f*phase[j] for j,f in enumerate(col)),z)) for col in row] for row in native]
    pf = pfaffians(matrix)
    ss = tuple(range(6))
    P = red(pf(ss))
    adj = red(other_h(P)*conjugate(P)*other_h(conjugate(P)))
    norm = red(adj*P)
    L = []
    for ij in ((6,9),(6,10),(9,10)):
        f = red(pf(ss+ij))
        quotient = red(adj*f)/norm
        assert f==red(P*quotient)
        L.append(quotient/quotient.leading_coefficient())
    D = L[0]-a*a*L[2]
    image = red(q+2*D/3)
    assert image.degrees()[4]<=0
    def sp(f):
        return red(f.compose(x,a,h,k,image))
    E = x*x*a+2*x*a*a+x*h+6*a*h+3
    assert sp(L[2])==red((2*k+1)*a*E)
    assert sp(L[1])==red(((2*k+1)*a**3-2)*E)
    factor = x*x*a**4-7*x*a**5+3*x*a**3*h+7*x*a*a+a**6-15*a**4*h-11*a**3+6*a*h+1
    assert sp(P)==red(-128*(k-3)*E*factor/3)
    print('PASS: the entire U111 main chart with two ordinary marks is empty at every closed coefficient.')


if __name__=='__main__':
    verify()
