"""Two perfect pencils and four exact plane colons on every squarefree positive B2s fibre."""
from itertools import combinations

from scalar_quarter_b2s_ex335_positive_graph import positive_graph, bulk_coordinates, bulk_value


def gaussian_conjugate(p):
    R=p.context()
    h,b,e,t,y,i=R.gens()
    return p.compose(h,b,e,t,y,-i)


def exact_division(p,f,mod):
    fc=gaussian_conjugate(f)
    num=(p*fc)%mod
    den=(f*fc)%mod
    return None if num%den else num/den


def supported_on_gates(p,gates,mod):
    """Check each Gaussian prime divisor using the irreducibles of the rational norm."""
    assert p
    norm=(p*gaussian_conjugate(p))%mod
    for f,_ in norm.factor()[1]:
        acc=p.context().constant(1)
        for g in gates:
            acc=(acc*(g%f))%mod%f
        if p%f:
            acc=(acc*(gaussian_conjugate(p)%f))%mod%f
        assert not acc


def check_side(words,mark,partner,other,other_partner,gates):
    letters='uvst'
    R=words['usut'].context()
    *_,i=R.gens()
    mod=i*i+1
    def inner(a,b):
        return sum((x*y for x,y in zip(a,b)),R.constant(0))%mod
    def det(a,b,c,d):
        return (a*d-b*c)%mod
    H=[[words[mark+b+a+partner] for b in letters] for a in letters]
    p,m,n=map(letters.index,(partner,other,other_partner))
    def cofactor(matrix):
        out=[R.constant(0)]*4
        for a,b,c in ((p,m,n),(m,n,p),(n,p,m)):
            out[a]=det(matrix[b][m],matrix[c][m],matrix[b][n],matrix[c][n])
        return out
    left=cofactor(H)
    right=cofactor(list(zip(*H)))
    assert all(not inner(col,left) for col in zip(*H))
    assert all(not inner(row,right) for row in H)
    assert left[letters.index(mark)]==0 and right[letters.index(mark)]==0
    supported_on_gates(left[p],gates,mod)
    supported_on_gates(right[p],gates,mod)
    colon=[[inner([words[mark+b+a+v] for v in letters],left) for b in letters] for a in letters]
    form=[[inner([words[mark+v+a+b] for v in letters],right) for b in letters] for a in letters]
    assert not any(colon[j][k] for j in (m,n) for k in range(4))
    assert not any(form[j][k] for j in (m,n) for k in range(4))
    assert not any(row[k] for row in form for k in map(letters.index,(mark,partner)))
    for matrix in (colon,form):
        minors=[det(matrix[a][b],matrix[a][c],matrix[d][b],matrix[d][c])
                for a,d in combinations(range(4),2) for b,c in combinations(range(4),2)]
        nonzero=[q for q in minors if q]
        assert len(nonzero)==1
        supported_on_gates(nonzero[0],gates,mod)


def check():
    R,raw,_,_=positive_graph()
    h,b,e,t,y,i=R.gens()
    mod=i*i+1
    delta,bnum,dnum,_,psi=bulk_coordinates(R)
    # A single denominator is used for every word before computing contractions.
    bdegree=max(q.degrees()[1] for q in raw.values())
    ydegree=max(q.degrees()[4] for q in raw.values())
    words={w:bulk_value(q,bdegree,ydegree) for w,q in raw.items()}
    while True:
        smaller={w:exact_division(q,delta,mod) for w,q in words.items()}
        if any(q is None for q in smaller.values()):
            break
        words=smaller
    gates=[delta,dnum,psi,t,4*bnum-3*h*h*delta]
    check_side(words,'u','v','s','t',gates)
    check_side(words,'s','t','u','v',gates)
    return True


if __name__=='__main__':
    check()
    print('PASS. Both perfect cross pairings and all four plane colons hold on the full squarefree B2s positive family.')
