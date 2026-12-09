"""Exact quintic lower bound on both a=1 and a=-1 curves of RP1."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_semisimple_direct345_secant_axis import relations


def dimensions(rel, field, max_degree):
    """Successively quotient A_(n-1) tensor V by the last-slot insertions A_(n-2) R."""
    terms = [[(i//4,i%4,field.from_sympy(v)) for i,v in enumerate(rel[:,j]) if v]
             for j in range(rel.cols)]
    letters = [DomainMatrix.eye(4,field).extract([j],list(range(4))) for j in range(4)]
    dims = [1,4]
    for degree in range(2,max_degree+1):
        m,h = letters[0].shape
        maps = [matrix.to_dod() for matrix in letters]
        data = {}
        for i in range(m):
            for r,rule in enumerate(terms):
                row = {}
                for j,k,v in rule:
                    for l,w in maps[j].get(i,{}).items():
                        column = 4*l+k
                        row[column] = row.get(column,field.zero)+v*w
                data[6*i+r] = {l:w for l,w in row.items() if w}
        insertions = DomainMatrix.from_dod(data,(6*m,4*h),field)
        echelon,pivots = insertions.rref()
        free = [i for i in range(4*h) if i not in pivots]
        dims.append(len(free))
        if degree < max_degree:
            solved = echelon.extract(list(range(len(pivots))),free).to_dod()
            projection = {i:{j:field.one} for j,i in enumerate(free)}
            projection.update({p:{l:-w for l,w in solved.get(j,{}).items()}
                               for j,p in enumerate(pivots)})
            quotient = DomainMatrix.from_dod(projection,(4*h,len(free)),field)
            letters = [quotient.extract(list(range(j,4*h,4)),list(range(len(free))))
                       for j in range(4)]
    return dims


def verify():
    t = sp.Symbol("t")
    for sign in [1,-1]:
        # t^2=kappa+1.  Both square roots of c are attained as t varies.
        rel = relations(t*t-1,sign,2*t-1/t)
        assert dimensions(rel,sp.QQ.frac_field(t),5) == [1,4,10,20,35,58]
        assert dimensions(relations(-sp.Rational(1,2),sign,0),sp.QQ,4) == [1,4,10,20,36]
    print("PASS both unit curves: generic degree five is 58; at kappa=-1/2 degree four is 36")


if __name__ == "__main__":
    verify()
