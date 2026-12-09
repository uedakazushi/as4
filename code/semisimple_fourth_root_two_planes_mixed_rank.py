"""Rank-two mixed block: five constant upper blocks and their one-parameter completions."""
from functools import cache
from itertools import combinations,product
import sympy as S

from semisimple_fourth_root_two_planes import EVEN,ODD,K

e1,e2,e3,e4=[S.eye(4)[:,j] for j in range(4)]
SLOTS=((e1+e4,e1-e4,e1+e4,e1-e4),(e1+e4,e2,e1+e4,e2),
       (e1,e2,e1,e2),(e1,e3,e1,e3),(e1,e4,e2,e3))
z=S.Symbol("z")


@cache
def mixed(slot,swap):
    p,q,h,v=SLOTS[slot]
    if swap:
        h,v=v,h
    k=p*q.T+q*p.T
    c=z*p*v.T+S.I/z*q*h.T
    vals={}
    for entries,values in ((K,k),(ODD[:4,4:],c)):
        for i,j in product(range(4),repeat=2):
            ent=entries[i,j]
            var,=ent.free_symbols
            vals[var]=values[i,j]/ent.coeff(var)
    f,m=EVEN.subs(vals),ODD.subs(vals)
    assert m.rank()==2
    return f,m,vals


def pfaffian(matrix):
    if matrix.rows==0:
        return 1
    def delete(j):
        keep=[a for a in range(1,matrix.rows) if a!=j]
        return matrix.extract(keep,keep)
    return sum((-1)**(j+1)*matrix[0,j]*pfaffian(delete(j)) for j in range(1,matrix.rows))


def pure_equations(slot,swap):
    f=mixed(slot,swap)[0]
    return [S.expand(pfaffian(f.extract(rows,rows))*z**3) for rows in combinations(range(8),6)]
