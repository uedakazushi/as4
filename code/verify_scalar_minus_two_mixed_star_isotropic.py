"""Native degree-five quotient over the rational function field of the isotropic star."""
from sympy.polys.domains import QQ

import sympy as sp


parameter = sp.Symbol("t")
field = QQ.frac_field(parameter)


def native_relations():
    v,x,y,z = sp.eye(4).columnspace()
    H = [x,y,z]
    m = sp.Matrix([1,sp.I,0])
    ez = sp.Matrix([0,0,1])
    L = sp.Matrix([[0,0,sp.I],[0,0,-1],[-sp.I,1,0]])
    A = parameter*ez*ez.T-m*m.T/parameter
    assert (A+sp.I*L.T).rank()==1
    D = A-sp.eye(3)+m*m.T
    Q = -v*v.T+x*x.T+y*y.T+z*z.T
    f = [v*h.T+h*v.T for h in H]
    e = [v*h.T-h*v.T for h in H]
    k = [y*z.T-z*y.T,z*x.T-x*z.T,x*y.T-y*x.T]
    def combination(columns,mat,j):
        return sum((mat[i,j]*columns[i] for i in range(3)),sp.zeros(4))
    matrices = [k[j]+m[j]*Q+combination(f,D,j) for j in range(3)]
    matrices += [f[j]-k[j]+combination(e,L,j) for j in range(3)]
    matrices += [combination(f,m,0)+Q]
    matrices += [combination(k,L.T,j)+combination(e,D+sp.eye(3),j) for j in range(3)]
    change = sp.Matrix.hstack(v,x+sp.I*y,sp.I*z,(x-sp.I*y)/2).inv()
    rows = []
    for old in matrices:
        new = (change*old*change.T).applyfunc(sp.factor)
        if any(c.has(sp.I) for c in new):
            new = new/sp.I
        rows.append(sp.Matrix(list(new)))
    all_rows = sp.Matrix.hstack(*rows)
    columns = all_rows.subs(parameter,2).rref()[1]
    assert len(columns)==6 and all_rows.rank()==6
    return [{(i//4,i%4):field.from_sympy(sp.cancel(c)) for i,c in enumerate(rows[j]) if c}
            for j in columns]


def add_to_row(row,key,value):
    result = row.get(key,field.zero)+value
    if result:
        row[key] = result
    elif key in row:
        del row[key]


def quotient(columns,rows):
    pivots = {}
    for row in rows:
        while row:
            col = min(row)
            coefficient = row[col]
            if col not in pivots:
                pivots[col] = {j:c/coefficient for j,c in row.items()}
                break
            for j,c in pivots[col].items():
                add_to_row(row,j,-coefficient*c)
    dim = columns-len(pivots)
    free = dim
    images = [None]*columns
    for j in reversed(range(columns)):
        if j not in pivots:
            free -= 1
            images[j] = {free:field.one}
        else:
            row = {}
            for p,c in pivots[j].items():
                if p!=j:
                    for k,x in images[p].items():
                        add_to_row(row,k,-c*x)
            images[j] = row
    assert free==0
    return dim,images


def main():
    relations = native_relations()
    dimensions = [1,4]
    images = [{j:field.one} for j in range(4)]
    for n in range(2,6):
        rows = []
        for prefix in range(dimensions[n-2]):
            for relation in relations:
                row = {}
                for (i,j),c in relation.items():
                    for k,x in images[4*prefix+i].items():
                        add_to_row(row,4*k+j,c*x)
                rows.append(row)
        dim,images = quotient(4*dimensions[n-1],rows)
        dimensions.append(dim)
    assert dimensions == [1,4,10,20,35,59]
    print("PASS native relative quotient over Q(t), dimensions 1,4,10,20,35,59, five-degree defect 3")


if __name__=="__main__":
    main()
