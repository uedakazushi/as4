"""The two lower-rank parent surfaces on the transverse one-sided B2s chart."""
from scalar_quarter_b2s_ex338_one_sided import (
    A,B,I,O,V,Z,a,affine,at,borders,contains,determinant,e,ev,j,linear_rows,mod,
    parent_points,q,quotient,relation,strip,strip_vector,unit,
)


def plane_points(chart):
    vals=list(V)
    if chart in ('two','two_minus_i'):
        vals[3]=2*O
        vals[7]=-I if chart=='two_minus_i' else j
        vals[6]=(1-I)*(vals[7]+1)/2
    else:
        vals[3]={'zero':q,'zero_plus':2*O,'zero_minus':-2*O}[chart]
        vals[6]=(1-I)*vals[3]/4
        vals[7]=Z
    rows,cols,units={
        'two':((0,1),(0,1),(j,j-1,j+1,j+I)),
        'two_minus_i':((0,1),(1,2),()),
        'zero':((0,2),(0,1),(q,q-2,q+2)),
        'zero_plus':((0,1),(0,1),()),
        'zero_minus':((0,2),(0,3),()),
    }[chart]
    L=[[ev(f,vals) for f in linear_rows()[n]] for n in rows]
    det=determinant([[r[c] for c in cols] for r in L])
    assert unit(det,units)
    directions=[]
    for s in range(4):
        if s in cols:continue
        v=[Z]*4;v[s]=det
        for c in cols:
            v[c]=-determinant([[r[s if col==c else col] for col in cols] for r in L])
        directions.append(strip_vector(v,units))
    dev=[(A*x+B*y)%mod for x,y in zip(*directions)]
    return parent_points(vals,dev),units


def affine_patch(p,F,finite):
    v=B if finite else A
    def change(f):return strip(at(f,0,A*B) if finite else at(f,1,Z),[v])
    raw=[F[n] for n in (12,18,(9,11),(10,11))]+[p]
    return [affine(change(f),(v,a)) for f in raw]


def zero_ratio():
    for kind in ('zero','zero_plus','zero_minus'):
        pts,units=plane_points(kind)
        p,F=borders(pts,units)
        if kind=='zero_minus':assert not p;continue
        assert not at(p,1,Z)
        rows=affine_patch(p,F,True)
        co=relation([rows[n] for n in (0,2,3,4)])
        assert unit(co,units)


def spacing_two():
    pts,units=plane_points('two')
    p,F=borders(pts,units)
    assert not at(at(p,0,Z),1,Z)
    for finite in (True,False):
        rows=affine_patch(p,F,finite)
        coef=relation([rows[n] for n in (0,2,3,4)])
        assert unit(quotient(coef,j+2+I),[])
    value=-2-I
    pts=[at(f,7,value) for f in pts]
    p,F=borders(pts,(),True)
    contains(list(F.values()),p,[])

    pts,units=plane_points('two_minus_i')
    p,F=borders(pts,units)
    contains([F[n] for n in (12,18,(9,11),(10,11))],p,[])


if __name__=='__main__':
    zero_ratio()
    spacing_two()
    print('PASS. Both transverse rank-drop surfaces excluded, including all special directions.')
