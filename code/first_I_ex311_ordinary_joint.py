"""Original joint phases of two finite nonzero, transverse ordinary parents."""
from functools import cache,reduce
from itertools import product
from math import prod
import json

from flint import fmpq_mpoly_ctx,fmpq_mpoly
from verify_first_I_gdim306_positive_moving_parent import DATA,TWELVE,frame,kernel

R=fmpq_mpoly_ctx.get(('x','y','u','A','C','k','a','c','j','d'))
x,y,u,A,C,k,a,c,j,d=R.gens()
O,Z=R.constant(1),R.constant(0)
UNITS=(u,u-1,u+1,A,a,k,j,k-1,k+1,j-1,j+1,d,A-a)
AXES=(0,1,4,7)
PIVOTS=((5,0),(0,1),(12,3),(25,4),(18,5),(13,2),(4,6),(2,11),(1,7),(8,10),(17,9),(6,8))


def strip(row,units=UNITS):
    g=reduce(lambda l,r:l.gcd(r),(v for v in row if v),Z)
    if not g:return row
    factor=O
    for v in units:
        while not g%v:g//=v;factor*=v
    return [v/factor for v in row]


def normalize(poly,units=UNITS):
    f=strip([poly],units)[0]
    return f/f.leading_coefficient() if f else f


def lift(poly):
    return R.from_dict({tuple(m)+(0,)*(10-len(m)):v for m,v in poly.to_dict().items()})


@cache
def original():
    return [[lift(v) for v in row] for row in frame()],[[lift(v) for v in row] for row in kernel()]


def incidence(mark,parent,ratio):
    F,mat=original()
    def word(vector):
        return [sum((x*y*F[4*i+j][k0] for i,x in enumerate(mark) for j,y in enumerate(vector) if x and y),Z) for k0 in range(12)]
    q=word(parent); q=[v*(-ratio if i<6 else 1) for i,v in enumerate(q)]
    l,r=word((1,0,0,0)),word((0,0,1,0))
    rows=[[Z]*12 for _ in range(13)]
    for (i,j),values in zip(TWELVE,mat):
        beta=(l[i]*r[j]-l[j]*r[i])*(int(j<6)-int(i>=6))
        for n,v in enumerate(values):
            rows[i][n]+=q[j]*v;rows[j][n]-=q[i]*v;rows[-1][n]+=beta*v
    return rows


@cache
def joint_phases():
    rows=[r+[Z] for r in incidence((0,u,-1,0),(A,0,C,1),k)+incidence((0,1,-u,0),(a,0,c,1),j)]
    rows[12][-1]=O;rows[25][-1]=d
    left={i:strip(row) for i,row in enumerate(rows)};piv=[]
    for i,col in PIVOTS:
        row=left.pop(i);q=row[col]
        assert normalize(q)==O
        piv.append((col,row))
        for m,v in left.items():
            if v[col]:left[m]=strip([q*y-v[col]*b for y,b in zip(v,row)])
    assert all(not any(row[:12]) for row in left.values())
    vec={12:O}
    for col,row in reversed(piv):
        n=-sum((row[i]*w for i,w in vec.items()),Z);g=n.gcd(row[col]);den=row[col]/g
        vec={i:v*den for i,v in vec.items()};vec[col]=n/g
    theta=strip([vec[i] for i in range(13)])
    assert normalize(theta[-1])==O
    if theta[-1]:
        scalar=theta[-1].leading_coefficient();theta=[v/scalar for v in theta]
    return {i:normalize(row[-1]) for i,row in left.items() if row[-1]},theta


@cache
def quadric(index):
    _,theta=joint_phases()
    data=json.loads(DATA.with_name('scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
    texts=data['known_six_quadrics']+[r['quadric'] for r in data['records']]+[data['reflected_quadric']]
    src=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    q=fmpq_mpoly(texts[index],src);td=q.degrees()[-1];out=Z
    for mon,co in q.to_dict().items():
        v,w=(theta[i] for i,z in enumerate(mon[:12]) for _ in range(z))
        out+=co*x**mon[-3]*y**mon[-2]*(u*u+1)**mon[-1]*u**(td-mon[-1])*v*w
    return normalize(out)


def transform(f,images):
    degrees=f.degrees()
    return normalize(sum((w*prod(n**e*den**(g-e) for (n,den),e,g in zip(images,m,degrees)) for m,w in f.to_dict().items()),Z))


J=((y,O),(x,O),(O,u),(O,A),(u*C,A),(k,O),(O,a),(c,u*a),(j,O),(u*u*a*d,A))
SWAP=((x,O),(y,O),(O,u),(a,O),(c,O),(j,O),(A,O),(C,O),(k,O),(O,d))


def linear(f):
    row=[f.derivative(i) for i in AXES]+[f.subs({i:0 for i in AXES})]
    assert sum((z*R.gens()[i] for z,i in zip(row,AXES)),row[-1])==f
    return row


def determinant(mat):
    if not mat:return O
    return sum(((-1)**i*v*determinant([r[:i]+r[i+1:] for r in mat[1:]]) for i,v in enumerate(mat[0]) if v),Z)
