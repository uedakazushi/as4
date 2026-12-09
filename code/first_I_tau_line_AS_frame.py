"""A polynomial nine-coordinate frame for the now necessary three linears.

The pivot columns(2,5,10)have constant determinant8/3.No coefficient
parameter is inverted in this kernel frame.Original t powers are restored.
"""
import itertools
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import archive
from first_I_simple_xy_one_source import source_data
FREE=[0,1,3,4,6,7,8,9,11]
WEIGHTS=[0,1,0,1,1,0,1,0,1,0,0,1]


def linear_frame():
    family=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');ctx=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=ctx.gens();one=ctx.constant(1);L=[];Z=fmpq_poly([]);onepoly=fmpq_poly([1])
    for row in family['linear_rows']:
        new=[]
        for j,text in enumerate(row):
            p=fmpq_mpoly(text,ctx).compose(one,one,t)*t**WEIGHTS[j];entry={int(e[2]):c for e,c in p.to_dict().items()};assert all(e%2==0 for e in entry);q=fmpq_poly([entry.get(2*k,0)for k in range(max(entry,default=0)//2+1)]);assert {2*k:c for k,c in enumerate(q.coeffs())if c}==entry;new.append(q)
        L.append(new)
    assert L[0][2]==0 and L[0][5]==-4 and L[0][10]==0 and L[1][2]==fmpq(2,3)and L[1][5]==0 and L[1][10]==0 and L[2][2]==0 and L[2][10]==1
    E=[[Z for j in range(9)]for i in range(12)]
    for j,k in enumerate(FREE):E[k][j]=onepoly
    for j,k in enumerate(FREE):E[2][j]=-fmpq(3,2)*L[1][k];E[5][j]=fmpq(1,4)*L[0][k];E[10][j]=-L[2][k]-L[2][5]*E[5][j]
    assert all(not sum((L[i][k]*E[k][j]for k in range(12)),Z)for i in range(3)for j in range(9))
    assert all(E[k][j]==int(i==j)for i,k in enumerate(FREE)for j in range(9));return L,E


def quadrics(work):
    L,E=linear_frame();sources,targets,spec=source_data(work);raw=[tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];out=[];Z=fmpq_poly([])
    for a in range(15):
        q={}
        for row,poly in sources[78*a].items():
            m=list(raw[row]);m[0]-=2;assert min(m)>=0 and sum(m)==2;pair=[i for i,e in enumerate(m)for j in range(e)];i,j=pair;p=fmpq_poly(list(map(int,poly.coeffs())))
            for r in range(9):
                if not E[i][r]:continue
                for s in range(9):
                    if not E[j][s]:continue
                    mon=tuple(int(k==r)+int(k==s)for k in range(9));q[mon]=q.get(mon,Z)+p*E[i][r]*E[j][s]
        out.append({m:p for m,p in q.items()if p})
    return L,E,out,spec
