"""Fresh original1665 polynomial sources at a finite diagonal coefficient.

No threeL condition is imposed.600s/2GiB,1365x1665 input bound;
12-variable homogeneous degree4/100000terms per original polynomial.
"""
import functools,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import archive


def source(p,n,t):
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');names=tuple('v'+str(j)for j in range(12));old=fmpq_mpoly_ctx.get(names+('x','y','t'));B=nmod_mpoly_ctx.get(names,p);v=B.gens();zero=B.constant(0)
    def evaluate(text):
        out={}
        for mon,c in fmpq_mpoly(text,old).to_dict().items():
            a=int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p;value=a*pow(n,int(mon[12]+mon[13]),p)*pow(t,int(mon[14]),p)%p;at=tuple(map(int,mon[:12]));out[at]=(out.get(at,0)+value)%p
        return B.from_dict(out)
    C=[[zero]*12 for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):
        value=sum((evaluate(text)*x for text,x in zip(row,v)),zero);C[i][j]=value;C[j][i]=-value
    @functools.cache
    def pf(ix):
        if not ix:return B.constant(1)
        value=sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero);assert len(value.to_dict())<=100000;return value
    Q=[evaluate(text)for text in qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']]];raw=[q*v[i]*v[j]for q in Q for i in range(12)for j in range(i,12)]+[pf(ix)for ix in itertools.combinations(range(12),8)];P=pf(tuple(range(6)));L=[sum((evaluate(text)*x for text,x in zip(row,v)),zero)for row in D['linear_rows']];targets=[P*q for q in L];assert len(raw)==1665;mons=[tuple(w.count(j)for j in range(12))for w in itertools.combinations_with_replacement(range(12),4)];packed={sum(a<<(4*j)for j,a in enumerate(m)):m for m in mons};return[poly.to_dict()for poly in raw],[poly.to_dict()for poly in targets],mons,packed


def selected_minor(p,n,t,indexed):
    columns,targets,mons,packed=source(p,n,t);rows=[packed[a]for a in indexed['original_monomial_rows']];keys=indexed['original_source_columns'];assert len(rows)==len(keys)==1132;M=nmod_mat([[int(columns[j].get(m,0))for j in keys]for m in rows],p);return int(M.det()),columns,targets,mons,packed


def conditional_minors(p,n,t,indexed):
    """Fresh polynomial threeL split and actual471/330 selected minors."""
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');names=tuple('v'+str(j)for j in range(12));pc=fmpq_mpoly_ctx.get(names+('x','y','t'));B=nmod_mpoly_ctx.get(tuple('u'+str(j)for j in range(9)),p);u=B.gens();zero=B.constant(0)
    def terms(text):
        for m,c in fmpq_mpoly(text,pc).to_dict().items():yield tuple(map(int,m[:12])),int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p*pow(n,int(m[12]+m[13]),p)*pow(t,int(m[14]),p)%p
    def scalar(text):
        a=list(terms(text));assert all(not any(m)for m,c in a);return sum(c for m,c in a)%p
    L=[[scalar(text)for text in row]for row in D['linear_rows']];G=[[0]*3 for i in range(12)];inv2=pow(2,-1,p);G[0][0]=-inv2%p;G[2][0]=n*inv2%p;G[7][0]=pow(4,-1,p);G[2][1]=3*inv2%p;G[10][2]=1;assert all(sum(L[i][k]*G[k][j]for k in range(12))%p==int(i==j)for i in range(3)for j in range(3));free=[0,1,3,4,5,6,8,9,11];BB=[[(int(i==j)-sum(G[i][k]*L[k][j]for k in range(3)))%p for j in free]for i in range(12)];images=[sum((c*v for c,v in zip(row,u)),zero)for row in BB];assert all(not sum((c*v for c,v in zip(row,images)),zero)for row in L);assert images[0]+2*images[7]==u[0]and all(images[k]==u[j]for j,k in enumerate(free)if j)
    def evaluate(text):
        out=zero
        for m,c in terms(text):
            value=B.constant(c)
            for j,e in enumerate(m):
                if e:value*=images[j]**e
            out+=value
        return out
    C=[[zero]*12 for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):
        value=sum((scalar(text)*v for text,v in zip(row,images)),zero);C[i][j]=value;C[j][i]=-value
    @functools.cache
    def pf(ix):
        if not ix:return B.constant(1)
        return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
    Q=[evaluate(text)for text in qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']]];mons2=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),2)];raw=[q*u[i]*u[j]for q in Q for i in range(9)for j in range(i,9)]+[pf(ix)for ix in itertools.combinations(range(12),8)];data=[a.to_dict()for a in raw];mons=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),4)];rr=indexed['fresh_M4_minor_rows'];cc=indexed['fresh_M4_minor_source_columns'];det=int(nmod_mat([[int(data[j].get(mons[i],0))for j in cc]for i in rr],p).det());bmons=[m for m in mons if not m[8]];pair8=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(8),2)];lookup={m:j for j,m in enumerate(mons2)}
    def mapcolumn(j):return(j//36)*45+lookup[pair8[j%36]]if j<540 else 675+j-540
    bc=list(map(mapcolumn,indexed['fresh_boundary_minor_columns']));bd=int(nmod_mat([[int(data[j].get(m,0))for j in bc]for m in bmons],p).det());return det,bd
