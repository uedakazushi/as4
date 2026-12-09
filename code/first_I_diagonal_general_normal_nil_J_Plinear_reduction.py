"""Exact Pf=P*linear consequences in the J-descended full nil source.

ThreeL is absent. Native returned coordinates100degree/40000bits,
100000terms/1000000products,120s/600s/2GiB. No exclusion claim yet.
"""
import functools,itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(component='GEN'):
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n s'));zero,one=K.zero,K.one;r=json.load(open(ROOT/f'work/first_I_diagonal_{component}_normal_nil_J_descended_source.json'))
    def decode(c):
        f=lambda pp:K.context.from_dict({tuple(m):fmpq(a)for m,a in pp});return K(GaussianMultivariateFraction(K.native,f(c['real']),f(c['imag']),f(c['den'])))
    pol=lambda q:{tuple(m):decode(c)for m,c in q};Q=[pol(q)for q in r['Q']];Pf=[pol(q)for q in r['SchurPf8']];P=pol(r['main_P']);assert P;h=max(P);hc=P[h]
    def add(a,b,s=one):
        out=dict(a)
        for m,c in b.items():out[m]=out.get(m,zero)+s*c
        return{m:c for m,c in out.items()if c}
    def shift(q,nn):return{tuple(a+b for a,b in zip(m,nn)):c for m,c in q.items()}
    linear=[];indices=[]
    for i,pf in enumerate(Pf):
        q=dict(pf);quot={};rem={}
        while q:
            m=max(q);c=q[m]
            if all(a<=b for a,b in zip(h,m)):
                nn=tuple(b-a for a,b in zip(h,m));a=c/hc;quot[nn]=quot.get(nn,zero)+a;q=add(q,shift(P,nn),-a)
            else:rem[m]=c;del q[m]
        if not rem and quot:
            assert all(sum(m)==1 for m in quot);check={}
            for m,c in quot.items():check=add(check,shift(P,m),c)
            assert check==pf;linear.append(quot);indices.append(i)
    assert len(linear)>=5;mons1=[tuple(int(i==j)for i in range(9))for j in range(9)];rows=[[q.get(m,zero)for m in mons1]for q in linear];p=1009
    def sample(c):
        assert not c.imag
        ev=lambda a:sum(int(x.numerator)%p*pow(int(x.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(3,int(m[1]),p)for m,x in a.to_dict().items())%p
        den=ev(c.den);assert den;return ev(c.real)*pow(den,-1,p)%p
    normal_free=[j for j in range(12)if j not in r['normal_kernel_pivots']];desired_free=[normal_free.index(j)for j in[3,4,10,11]];pivs=[j for j in range(9)if j not in desired_free];N=nmod_mat([[sample(row[j])for row in rows]for j in pivs],p);RR,rank=N.rref();sel=[next(j for j in range(len(rows))if RR[i,j])for i in range(rank)];assert rank==5;rr=[rows[i][:]for i in sel];pivot_scalars=[]
    for k,col in enumerate(pivs):
        j=next(j for j in range(k,5)if rr[j][col]);rr[k],rr[j]=rr[j],rr[k];a=rr[k][col];pivot_scalars.append(a);rr[k]=[c/a for c in rr[k]]
        for i in range(5):
            if i!=k and rr[i][col]:
                a=rr[i][col];rr[i]=[b-a*c for b,c in zip(rr[i],rr[k])]
    free=[j for j in range(9)if j not in pivs];basis=[[K(int(i==j))for j in free]for i in range(9)]
    for i,j in enumerate(pivs):basis[j]=[-rr[i][k]for k in free]
    assert all(not sum((rows[i][j]*basis[j][k]for j in range(9)),zero)for i in sel for k in range(4));all_linear_zero=all(not sum((row[j]*basis[j][k]for j in range(9)),zero)for row in rows for k in range(4));xm=[tuple(int(i==j)for i in range(4))for j in range(4)];images=[{m:c for m,c in zip(xm,row)if c}for row in basis]
    def mul(a,b):
        out={}
        for m,c in a.items():
            for nn,d in b.items():
                mm=tuple(x+y for x,y in zip(m,nn));out[mm]=out.get(mm,zero)+c*d
        return{m:c for m,c in out.items()if c}
    @functools.cache
    def monomial(m):
        if not any(m):return{(0,)*4:one}
        j=next(j for j,e in enumerate(m)if e);nn=list(m);nn[j]-=1;return mul(images[j],monomial(tuple(nn)))
    def sub(q):
        out={}
        for m,c in q.items():out=add(out,monomial(m),c)
        return out
    QQ=[sub(q)for q in Q];PP=sub(P);SS=[sub(q)for q in Pf];ep=lambda q:[[list(m),encode(c)]for m,c in sorted(q.items())];report={'status':'EXACT_ORIGINAL_THREEL_FREE_NORMAL_NIL_PUNIT_SOURCE_REDUCED_TO_FOUR_PHASE_COORDINATES_BY_POSITIVE_PF_LINEAR_FACTORS','component':component,'threeL_not_assumed':True,'all_Pf_divisible_by_P_indices':indices,'Pf_over_P_linear_forms':[ep(q)for q in linear],'selected_five_Pf_indices':[indices[i]for i in sel],'linear_kernel_pivot_columns':pivs,'linear_kernel_pivot_scalars':[encode(c)for c in pivot_scalars],'linear_kernel_selected_minor_up_to_sign':encode(functools.reduce(lambda a,b:a*b,pivot_scalars,one)),'linear_kernel_free_columns':free,'positive_linear_kernel_basis':[[encode(c)for c in row]for row in basis],'remaining_Pf_linear_factors_also_zero':all_linear_zero,'Q':[ep(q)for q in QQ],'SchurPf8':[ep(q)for q in SS],'main_P':ep(PP),'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-start};assert time.monotonic()-start<120;signal.alarm(0);(ROOT/f'work/first_I_diagonal_{component}_normal_nil_J_four_phase_source.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],component,'seconds',time.monotonic()-start,'native',K.max_degrees,'products',K.multiplications,'factor_indices',indices,'Pterms',len(PP),flush=True);return report


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'GEN')
