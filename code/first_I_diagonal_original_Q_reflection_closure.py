"""Check actual original Q15 span is closed under diagonal generator J.

This justifies even/odd projection after descent over xi. Positive
coefficient transformations, not a split of an unsupported scalar equation.
Native100/40000bit/100000terms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run():
    st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n s'));n,s=[K(a)for a in K.parameters];z,o=K.zero,K.one;qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');jd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');J=[[K(sp.sympify(c).subs({'x':K.parameters[0],'y':K.parameters[0],'t':K.parameters[1]}))for c in row]for row in jd['reflection_T']];C=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));mons=[tuple(w.count(j)for j in range(12))for w in itertools.combinations_with_replacement(range(12),2)];Q=[];JQ=[]
    for text in qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']]:
        q={};jq={}
        for m,c in fmpq_mpoly(text,C).to_dict().items():
            co=K(str(c))*n**int(m[12]+m[13])*s**int(m[14]);mm=tuple(map(int,m[:12]));q[mm]=q.get(mm,z)+co;a,b=[j for j,e in enumerate(mm)for unused in range(e)]
            for i,j in itertools.product(range(12),repeat=2):
                if J[a][i]and J[b][j]:
                    nn=tuple(int(k==i)+int(k==j)for k in range(12));jq[nn]=jq.get(nn,z)+co*J[a][i]*J[b][j]
        Q.append(q);JQ.append({m:c for m,c in jq.items()if c})
    p=1009
    def sample(c):
        assert not c.imag
        ev=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(3,int(m[1]),p)for m,v in a.to_dict().items())%p
        d=ev(c.den);assert d;return ev(c.real)*pow(d,-1,p)%p
    A=nmod_mat([[sample(q.get(m,z))for q in Q]for m in mons],p);R,rk=A.rref();assert rk==15
    M=nmod_mat([[sample(q.get(m,z))for m in mons]for q in Q],p);RR,rr=M.rref();cols=[next(j for j in range(78)if RR[i,j])for i in range(rr)];assert rr==15;assert nmod_mat([[sample(q.get(m,z))for m in mons]for q in Q+JQ],p).rank()==15;print('FINITE_QJ_RANK15_GUIDE','seconds',time.monotonic()-st,flush=True)
    A=[[Q[j].get(mons[c],z)for j in range(15)]+[JQ[j].get(mons[c],z)for j in range(15)]for c in cols]
    pivots=[]
    for k in range(15):
        j=next(j for j in range(k,15)if A[j][k]);A[k],A[j]=A[j],A[k];a=A[k][k];pivots.append(a);A[k]=[v/a for v in A[k]]
        for j in range(15):
            if j!=k and A[j][k]:
                a=A[j][k];A[j]=[v-a*w for v,w in zip(A[j],A[k])]
    T=[[A[k][15+j]for k in range(15)]for j in range(15)];assert all(sum((T[i][j]*Q[j].get(m,z)for j in range(15)),z)==JQ[i].get(m,z)for i in range(15)for m in mons)
    out={'status':'EXACT_ORIGINAL15_NECESSARY_QUADRICS_J_REFLECTION_POSITIVE_SPAN_CLOSURE','parameters':['n','s'],'selected_original_quadratic_monomial_columns':cols,'original_JQ_to_original_Q_transform':[[encode(c)for c in row]for row in T],'all1170_original_coefficient_identities_exact_zero':True,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};assert time.monotonic()-st<120;signal.alarm(0);(ROOT/'work/first_I_diagonal_original_Q_reflection_closure.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
