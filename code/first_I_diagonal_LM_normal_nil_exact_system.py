"""Exact original L/M normal-nil systems after the three declared L rows.

Discovery source, not an adopted exclusion proof. Original coordinates use
100 degree /40000bits /100000terms /1000000products;120s/600s/2GiB.
The threeL equations are imposed conditionally, never asserted necessary.
"""
import functools,itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from first_I_reflected_regular_points import ROOT,archive
from first_I_primitive_tower_rows import encode


def construct(component='L'):
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    K=Field(sp.Symbol('u'));u=K(K.parameters[0]);t=u+1/u
    assert component in ['L','M'];n=t*t-1 if component=='L' else t+1
    zero,one=K.zero,K.one;ii=K('I');D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));pairs=list(itertools.combinations(range(12),2))
    def scalar(s):return sum((K(str(c))*n**int(m[0]+m[1])*t**int(m[2])for m,c in fmpq_mpoly(s,pc).to_dict().items()),zero)
    F=[[zero]*12 for j in range(16)];specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,n),(2,n/2),(8,n/2),(6,t/2),(9,t/2)]]
    for j,row in enumerate(specs):
        for k,c in row:F[k][j]=c
    for j,(a,b)in enumerate(itertools.combinations(range(4),2),6):F[4*a+b][j]=ii;F[4*b+a][j]=-ii
    v=[zero,one,-1/u,zero];fv=[[sum((v[a]*F[4*a+b][j]for a in range(4)),zero)for j in range(12)]for b in range(4)];kernel=[[scalar(s)for s in row]for row in D['global_kernel_numerator']];normal=[]
    for b,c in itertools.combinations([0,2,3],2):
        row=[sum(((fv[b][r]*fv[c][s]-fv[b][s]*fv[c][r])*kernel[k][j]for k,(r,s)in enumerate(pairs)),zero)for j in range(12)]
        normal.append(row)
    lin=[[scalar(s)for s in row]for row in D['linear_rows']];equations=lin+normal;rr=[r[:]for r in equations];piv=[];pivot_scalars=[]
    for col in range(12):
        row=next((i for i in range(len(piv),6)if rr[i][col]),None)
        if row is None:continue
        rr[len(piv)],rr[row]=rr[row],rr[len(piv)];a=rr[len(piv)][col];pivot_scalars.append(a);rr[len(piv)]=[c/a for c in rr[len(piv)]]
        for i in range(6):
            if i!=len(piv)and rr[i][col]:
                a=rr[i][col];rr[i]=[b-a*c for b,c in zip(rr[i],rr[len(piv)])]
        piv.append(col)
        if len(piv)==6:break
    assert piv==list(range(6)),piv;free=list(range(6,12));basis=[[K(int(i==j))for j in free]for i in range(12)]
    for i,j in enumerate(piv):basis[j]=[-rr[i][k]for k in free]
    assert all(not sum((c*basis[j][k]for j,c in enumerate(row)),zero)for row in equations for k in range(6))
    zmons=[tuple(int(i==j)for i in range(6))for j in range(6)];images=[{m:c for m,c in zip(zmons,row)if c}for row in basis];unit={(0,)*6:one}
    def add(a,b,s=one):
        out=dict(a)
        for m,c in b.items():out[m]=out.get(m,zero)+s*c
        return{m:c for m,c in out.items()if c}
    def mul(a,b):
        out={}
        for m,c in a.items():
            for nn,d in b.items():
                mm=tuple(x+y for x,y in zip(m,nn));out[mm]=out.get(mm,zero)+c*d
        assert len(out)<=100000
        return{m:c for m,c in out.items()if c}
    def evalq(s):
        out={}
        for m,c in fmpq_mpoly(s,qc).to_dict().items():
            q={(0,)*6:K(str(c))*n**int(m[12]+m[13])*t**int(m[14])}
            for j,e in enumerate(m[:12]):
                for unused in range(int(e)):q=mul(q,images[j])
            out=add(out,q)
        return out
    Q=[evalq(s)for s in qd['known_six_quadrics']+[x['quadric']for x in qd['records']]+[qd['reflected_quadric']]];C=[[{}for i in range(12)]for j in range(12)]
    for k,(a,b)in enumerate(pairs):
        for c,z in zip(kernel[k],images):C[a][b]=add(C[a][b],z,c)
        C[b][a]=add({},C[a][b],-one)
    @functools.cache
    def pf(ix):
        if not ix:return unit
        out={}
        for j in range(1,len(ix)):out=add(out,mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),K((-1)**(j+1)))
        return out
    P=pf(tuple(range(6)));Pf=[pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2)]
    def encpoly(q):return[[list(m),encode(c)]for m,c in sorted(q.items())]
    report={'status':'EXACT_ORIGINAL_LM_NORMAL_NIL_SYSTEM_CONDITIONAL_ON_THREE_L_ONLY_NO_EXCLUSION_YET','component':component,'n':'(u+1/u)^2-1'if component=='L'else'u+1/u+1','t':'u+1/u','v':['0','1','-1/u','0'],'conditional_threeL_equations':[[encode(c)for c in r]for r in lin],'normal_nil_linear_equations':[[encode(c)for c in r]for r in normal],'positive_phase_kernel_basis':[[encode(c)for c in r]for r in basis],'kernel_pivots':piv,'actual_pivot_scalars':[encode(c)for c in pivot_scalars],'free_original_phase_indices':free,'Q':[encpoly(q)for q in Q],'SchurPf8':[encpoly(q)for q in Pf],'main_P':encpoly(P),'native_max_degrees':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-start}
    assert time.monotonic()-start<120;signal.alarm(0);(ROOT/f'work/first_I_diagonal_{component}_normal_nil_exact_system.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],component,'seconds',time.monotonic()-start,'maxdegree',K.max_degrees,'products',K.multiplications,flush=True)
    return K,u,n,t,basis,Q,Pf,P,report


if __name__=='__main__':construct(sys.argv[1]if len(sys.argv)>1 else'L')
