"""Actual original tau3 tensor over each reduced coefficient field.

Reconstruct all three L and their canonical kernel directly from the
original family;no completed work directory is needed by the core functions.
"""
import itertools
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive


def kernel():
    family=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qc=fmpq_mpoly_ctx.get(('x','y','t'));base=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('t',));V=base.gens()[:12];t=base.gens()[12];one=base.constant(1);weights=[0,1,0,1,1,0,1,0,1,0,0,1];small=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12)));Ls=[]
    for row in family['linear_rows']:
        poly=sum((fmpq_mpoly(text,qc).compose(one,one,t)*v for text,v in zip(row,V)),base.constant(0));data=[(m[:12],int(m[12])+sum(int(a)*weights[i]for i,a in enumerate(m[:12])),c)for m,c in poly.to_dict().items()];assert len({e%2 for m,e,c in data})==1;low=min(e for m,e,c in data);D={}
        for m,e,c in data:D[m]=D.get(m,0)+c*(3**((e-low)//2))
        Ls.append(small.from_dict(D))
    M=fmpq_mat([[l.to_dict().get(tuple(int(i==j)for i in range(12)),0)for j in range(12)]for l in Ls]);R,rank=M.rref();assert rank==3;piv=[next(j for j in range(12)if R[i,j])for i in range(3)];free=[j for j in range(12)if j not in piv];ctx=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(9)));Z=ctx.gens();images=[ctx.constant(0)]*12
    for j,z in zip(free,Z):images[j]=z
    for i,p in enumerate(piv):images[p]=-sum((R[i,j]*images[j]for j in free),ctx.constant(0))
    assert free==[2,4,5,6,7,8,9,10,11]and all(not l.compose(*images)for l in Ls)
    return ctx,images


def field_tensor(g,ii,maps):
    ctx,images=kernel();Z=fmpq_poly([]);one=fmpq_poly([1]);values=[]
    for image in images:
        out=Z
        for m,c in image.to_dict().items():
            term=fmpq_poly([c])
            for q,e in zip(maps,m):
                if e:term=(term*q**int(e))%g
            out=(out+term)%g
        values.append(out)
    family=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qc=fmpq_mpoly_ctx.get(('x','y','t'));b=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1];C=[[Z for j in range(12)]for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),family['global_kernel_numerator']):
        out=Z
        for k,text in enumerate(row):
            for m,c in fmpq_mpoly(text,qc).to_dict().items():
                e=int(m[2])+b[k]+fw[i]+fw[j];assert e%2==0;out+=c*(3**(e//2))*values[k]
        C[i][j]=out%g;C[j][i]=-C[i][j]
    F=[[Z for j in range(16)]for i in range(12)];specs=[[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,fmpq(3,2)),(13,fmpq(3,2)),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,3),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,3),(10,1),(0,1),(2,fmpq(1,2)),(8,fmpq(1,2)),(6,fmpq(3,2)),(9,fmpq(3,2))]]
    for i,row in enumerate(specs):
        for j,c in row:F[i][j]=fmpq_poly([c])
    gw=[0,1,0,1]
    for i,(a,bb)in enumerate(itertools.combinations(range(4),2),6):F[i][4*a+bb]=(3**((gw[a]+gw[bb]-fw[i])//2))*ii;F[i][4*bb+a]=-F[i][4*a+bb]
    FC=[[sum((F[i][a]*C[i][j]for i in range(12)if F[i][a]),Z)%g for j in range(12)]for a in range(16)];W=[[sum((FC[a][j]*F[j][bb]for j in range(12)if F[j][bb]),Z)%g for bb in range(16)]for a in range(16)]
    R=[[sum((F[i][a]*C[i][j]for i in range(12)if F[i][a]),Z)%g for a in range(16)]for j in range(6)]
    return W,R,values


def components(report):
    theta=fmpq_poly([0,1]);maps0=[fmpq_poly([fmpq(c)for c in row])for row in report['original_nine_coordinate_polynomial_coefficients_in_theta']];out=[]
    for coeff,exponent in report['theta_charpoly_factorization']:
        g=fmpq_poly([fmpq(c)for c in coeff]);g=g/g.leading_coefficient();d=g.degree()
        if d==2:ii=(1+fmpq(3,32)*theta)%g
        else:
            assert d==8
            A=theta**4+fmpq(5120,27)*theta**3-fmpq(596736,11)*theta**2+fmpq(480839680,891)*theta+fmpq(32434307072,8019)
            B=-fmpq(167600,297)*theta**3-fmpq(482771456,8019)*theta**2-fmpq(1089569792,24057)*theta+fmpq(8092684288,72171)
            assert A*A+B*B==g;gg,inv,_=B.xgcd(g);assert gg.degree()==0;ii=(-A*inv/gg[0])%g
        assert not(ii*ii+1)%g;maps=[q%g for q in maps0]
        for sign in[1,-1]:out.append({'g':g,'i':sign*ii,'maps':maps,'multiplicity':exponent})
    return out


if __name__=='__main__':
    import json,time,resource,signal
    from first_I_simple_tau2_actual_cubic_ranks import field_rank
    from first_I_simple_tau2_actual_quartic_border import calculate
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));begin=time.monotonic();report=json.loads((ROOT/'work/first_I_simple_tau3_finite_multiplication/report.json').read_text());records=[]
    for number,component in enumerate(components(report)):
        g=component['g'];ii=component['i'];W,R,values=field_tensor(g,ii,component['maps']);ranks={'relation_rank':field_rank(R,g),'tensor_rank':field_rank(W,g)}
        if g.degree()==2:ranks.update(calculate(g,R))
        item={'field':number,'field_polynomial':list(map(str,g.coeffs())),'i_polynomial':list(map(str,ii.coeffs())),'coordinate_maps':[[str(c)for c in q.coeffs()]for q in component['maps']],'original_top_values':[[str(c)for c in q.coeffs()]for q in values],'actual_tensor':[[[str(c)for c in q.coeffs()]for q in row]for row in W],'actual_relations':[[[str(c)for c in q.coeffs()]for q in row]for row in R],'ranks':ranks};records.append(item);print('TAU3_ACTUAL_FIELD',number,g.degree(),ranks,'seconds',time.monotonic()-begin,flush=True)
    work=ROOT/'work/first_I_simple_tau3_actual_fields';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();(work/'report.json').write_text(json.dumps({'status':'TAU3_ACTUAL_FIELD_RELATIONS_DISCOVERY','records':records,'seconds':time.monotonic()-begin},indent=2)+'\n')
