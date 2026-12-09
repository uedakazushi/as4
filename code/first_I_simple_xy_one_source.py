"""Fresh original commutative source at x=y=1;no threeL assumed.

For t!=0, use v_j=t^b_j*z_j and descend each entire source/target
by its actual common t power to tau=t^2. Every coefficient is restored.
"""
import hashlib,itertools,json,math,time
from functools import cache
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive


def source_data(scratch):
    start=time.monotonic()
    family=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json')
    qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json')
    names=tuple('v'+str(j)for j in range(12));ctx=fmpq_mpoly_ctx.get(names+('t',));*V,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
    old=fmpq_mpoly_ctx.get(names+('x','y','t'));images=V+[one,one,t]
    def poly(text):return fmpq_mpoly(text,old).compose(*images)
    C=[[zero for j in range(12)]for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),family['global_kernel_numerator']):
        C[i][j]=sum((poly(c)*v for c,v in zip(row,V)),zero);C[j][i]=-C[i][j]
    @cache
    def pf(ids):
        if not ids:return one
        return sum(((-1)**(j+1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    P=pf(tuple(range(6)))
    Q=[poly(q)for q in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]]
    assert len(Q)==15
    L=[sum((poly(c)*v for c,v in zip(row,V)),zero)for row in family['linear_rows']]
    assert len(L)==3
    weights=[0,1,0,1,1,0,1,0,1,0,0,1]
    mons=[tuple(ix.count(j)for j in range(12))for ix in itertools.combinations_with_replacement(range(12),4)];where={m:j for j,m in enumerate(mons)}
    assert len(mons)==1365
    tc=fmpq_mpoly_ctx.get(names+('tau',));normalizers=[]
    def descend(q):
        if not q:normalizers.append({'zero':True});return {}
        data=[(ex[:12],int(ex[12])+sum(weights[j]*int(ex[j])for j in range(12)),co)for ex,co in q.to_dict().items()]
        assert len({e%2 for m,e,c in data})==1
        low=min(e for m,e,c in data);dd={}
        for m,e,c in data:
            at=m+((e-low)//2,);dd[at]=dd.get(at,0)+c
        back={m+(low+2*ex[-1]-sum(weights[j]*m[j]for j in range(12)),):c for ex,c in dd.items()for m in[ex[:12]]}
        assert all(ex[-1]>=0 for ex in back) and back==q.to_dict()
        den=math.lcm(*(int(c.denominator)for c in dd.values()));content=math.gcd(*(int(c*den)for c in dd.values()));assert content
        out={}
        for ex,c in dd.items():out.setdefault(where[ex[:12]],{})[ex[-1]]=int(c*den)//content
        normalizers.append({'t_power_removed':low,'constant_denominator':den,'constant_integer_content':content})
        return {j:fmpz_poly([row.get(e,0)for e in range(max(row)+1)])for j,row in out.items()}
    sources=[descend(q*V[i]*V[j])for q in Q for i in range(12)for j in range(i,12)]
    for num,ids in enumerate(itertools.combinations(range(12),8)):
        sources.append(descend(pf(ids)))
        if num%100==99:print('SIMPLE_XY_ONE_ORIGINAL_PF',num+1,'seconds',time.monotonic()-start,flush=True)
    targets=[descend(P*l)for l in L]
    assert len(sources)==1665 and all(targets)
    literals=[[[j,list(map(int,p.coeffs()))]for j,p in sorted(row.items())]for row in sources+targets]
    sourcehash=hashlib.sha256(json.dumps(literals,separators=(',',':')).encode()).hexdigest()
    spec={'x':1,'y':1,'cubic':'(h-1)*(h^2+1)','discriminant':-16,
          'tau':'t^2','top_weights':weights,'all1668_column_normalizers':normalizers,
          'all_original_coefficients_restored_exact':True,'fresh_source_sha256':sourcehash,
          'original_source_count':1665,'original_target_count':3,'original_row_count':1365,
          'original_P':str(P),'original_threeL':[str(l)for l in L]}
    (scratch/'source_spec.json').write_text(json.dumps(spec,indent=2)+'\n')
    print('SIMPLE_XY_ONE_FRESH_SOURCES',1665,'terms',sum(len(v)for v in sources),'seconds',time.monotonic()-start,flush=True)
    return sources,targets,spec
