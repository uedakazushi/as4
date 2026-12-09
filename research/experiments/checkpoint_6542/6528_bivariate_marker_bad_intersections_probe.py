from pathlib import Path
import json
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat

# Finite diagnostics only, at intersections actually missed by denominator
# frames. A failed target membership at one specialization is not AS existence.
model=json.load(open('work/5936_five_after_quadric_K_model.json'));lm=json.load(open('work/5940_five_all258_three_PL.json'))
ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('k','tau'));V=list(ctx.gens()[:5]);Q=[fmpq_mpoly(s,ctx)for s in model['quadrics']];Phi=[fmpq_mpoly(s,ctx)for s in model['Phi33']];P=fmpq_mpoly(model['P'],ctx)
sources=[q*V[i]*V[j]for q in Q for i in range(5)for j in range(i,5)]+Phi;targets=[P*fmpq_mpoly(s,ctx)for s in lm['target_linears'][:2]]
rows=sorted(set(e[:5]for p in sources+targets for e in p.monoms()));assert len(rows)==70
records=[]
for prime,k in [(1000000007,823961472),(1013,396),(1009,977)]:
    assert(2*k*k+k+2)%prime==0
    pairs=[('f',5*k**3+6*k*k-8*k-7,6*k*k-7*k),('g',4*k**5+4*k**4+7*k**3+6*k*k+4*k-1,k*(k+1)**3),('h',4*k**5-8*k**4+12*k**3-4*k*k+4,3*k**5-10*k**4+15*k**3-10*k*k+4*k)]
    for label,num,den in pairs:
        if den%prime==0:continue
        tau=num*pow(den,-1,prime)%prime
        def vec(p):
            d={}
            for e,c in p.to_dict().items():
                value=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(k,int(e[5]),prime)*pow(tau,int(e[6]),prime)
                d[e[:5]]=(d.get(e[:5],0)+value)%prime
            return[d.get(e,0)for e in rows]
        a=nmod_mat([vec(p)for p in sources],prime);rank=a.rank();aug=nmod_mat([vec(p)for p in sources+targets],prime).rank()
        r={'prime':prime,'k':k,'tau':tau,'intersection':'q_and_'+label,'source_rank':rank,'augmented_rank':aug,'both_targets_in_actual_source_span':rank==aug};records.append(r);print(r,flush=True)
Path('work/6528_bivariate_marker_bad_intersections_probe.json').write_text(json.dumps({'status':'FINITE_BAD_INTERSECTION_DIAGNOSTICS_ONLY','records':records,'scope':'No AS existence, characteristic-zero upper rank or closed-cover claim.'},indent=2)+'\n')
