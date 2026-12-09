from pathlib import Path
import sys,time,json,gzip
sys.path.insert(0,'code')
from first_I_triple_cubic_finite_open_exclusion import build_triple_tau_original_model
from flint import fmpq,fmpq_mpoly_ctx
st=time.monotonic();m=build_triple_tau_original_model('.');lit=json.load(gzip.open('work/5655_residual_point_witnesses/plus2.json.gz','rt'));L=[[fmpq(c)for c in row]for row in lit['linear_forms']];piv=lit['linear_pivot_columns'];free=lit['linear_free_columns'];ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(len(free))));W=ctx.gens();zero=ctx.constant(0);images=[(-sum((L[piv.index(k)][j]*W[free.index(j)]for j in free),zero)if k in piv else W[free.index(k)])for k in range(12)]
def restrict(q):
    out=zero
    for ex,c in q.to_dict().items():
        term=ctx.constant(c*2**int(ex[12]))
        for i,e in enumerate(ex[:12]):
            if e:term*=images[i]**int(e)
        out+=term
    return out
qs=[restrict(q)for q in m['normalized_Q']];pp=restrict(m['normalized_P']);pf=[restrict(q)for q in m['normalized_sources'][1170:]];seen=set();unique=[]
for q in qs+pf:
    if q:
        q/=q.leading_coefficient();key=str(q)
        if key not in seen:unique.append(q);seen.add(key)
record={'tau':'2','pivots':piv,'free':free,'Q':list(map(str,qs)),'P':str(pp),'unique_generators':list(map(str,unique)),'seconds':time.monotonic()-st};Path('work/5658_triple_tau2_reduced_saturation.json').write_text(json.dumps(record,indent=2)+'\n')
program='ring r=0,(s,'+','.join(ctx.names())+'),dp;\noption(redSB);\nideal I='+',\n'.join(str(q)for q in unique)+',\n1-s*('+str(pp)+');\nint t=timer;\nideal G=slimgb(I);\nprint("SATURATION_GB_DONE");\nprint(timer-t);\nprint(size(G));\nprint(G);\nquit;\n'
Path('work/5658_triple_tau2_reduced_saturation.sing').write_text(program);print('FRESH_TAU2_REDUCED_SATURATION_INPUT','Q15','Pf495','unique',len(unique),'Pterms',len(pp),'seconds',record['seconds'],flush=True)
