from pathlib import Path
import gzip,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();p=1009;sample=8
D=json.loads(gzip.decompress(Path('work/3867_generic_axis_M4_data.json.gz').read_bytes()));keys=D['all_monomial_keys'];pos={k:i for i,k in enumerate(keys)};ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('q',));rows=[]
for s in D['source_polynomials']:
 row=[0]*495
 for m,c in fmpq_mpoly(s,ctx).to_dict().items():
  k=sum(int(m[j])<<(4*j)for j in range(12));z=int(c.numerator)*pow(int(c.denominator),-1,p)*pow(sample,int(m[12]),p);row[pos[k]]=(row[pos[k]]+z)%p
 rows.append(row)
M=nmod_mat(rows,p);rr,rank=M.rref();assert rank==471
cols=[next(j for j in range(495)if rr[i,j])for i in range(rank)]
N=nmod_mat([[rows[i][j]for i in range(1170)]for j in cols],p);rt,rk=N.rref();assert rk==471
sources=[next(j for j in range(1170)if rt[i,j])for i in range(rk)]
minor=nmod_mat([[rows[i][j]for j in cols]for i in sources],p);det=int(minor.det());assert det
report={'scope':'Nonzero specialized minor proves QQ(q) source rank>=471; no zero-reduction inference from finite field','prime':p,'q_value':sample,'rank':rank,'source_indices':sources,'monomial_indices':cols,'determinant_mod_prime':det,'seconds':time.monotonic()-st}
Path('work/3872_M4_nonzero_minor.json').write_text(json.dumps(report,indent=2)+'\n');print('NONZERO_471_MINOR',det,time.monotonic()-st,flush=True)
