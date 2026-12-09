from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'original_formIII_degree4_sources','exec'))
from flint import nmod_mat,fmpq_mpoly
point=3;prime=1000000007;model=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());sp=list(g);sp[-1]=ctx.constant(point);sources=[p.compose(*sp)for ix,p in nn['sources']];targets=[]
for rec in model['ten_linear_conditions_on_both_candidates']:
 i=rec['coordinate'];a=s.sympify(rec['intercept_v10'],locals={'ell':ell});b=s.sympify(rec['slope_v11'],locals={'ell':ell});aa=fmpq(str(a.subs(ell,point)));bb=fmpq(str(b.subs(ell,point)));targets.append(P.compose(*sp)*(g[i]-aa*g[10]-bb*g[11]))
def dd(p):return {m[:12]:int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for m,c in p.to_dict().items()}
ds=[dd(p)for p in sources+targets];mons=sorted(set(m for d in ds for m in d));A=nmod_mat([[ds[j].get(m,0)for j in range(495)]for m in mons],prime);B=nmod_mat([[ds[495+j].get(m,0)for j in range(10)]for m in mons],prime);RR,rank=A.rref();cols=[];j=0
for i in range(rank):
 while not RR[i,j]:j+=1
 cols.append(j);j+=1
T,r2=A.transpose().rref();assert r2==rank;pr=[];j=0
for i in range(rank):
 while not T[i,j]:j+=1
 pr.append(j);j+=1
M=nmod_mat([[A[i,j]for j in cols]for i in pr],prime);NB=nmod_mat([[B[i,j]for j in range(10)]for i in pr],prime);X=M.solve(NB);result=nmod_mat([[A[i,j]for j in cols]for i in range(len(mons))],prime)*X;flags=[all(result[i,j]==B[i,j]for i in range(len(mons)))for j in range(10)];out={'status':'GF_INDIVIDUAL_SOURCE_ONLY_LINEAR_PLANE_P_PROBE_NOT_QQ_PROOF','lambda':point,'source_rank':rank,'point':point,'all_ten_individual_P_Psi_membership':flags,'seconds':time.monotonic()-start};Path('work/3305_formIII_linear_plane_degree4_GF.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
