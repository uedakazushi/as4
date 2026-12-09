from pathlib import Path
exec(compile(Path('work/3294_formIII_generic_field_GB.py').read_text().split('env=os.environ.copy()')[0],'original_kernel','exec'))
from scalar_quarter_fixed_projection_kernel import PAIRS
from flint import nmod_mat
prime=1000000007;point=3;meta=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());vv0=[s.sympify(c,locals={'ell':ell}).subs(ell,point)for c in meta['first_candidate']];vv1=[s.sympify(c,locals={'ell':ell}).subs(ell,point)for c in meta['second_candidate']]
def co(c):c=s.Rational(c);return int(c.p)*pow(int(c.q),-1,prime)%prime
NP=N.subs(ell,point);CM=[]
for k in range(12):
 C=nmod_mat(12,12,prime)
 for c,(i,j)in zip(NP[:,k],PAIRS):C[i,j]=co(c);C[j,i]=-co(c)
 CM.append(C)
def comb(v):return sum((CM[j]*co(c)for j,c in enumerate(v)),nmod_mat(12,12,prime))
Omega=comb(vv0)+comb(vv1);Oi=Omega.inv();closed=[];failed=[];exp=[]
for i in range(12):
 for j in range(i,12):
  C=(CM[i]*Oi*CM[j]+CM[j]*Oi*CM[i])*pow(2,-1,prime);coords=[int(C[PAIRS[k][0],PAIRS[k][1]])for k in d['compact_free_rows']];check=comb(coords)==C
  (closed if check else failed).append((i,j))
  if check:exp.append({'pair':[i,j],'coordinates':coords})
rec={'status':'GF_POINT_JORDAN_CLOSURE_TEST_NOT_GLOBAL','lambda':point,'prime':prime,'closed_pairs':closed,'failed_pairs':failed,'closed_products':exp};Path('work/3348_formIII_Jordan_closure_GF.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('JORDAN_CLOSURE',len(closed),len(failed),'failedfirst',failed[:10],time.monotonic()-start,flush=True)
