from pathlib import Path
import json,gzip,sys,time
from flint import fmpq,fmpq_poly
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
st=time.monotonic();second,sv,tv,cols,rows,rest=import_module('5828_minusone_old_chart_model').build_minusone_local_second();meta=json.load(open('work/5743_msmall_numerator_proposal.json'));D=fmpq_poly([fmpq(c)for c in meta['D_coefficients']]);N=[]
for rec in meta['chunks']:
 ch=json.load(gzip.open(rec['path'],'rt'));assert ch['start']==len(N);N.extend([[fmpq_poly([fmpq(c)for c in cs])for cs in row]for row in ch['numerators']])
zero=fmpq_poly([]);one=fmpq_poly([1]);rhs=[[v.get(i,zero)*D for v in tv]for i in range(210)]
for k,row in zip(cols,N):
 for i,p in sv[k].items():
  for j,n in enumerate(row):rhs[i][j]-=p*n
assert all(not p for row in rhs for p in row);lines=[second['linear'][second['linear_origins'].index(j)]//second['D']for j in[7,8,9,10]]
for l,line in enumerate(lines):
 cv=[zero for i in range(7)]
 for ex,c in line.to_dict().items():assert sum(ex[:7])==1;j=next(i for i in range(7)if ex[i]);cv[j]+=fmpq_poly([0]*ex[7]+[c])
 assert all(cv[j]==(one if j==l+2 else zero)for j in range(2,6))
E=D
for p in second['contents']:
 if p:E=E//E.gcd(p)*p
p=fmpq_poly([0,1])*fmpq_poly([-12,1])*fmpq_poly([2,1]);E=E//E.gcd(p)*p
_,fac=E.factor();out={'status':'PASS_MINUSONE_SECOND_FOUR_P_LINEAR_MEMBERSHIPS_ALL210_POLYNOMIAL_ROWS','source_count':435,'selected_source_count':192,'targets':4,'all210_original_rows':True,'common_D_degree':D.degree(),'max_numerator_degree':meta['max_numerator_degree'],'four_plane_annihilators_rank4_all_tau':True,'parameter_contents':[list(map(str,p.coeffs()))for p in second['contents']],'factors':[{'coefficients':list(map(str,p.coeffs())),'degree':p.degree(),'multiplicity':int(e)}for p,e in fac],'seconds':time.monotonic()-st};Path('work/5840_minusone_second_membership_and_exceptions.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'D',D.degree(),'N',meta['max_numerator_degree'],'factors',[(p.degree(),e,list(map(str,p.coeffs()))if p.degree()<3 else'')for p,e in fac],'seconds',out['seconds'],flush=True)
