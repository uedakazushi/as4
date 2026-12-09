from pathlib import Path
import json,sys,time,re
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mpoly,nmod_mat
st=time.monotonic();mode=sys.argv[1]if len(sys.argv)>1 else'QQ';prime=469762049;char0=mode=='QQ';ctx=fmpq_mpoly_ctx.get(('k','tau'))if char0 else nmod_mpoly_ctx.get(('k','tau'),prime);P=fmpq_mpoly if char0 else nmod_mpoly;zero=ctx.constant(0);one=ctx.constant(1);tau=ctx.gen(1);text=Path('work/6017_quadric_saturated_basis_'+mode+'.txt').read_text();assert'QUADRIC_DOUBLE_KERNEL_EXPORT_COMPLETE'in text and '?'not in text;entries={'N':{},'B':{}}
for line in text.splitlines():
 if not line.startswith(('N|','B|')):continue
 typ,rs,cs,ds,ns,qs=line.split('|');r,c,d=int(rs)-1,int(cs)-1,int(ds);num,den=P(ns,ctx),P(qs,ctx);assert den;entries[typ].setdefault(c,[]).append((r,d,num,den))
matrices={};content_profiles={}
for typ,columns in entries.items():
 out=[];profiles=[]
 for col in range(max(columns)+1):
  terms=columns[col];D=one
  for r,d,num,den in terms:D=D//D.gcd(den)*den
  vector=[zero for _ in range(45)]
  for r,d,num,den in terms:vector[r]+=num*(D//den)*tau**d
  g=zero
  for p in vector:g=g.gcd(p)
  assert g;vector=[p//g for p in vector];assert any(vector);out.append(vector);profiles.append({'column':col,'parameter_degrees':[max(int(p.degrees()[i])for p in vector if p)for i in range(2)],'terms':sum(len(p)for p in vector),'removed_common_content_degrees':list(map(int,g.degrees()))})
 matrices[typ]=out;content_profiles[typ]=profiles
 print('PRIMITIVE_COLUMNS',mode,typ,len(out),'degrees',[p['parameter_degrees']for p in profiles],flush=True)
N,B=matrices['N'],matrices['B'];assert len(N)>=30 and len(B)>=15
old=json.load(open('work/6017_quadric_monomial_rows.json'));A=[[P(s,ctx)for s in row]for row in old['source_quadrics_parameter_rows']];checks={}
for name,columns in [('old_A15',A),('new_B',B)]:
 count=0
 for j,l in enumerate(N):
  for c,b in enumerate(columns):
   acc=sum((x*y for x,y in zip(l,b)),zero);assert not acc,('ANNIHILATION_FAILURE',mode,name,j,c);count+=1
 checks[name]=count;print('NATIVE_ALL45_COEFFICIENT_PRODUCTS_PASS',mode,name,count,time.monotonic()-st,flush=True)

def evaluate(poly,k,t,p):
 if char0:return sum(int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(k,int(e[0]),p)*pow(t,int(e[1]),p)for e,c in poly.to_dict().items())%p
 return int(poly(k,t))
rankw=None
for p in([1009,1000000007]if char0 else[prime]):
 for k,t in[(8,9),(27,7),(2,7)]:
  try:
   ranks=[nmod_mat([[evaluate(v,k,t,p)for v in col]for col in cols],p).rank()for cols in[A,N,B]]
  except ValueError:continue
  if ranks==[15,30,15]:rankw={'prime':p,'k':k,'tau':t,'ranks_A_N_B':ranks};break
 if rankw:break
assert rankw,'no positive rank witness'
# The same full product must reject a deliberately changed coefficient.
r=next(i for i in range(45)if any(col[i]for col in N));changed=B[0][:];changed[r]+=one;assert any(sum((a*b for a,b in zip(l,changed)),zero)for l in N)
vc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'))if char0 else nmod_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'),prime);quadrics=[]
for vector in B:
 dd={}
 for mon,p in zip(old['monomials'],vector):
  for e,c in p.to_dict().items():dd[tuple(mon)+tuple(e)]=c
 quadrics.append(str(vc.from_dict(dd)))
report={'status':'PASS_NATIVE_CHARACTERISTIC_ZERO_SAME_QUADRIC_SPACE_DOUBLE_KERNEL'if char0 else'PASS_NATIVE_GF_FUNCTION_FIELD_SAME_QUADRIC_SPACE_NOT_CHAR0','coefficient_field':'QQ(k,tau)'if char0 else'GF469762049(k,tau)','all45_component_products':checks,'positive_ranks':rankw,'negative_changed_coefficient_rejected':True,'quadrics':quadrics,'left_annihilator_columns':[[str(p)for p in col]for col in N],'quadric_coefficient_columns':[[str(p)for p in col]for col in B],'primitive_profiles':content_profiles,'proof':'A rank15; N rank30 and N^T A=0 => imA=kerN^T. N^T B=0 and B rank15 => imB=imA over indicated rational function field. No coefficient special fiber assertion.','seconds':time.monotonic()-st};Path('work/6018_quadric_double_kernel_'+mode+'_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
