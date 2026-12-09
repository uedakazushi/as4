from pathlib import Path
import json,gzip,time,sympy as s
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ell=s.Symbol('ell');meta=json.loads(Path('work/3323_formIII_double_parity_sparse.json').read_text());primitive=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());act=json.loads(Path('work/3321_formIII_full_kernel_involution.json').read_text());model=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');forms=[fmpq_mpoly(p,ctx)for p in raw['forms']];T=s.Matrix([[s.sympify(c)for c in row]for row in act['T_normalized']]);H=s.eye(12)
for r in model['ten_linear_conditions_on_both_candidates']:i=r['coordinate'];H[i,10]=-s.sympify(r['intercept_v10']);H[i,11]=-s.sympify(r['slope_v11'])
E=s.Matrix([[s.sympify(c)for c in row]for row in meta['compact_E']]);Ei=s.Matrix([[s.sympify(c)for c in row]for row in meta['compact_E_inverse']]);cf=[s.sympify(c)for c in primitive['column_contents']];Map=(Ei*s.diag(*[1/c for c in cf])).applyfunc(s.cancel);J=[1,2,3,4,5,7,8,9];rows={};records=[]
def unit(r):
 n,d=s.fraction(s.cancel(r))
 for v in [n,d]:
  p=s.Poly(v,ell,domain=s.QQ)
  for f in [s.Poly(ell,ell),s.Poly(ell-1,ell),s.Poly(ell+1,ell)]:
   while p.degree()>0:
    q,rr=divmod(p,f)
    if rr:break
    p=q
  if p.degree()>0:return False
 return r!=0
for k,(sg,j)in enumerate(raw['forms_origin']):
 row=(H[j,:]*(s.eye(12)+sg*T)/2*Map).applyfunc(s.cancel);native=[s.Integer(0)]*12
 for m,c in forms[k].to_dict().items():assert sum(m[:12])==1;v=next(i for i in range(12)if m[i]);native[v]+=s.Rational(str(c))*ell**int(m[-1])
 v=next(i for i in range(12)if row[i]!=0);scale=s.factor(s.cancel(native[v]/row[v]));assert unit(scale);assert(s.Matrix([native])-scale*row).applyfunc(s.cancel)==s.zeros(1,12);rows[sg,j]=s.Matrix([native]);records.append({'form_index':k,'parity':sg,'Psi_index':j,'unit_multiplier':str(scale),'inverse_unit':str(s.factor(1/scale))})
recover=[]
for j in J:
 plus=(H[j,:]*(s.eye(12)+T)/2*Map).applyfunc(s.cancel);minus=(H[j,:]*(s.eye(12)-T)/2*Map).applyfunc(s.cancel);assert(plus+minus-H[j,:]*Map).applyfunc(s.cancel)==s.zeros(1,12);rr=s.zeros(1,12);ks=[]
 for sg,part in [(1,plus),(-1,minus)]:
  if part==s.zeros(1,12):assert(sg,j)not in rows;continue
  record=next(r for r in records if(r['parity'],r['Psi_index'])==(sg,j));rr+=s.sympify(record['inverse_unit'])*rows[sg,j];ks.append(record['form_index'])
 assert(rr-H[j,:]*Map).applyfunc(s.cancel)==s.zeros(1,12);recover.append({'Psi_index':j,'projected_form_indices':ks})
detMap=s.factor(1/s.sympify(meta['compact_det'])/s.prod(cf));assert unit(detMap);rec={'status':'PASS_ALL_CLOSED_LAMBDA_PM_ONE_OPEN_EIGHT_PSI_EQUIVALENT_FOURTEEN_PARITY_FORMS','map_determinant':str(detMap),'all_form_multipliers_units':True,'forms':records,'eight_recoveries':recover,'no_extra_quadratic_parameter_exception':True,'P_square_source_membership_proved':False,'seconds':time.monotonic()-st};Path('work/3371_formIII_fourteen_plane_equivalence.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('FULL_FOURTEEN_PLANE_EQUIVALENCE_PASS',len(records),len(recover),time.monotonic()-st,flush=True)
