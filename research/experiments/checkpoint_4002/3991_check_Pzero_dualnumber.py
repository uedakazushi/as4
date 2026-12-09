from pathlib import Path
import json,time,functools
s=Path('work/3987_fractionfree_tangent_check.py').read_text();s=s[:s.index('@functools.cache\ndef deriv')];exec(compile(s,'exact_reduced_and_tangent_input','exec'));start=time.monotonic();ns={};s=Path('work/3962_rebuild_compact_sources.py').read_text();s=s[:s.index('@functools.cache')];exec(compile(s,'fresh_original_C_for_P','exec'),ns);CC0=[[K.constant(0)]*6 for _ in range(6)];CC1=[[K.constant(0)]*6 for _ in range(6)]
for i in range(6):
 for j in range(i+1,6):
  a=b=K.constant(0)
  for ex,c in ns['C'][i][j].to_dict().items():
   ix=next(k for k in range(9)if ex[free[k]]);co=K.from_dict({(0,)+tuple(int(n)for n in ex[12:]):c});a+=co*NN[ix];b+=co*MM[ix]
  CC0[i][j]=a;CC0[j][i]=-a;CC1[i][j]=b;CC1[j][i]=-b
@functools.cache
def pf(ix):
 if not ix:return K.constant(1),K.constant(0)
 if len(ix)==2:return CC0[ix[0]][ix[1]],CC1[ix[0]][ix[1]]
 aa=bb=K.constant(0)
 for j in range(1,len(ix)):
  sign=-1 if j%2==0 else 1;pa,pb=pf(ix[1:j]+ix[j+1:]);ca,cb=CC0[ix[0]][ix[j]],CC1[ix[0]][ix[j]];aa+=sign*ca*pa;bb+=sign*(ca*pb+cb*pa)
 return aa,bb
print('EXACT_P_DUALNUMBER_BEGIN',time.monotonic()-start,flush=True);a,b=pf(tuple(range(6)));print('EXACT_P_NUMERATOR_SIZES',len(a),len(b),time.monotonic()-start,flush=True);qa,ra=divmod(a,F);assert not ra;qb,rb=divmod(b,F);assert not rb;rep={'status':'PASS_EXACT_QQ_P_CONSTANT_AND_EPSILON_COEFFICIENT_ZERO','scope':'Actual original P=Pf(C_SS), normalizedV11one, rank4notused. Fractionfree division byliteralF6 numerator; no modularvanishing inference.','base_quotient_terms':len(qa),'epsilon_quotient_terms':len(qb),'seconds':time.monotonic()-start};Path('work/3991_exact_P_dualnumber_report.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep,flush=True)
