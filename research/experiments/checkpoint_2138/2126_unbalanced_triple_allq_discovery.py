import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
a,b,c,d=Y;U0=[a*c,a*d,b*d-a*a,c*d-a*b,d*d];out=[]
for name,q in [('bc',b*c),('square_sum',b*b+c*c)]:
 D=reconstruct(U0+[q]);print('U3_ALLQ_CASE',name,'kernel',D['kernel'].cols,'Pzero',D['SS_Pfaffian']==0,flush=True)
 rr={'name':name,'kernel_dimension':D['kernel'].cols,'Pzero':D['SS_Pfaffian']==0}
 if not rr['Pzero']:
  try:rr['QQ_unit']=necessary_chart(D,{},[],name,'scalar_quarter_Kronecker_samples_discovery','UNBALANCED_TRIPLE_ALLQ_DISCOVERY_QQ_UNIT_PASS',unit=True,timeout=45);print('CASE_UNIT',name,flush=True)
  except Exception as error:rr['unresolved']=type(error).__name__+':'+str(error)[-500:];print(rr['unresolved'],flush=True)
 out.append(rr);Path('work/2126_unbalanced_triple_allq_discovery.json').write_text(json.dumps(out,indent=2)+'\n')
