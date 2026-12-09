import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
a,b,c,d=Y;U0=[b*c,b*d,a*a,a*c-b*b,a*d];cases=[(f'boundary{x}{y}',c*d+x*a*b+y*a*c) for x,y in itertools.product([0,1],repeat=2)]+[('main00',c*c+d*d),('main10',c*c+d*d+a*b),('main01',c*c+d*d+a*c),('main11',c*c+d*d+a*b+a*c)];out=[]
for name,q in cases:
 data=reconstruct(U0+[q]);print('DOUBLE_CASE',name,'kernel',data['kernel'].cols,'Pzero',data['SS_Pfaffian']==0,flush=True);rr={'name':name,'extra':str(q),'kernel_dimension':data['kernel'].cols,'Pzero':data['SS_Pfaffian']==0}
 if not rr['Pzero']:
  try:rr['unit']=necessary_chart(data,{},[],name,'scalar_quarter_Kronecker_samples_discovery','UNBALANCED_DOUBLE_DISCOVERY_QQ_UNIT_PASS',unit=True,timeout=20);print('DOUBLE_UNIT',name,flush=True)
  except Exception as error:rr['unresolved']=type(error).__name__+':'+str(error)[-400:];print(rr['unresolved'],flush=True)
 out.append(rr);Path('work/2131_unbalanced_double_normal_forms.json').write_text(json.dumps(out,indent=2)+'\n')
