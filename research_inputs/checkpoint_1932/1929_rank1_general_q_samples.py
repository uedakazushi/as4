import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
import scalar_quarter_fixed_projection_cas as CAS
from scalar_quarter_nonreduced_211_cas import replay as actual
A,B,C,D=Y;U0=[A*B,A*D,B*B-A*A,B*C,B*D-A*C]

def discovery(script,name,subdir,marker,timeout=60):
 old='if(reduce(poly(1),G)!=1){ERROR("Unit control");}';new='if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}';assert old in script
 rr=actual(script.replace(old,new),name,subdir,marker,timeout=timeout,return_stdout=True);out=rr.pop('stdout');rr['computed_unit']='IS_UNIT' in out
 if not rr['computed_unit']:rr['GB']=out.split('GB_BEGIN')[1].split('GB_END')[0]
 return rr
CAS.replay=discovery
cases=[('tracezero_residual_square',C*D+A*A),('tracezero_residual_mixed',C*D+A*C),('diagonal_distinct_square0',C*C+2*D*D),('diagonal_distinct_square1',C*C+2*D*D+A*A),('binary_scalar_square0',C*C+D*D),('binary_scalar_square1',C*C+D*D+A*A)]
start=int(sys.argv[1]);records=[]
for j in range(start,len(cases),3):
 name,Q=cases[j];data=reconstruct(U0+[Q]);print('CASE',name,'KERNEL',data['kernel'].cols,'PS',s.factor(data['SS_Pfaffian']),flush=True)
 try:rec=CAS.necessary_chart(data,{},[],name,'scalar_quarter_Kronecker_samples_discovery','GENERAL_Q_SAMPLE_PASS',timeout=60)
 except Exception as e:rec={'unresolved':str(e)[-500:]}
 rec.update({'name':name,'extra':str(Q),'kernel_dimension':data['kernel'].cols});Path('work/1929_'+name+'.json').write_text(json.dumps(rec,indent=2)+'\n');print('RESULT',name,rec.get('computed_unit','unresolved'),flush=True)
