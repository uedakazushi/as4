import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
import scalar_quarter_fixed_projection_cas as CAS
from scalar_quarter_nonreduced_211_cas import replay as actual_replay
records=json.load(open('work/1895_two_point_Kronecker_models.json'));start=int(sys.argv[1]);indices=[start,start+3]
def discovery_replay(script,name,subdir,marker,timeout=60):
 old='if(reduce(poly(1),G)!=1){ERROR("Unit control");}'
 assert script.count(old)==1
 new='if(reduce(poly(1),G)==0){print("SAMPLE_IS_UNIT");}else{print("SAMPLE_GB_BEGIN");print(G);print("SAMPLE_GB_END");}'
 rr=actual_replay(script.replace(old,new),name,subdir,marker,timeout=timeout,return_stdout=True);stdout=rr.pop('stdout');rr['computed_unit']='SAMPLE_IS_UNIT' in stdout
 if not rr['computed_unit']:rr['Groebner_basis_text']=stdout.split('SAMPLE_GB_BEGIN',1)[1].split('SAMPLE_GB_END',1)[0]
 return rr
CAS.replay=discovery_replay
for i in indices:
 rec=records[i];name=rec['name'];quadrics=[s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['sample_projection']];D=reconstruct(quadrics);print(name,'FULL_KERNEL',D['kernel'].cols,'PSzero',D['SS_Pfaffian']==0,flush=True);report={'name':name,'quadrics':list(map(str,quadrics)),'kernel_dimension':D['kernel'].cols,'free_rows':D['free_rows'],'SS':str(s.factor(D['SS_Pfaffian']))}
 if D['SS_Pfaffian']!=0:
  try:
   rr=CAS.necessary_chart(D,{},[],name,'scalar_quarter_Kronecker_samples_discovery','KRONECKER_SAMPLE_RANK_SIX_DISCOVERY_PASS',unit=False,timeout=60);report['rank_six_chart']=rr;print(name,'UNIT',rr['computed_unit'],'GB',rr.get('Groebner_basis_text','')[-900:],flush=True)
  except Exception as e:report['unresolved']=type(e).__name__+':'+str(e)[-300:];print(name,'UNRESOLVED',type(e).__name__,flush=True)
 Path('work/1896_'+name+'_sample.json').write_text(json.dumps(report,indent=2)+'\n')
