from pathlib import Path
import sys,json,time,hashlib
code=Path('work/6080_native_resonant_Pf_GB4.py').read_text();prefix=code[:code.index('if statepath.exists():')];ns={'__name__':'as4_original_Pf_Q_normal_form'};exec(compile(prefix,'work/6080_native_resonant_Pf_GB4.py','exec'),ns)
index=int(sys.argv[2]);parentpath=Path('work/6079_native_resonant_curve_Q_GB3_state.json');parent=json.load(open(parentpath));assert parent['status']=='PASS_NATIVE_ORIGINAL_CURVE_Q_TRUNCATED_GB'and parent['standard_degree_bound_count']==49
for g in parent['generators']:ns['insert'](ns['decode'](g))
from flint import fmpq_mpoly_ctx,fmpq_mpoly
ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k',));modelpath=Path('work/6077_resonant_double_low_frame_model.json');model=json.load(open(modelpath));text=model['original_Pf33'][index];p=fmpq_mpoly(text,ctx);groups={}
for ex,c in p.to_dict().items():assert c.denominator==1;groups.setdefault(tuple(map(int,ex[:9])),{})[(int(ex[9]),)]=int(c)
f={m:ns['RF'](ns['pc'].from_dict(dd))for m,dd in groups.items()};dest=Path('work/6082_original_Pf_Q_normal_forms');dest.mkdir(exist_ok=True)
try:
 result=ns['reduce'](f);status='PASS_NATIVE_ORIGINAL_PF_REDUCED_BY_KNOWN_ORIGINAL_Q_BASIS'
except ns['Pause']:
 result=f;status='PAUSED_Q_ONLY_PF_NORMAL_FORM_NOT_COMPLETE'
report={'status':status,'source_index':index,'model_sha256':hashlib.sha256(modelpath.read_bytes()).hexdigest(),'Q3_parent_sha256':hashlib.sha256(parentpath.read_bytes()).hexdigest(),'polynomial':ns['encode'](result),'reductions':ns['reductions'],'seconds':time.monotonic()-ns['start'],'scope':'ExactdivisionoriginalPhi by36knownoriginalQgenerators. NF andoriginalPhi differbyoldQ. NoGB4claim.'};(dest/(str(index)+'.json')).write_text(json.dumps(report,indent=2)+'\n');print(status,index,'terms',len(result),'seconds',report['seconds'],flush=True)
if not status.startswith('PASS'):sys.exit(3)
