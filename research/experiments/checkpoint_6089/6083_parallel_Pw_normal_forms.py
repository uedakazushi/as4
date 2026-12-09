from pathlib import Path
import sys,json,time,hashlib
code=Path('work/6080_native_resonant_Pf_GB4.py').read_text();prefix=code[:code.index('if statepath.exists():')];ns={'__name__':'as4_curve_Pw_normal_form'};exec(compile(prefix,'work/6080_native_resonant_Pf_GB4.py','exec'),ns);index=int(sys.argv[2]);parentpath=Path('work/6080_native_resonant_Pf_GB4_state.json');parent=json.load(open(parentpath));assert parent['status']=='PASS_NATIVE_ALL33_PF_INSERTED_KNOWN_IDEAL_GENERATORS_NOT_FULL_GB4'and parent['Pf_source_index']==33
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly
for encoded in parent['generators']:
 g={tuple(m):ns['RF'](fmpz_mpoly(c[0],ns['pc']),fmpz_mpoly(c[1],ns['pc']),False)for m,c in encoded};ns['insert'](g)
ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k',));modelpath=Path('work/6077_resonant_double_low_frame_model.json');model=json.load(open(modelpath));p=fmpq_mpoly(model['P'],ctx);groups={}
for ex,c in p.to_dict().items():
 assert c.denominator==1;mon=list(map(int,ex[:9]));mon[index]+=1;groups.setdefault(tuple(mon),{})[(int(ex[9]),)]=int(c)
f={m:ns['RF'](ns['pc'].from_dict(dd))for m,dd in groups.items()};dest=Path('work/6083_Pw_normal_forms');dest.mkdir(exist_ok=True)
path=dest/(str(index)+'.json')
if path.exists():
 old=json.load(open(path));assert old['model_sha256']==hashlib.sha256(modelpath.read_bytes()).hexdigest()and old['generator_state_sha256']==hashlib.sha256(parentpath.read_bytes()).hexdigest()
 if old['status']=='PASS_NATIVE_PW_REDUCED_BY_KNOWN_ORIGINAL_Q_PF_IDEAL_GENERATORS':print('ALREADY_PASSED_NATIVE_PW',index,flush=True);sys.exit(0)
 assert old['status']=='PAUSED_PW_NORMAL_FORM_NOT_COMPLETE'
 f={tuple(m):ns['RF'](fmpz_mpoly(c[0],ns['pc']),fmpz_mpoly(c[1],ns['pc']),False)for m,c in old['polynomial']};ns['reductions']=old['reductions'];print('RESUMING_NATIVE_PW',index,'terms',len(f),flush=True)
try:
 result=ns['reduce'](f);status='PASS_NATIVE_PW_REDUCED_BY_KNOWN_ORIGINAL_Q_PF_IDEAL_GENERATORS'
except ns['Pause']:
 result=f;status='PAUSED_PW_NORMAL_FORM_NOT_COMPLETE'
report={'status':status,'target_w_index':index,'model_sha256':hashlib.sha256(modelpath.read_bytes()).hexdigest(),'generator_state_sha256':hashlib.sha256(parentpath.read_bytes()).hexdigest(),'polynomial':ns['encode'](result),'reductions':ns['reductions'],'seconds':time.monotonic()-ns['start'],'scope':'Exactdivision of primitive originalP*w by knownoriginalQ/Pf idealgenerators. P*w−NF belongsoldnecessaryideal. NoGB4confluenceclaim.'};(dest/(str(index)+'.json')).write_text(json.dumps(report,indent=2)+'\n');print(status,index,'terms',len(result),'seconds',report['seconds'],flush=True)
if not status.startswith('PASS'):sys.exit(3)
