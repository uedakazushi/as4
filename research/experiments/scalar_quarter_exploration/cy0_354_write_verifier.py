from pathlib import Path
import json
slug='scalar_quarter_one_point_double_axis_net_square_flags_excluded'
fams=[]
for f in sorted(Path('work').glob('354_*_full.json')):
 r=json.loads(f.read_text());name=f.name[len('354_'):-len('_full.json')];r['name']=name
 p=Path('work/354_'+name+'_pf.json')
 if p.exists():r['pf']=json.loads(p.read_text())
 fams.append(r)
assert len(fams)==44
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(dict(families=fams,identities=json.loads(Path('work/354_identities.json').read_text())),indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded.py').read_text();head=src[:src.index('def BC(')].replace('scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded',slug)
defsrc=Path('work/cy0_354_D0_square_compute.py').read_text();defs=defsrc[defsrc.index('from itertools import product'):defsrc.index('for name,U,pars,sample in models:')];defs=defs.replace('models=[]','modeldata=[]').replace('models.append','modeldata.append').replace('len(models)==44','len(modeldata)==44')
metas={r['name']:(len(r['N']),r['kernel_determinant'],r['constraint_determinant'])for r in fams}
modelsrc=defs+'\nmetadata='+repr(metas)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==44
for name,(U,n,kd,md)in models.items():
 if name=='D0_scd_gen':assert s.expand(md+256*s.I*t*(t-1))==0 and kd==1
 else:assert kd!=0 and md!=0 and not kd.free_symbols and not md.free_symbols
identity_count=0;pf_counts={};hzero=[];checked=[];squares=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('t,u,v,w,x,y,X,Z,A,C,D=s.symbols',src.index("for rec in proof['families']:"))]
needle=" if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue"
replace=''' if name in ['D0_sd_0000','D0_sd_0010','D0_sd_0100','D0_scd_000','D0_scd_010']:
  F=(Z*phaseinv*C0).applyfunc(s.expand);target=-s.I*(z[2]if name.startswith('D0_sd')else z[1]);assert all(s.rem(h,target,*z)==0 for h in HH)
  column=F[:,8]-F[:,9]if name=='D0_scd_010'else F[:,8]
  assert column==target*tensor_quad(c*c);squares.append(name);print('ACTUAL_SQUARE_PASS',name,flush=True);continue
'''+needle
assert needle in body;body=body.replace(needle,replace)
a=body.index('assert identity_count==29');body=body[:a]+"assert identity_count==16 and len(hzero)==34 and len(squares)==5 and set(checked)==set(models)\n"
# The generic coordinate normalization and finite torus covers are independent of kernel data.
tail=Path('work/cy0_354_transform.py').read_text();tail=tail[tail.index('a,b,c,d=Y;'):]
tail+='''
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,plane net D0=<c²,d²,bc>,square-containing flags.','full_kernel_count':44,'all_H_zero_count':34,'actual_square_count':5,'membership_identity_count':16,'conclusion':'Every graph coefficient and every boundary of the five square flags is excluded.','limitations':['Square-free D0 flags and D1,R0,R1 lifts remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: all square flags of the one-point double-axis plane net are excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body+tail)
