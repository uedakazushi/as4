from pathlib import Path
import json
slug='scalar_quarter_one_point_double_axis_net_mixed_cbd_excluded';fams=[]
for f in sorted(Path('work').glob('359_*_full.json')):
 r=json.loads(f.read_text());r['name']=f.name[4:-10];fams.append(r)
assert len(fams)==19
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(dict(families=fams),indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded.py').read_text();head=src[:src.index('def BC(')].replace('scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded',slug)
defsrc=Path('work/cy0_359_cbd_models.py').read_text();defs=defsrc[defsrc.index('models=[]'):defsrc.index('for name,U,pars,sample in models:')]
for f in ['work/cy0_359_boundary.py','work/cy0_359_boundary2.py']:
 ss=Path(f).read_text();a=ss.index("add('",ss.index('def add'));b=ss.index('for name,U,pars,sample in models:');defs+=ss[a:b]
defs=defs.replace('models=[]','modeldata=[]').replace('models.append','modeldata.append')
metas={r['name']:(len(r['N']),r['kernel_determinant'],r['constraint_determinant'])for r in fams}
modelsrc=defs+'\nmetadata='+repr(metas)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==19
hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index(" pfrec=rec['pf'];",src.index("for rec in proof['families']:"))].replace('pars=[t];checked','pars=[t,x];checked');body=body.replace(" if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue"," assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True)")
body+="assert len(hzero)==19 and set(checked)==set(models)\n"
tail=Path('work/cy0_359_transform.py').read_text();tail=tail[tail.index('a,b,c,d=Y;'):];tail+='''
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D0=<c²,d²,bc>,U cap aV=<ac,a(b+d)>.','normal_model_count':9,'full_kernel_count':19,'all_H_zero_count':19,'conclusion':'Every graph coefficient and every admissible boundary is excluded.','limitations':['D0 bd flag and D1,R0,R1,higher plane dimensions remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: the mixed cbd flag of the one-point double-axis net is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body+tail)
