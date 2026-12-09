from pathlib import Path
import json
slug='scalar_quarter_one_point_double_axis_net_transverse_bc_excluded';fams=[]
for f in sorted(Path('work').glob('356_*_full.json')):
 r=json.loads(f.read_text());r['name']=f.name[4:-10];fams.append(r)
assert len(fams)==15
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(dict(families=fams,identities=[]),indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded.py').read_text();head=src[:src.index('def BC(')].replace('scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded',slug)
defsrc=Path('work/cy0_356_bc_models.py').read_text();defs=defsrc[defsrc.index('models=[]'):defsrc.index('for name,U,pars,sample in models:')];defs=defs.replace('models=[]','modeldata=[]').replace('models.append','modeldata.append');defs+="add('B0',(1,1,0,0,0))\nadd('G0',(0,0,0,1,1))\n"
metas={r['name']:(len(r['N']),r['kernel_determinant'],r['constraint_determinant'])for r in fams}
modelsrc=defs+'\nmetadata='+repr(metas)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==15
for name,(U,n,kd,md)in models.items():
 assert kd!=0 and md!=0
 if name not in ['D0_bc_B','D0_bc_G']:assert not kd.free_symbols and not md.free_symbols
 else:assert s.degree(md,t)==3 and s.expand(md.subs(t,0))==0
identity_count=0;pf_counts={};hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('t,u,v,w,x,y,X,Z,A,C,D=s.symbols',src.index("for rec in proof['families']:"))];a=body.index('assert identity_count==29');body=body[:a]+"assert identity_count==0 and len(hzero)==15 and set(checked)==set(models)\n"
tail=Path('work/cy0_356_transform.py').read_text();tail=tail[tail.index('a,b,c,d=Y;'):];tail+='''
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D0=<c²,d²,bc>,U cap aV=<ab,ac>.','full_kernel_count':15,'all_H_zero_count':15,'normal_model_count':13,'conclusion':'Every graph coefficient and every parameter boundary is excluded.','limitations':['Other three square-free D0 flags,D1,R0,R1 and higher plane restriction dimensions remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: the transverse bc flag of the one-point double-axis net is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body+tail)
