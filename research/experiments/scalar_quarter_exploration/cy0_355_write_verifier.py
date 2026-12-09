from pathlib import Path
import json
slug='scalar_quarter_one_point_double_axis_net_transverse_cd_excluded';fams=[]
for f in sorted(Path('work').glob('355_*_full.json')):
 r=json.loads(f.read_text());name=f.name[len('355_'):-len('_full.json')];r['name']=name;p=Path('work/355_'+name+'_pf.json')
 if p.exists():r['pf']=json.loads(p.read_text())
 fams.append(r)
assert len(fams)==15
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(dict(families=fams,identities=json.loads(Path('work/355_identities.json').read_text())),indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded.py').read_text();head=src[:src.index('def BC(')].replace('scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded',slug)
defsrc=Path('work/cy0_355_cd_models.py').read_text();defs=defsrc[defsrc.index('models=[]'):defsrc.index('for name,U,pars,sample in models:')];defs=defs.replace('models=[]','modeldata=[]').replace('models.append','modeldata.append')
metas={r['name']:(len(r['N']),r['kernel_determinant'],r['constraint_determinant'])for r in fams}
modelsrc=defs+'\nmetadata='+repr(metas)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==15
identity_count=0;pf_counts={};hzero=[];checked=[];geometric=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('t,u,v,w,x,y,X,Z,A,C,D=s.symbols',src.index("for rec in proof['families']:"))]
needle=" if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue"
body=body.replace(needle," if name in ['D0_cd_H01','D0_cd_H11']:geometric.append(name);continue\n"+needle)
body=body.replace("targets=[v**e for v,e in zip(bases,ident['exponents'])]","targets=[rr.from_expr(s.sympify(m))*v**e for v,e,m in zip(bases,ident['exponents'],ident['multipliers'])]")
a=body.index('assert identity_count==29');body=body[:a]+''' if name=='D0_cd_Q':
  # The factor t in one selected representation is harmless: t=0 is checked directly.
  subs0={t:0}; assert any(s.expand(p.as_expr().subs(subs0))-vv[3]**4==0 for p in P)
  assert all(s.expand(h.subs(subs0)).subs(vv[3],0)==0 for h in hs)
 # Every cleared multiplier is nonzero off t=0,+/-1. The geometric formulas below cover +/-1 and the R-families at zero.
 for ident in [j for j in proof['identities']if j['family']==name]:
  for m in ident['multipliers']:
   fac=s.Poly(s.sympify(m),t)
   for f,e in s.factor_list(fac.as_expr(),t)[1]:assert f in [t,t-1,t+1]
assert identity_count==11 and len(hzero)==10 and len(geometric)==2 and set(checked)==set(models)
'''
tail=Path('work/cy0_355_transform.py').read_text();tail=tail[tail.index('a,b,c,d=Y;'):]
tail+='''
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D0=<c²,d²,bc>,square-free flag U cap aV=<ac,ad>.','full_kernel_count':15,'all_H_zero_count':10,'membership_identity_count':11,'geometric_kernel_cases':2,'boundary_reductions':'P0 full kernel;Q at0 direct fourth-power Pfaffian;Q at+/-1 toC;R at0,+/-1 and H01,H11 toF.','conclusion':'All graph coefficients and every boundary are excluded.','limitations':['Other four square-free D0 flags,D1,R0,R1 and higher plane restriction dimensions remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: the transverse cd flag of the one-point double-axis net is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body+tail)
