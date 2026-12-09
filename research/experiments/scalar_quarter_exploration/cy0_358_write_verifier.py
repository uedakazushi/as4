from pathlib import Path
import json
slug='scalar_quarter_one_point_double_axis_net_mixed_bcd_excluded';fams=[]
for f in sorted(Path('work').glob('358_*_full.json')):
 r=json.loads(f.read_text());r['name']=f.name[4:-10];fams.append(r)
assert len(fams)==24
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(dict(families=fams,identities=[]),indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded.py').read_text();head=src[:src.index('def BC(')].replace('scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded',slug)
defsrc=Path('work/cy0_358_bcd_models.py').read_text();defs=defsrc[defsrc.index('models=[]'):defsrc.index('for name,U,pars,sample in models:')]
for f in ['work/cy0_358_boundary.py','work/cy0_358_boundary2.py']:
 t=Path(f).read_text();a=t.index("add('",t.index('def add'));b=t.index('for name,U,pars,sample in models:');defs+=t[a:b]
defs=defs.replace('models=[]','modeldata=[]').replace('models.append','modeldata.append')
metas={r['name']:(len(r['N']),r['kernel_determinant'],r['constraint_determinant'])for r in fams}
modelsrc=defs+'\nmetadata='+repr(metas)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==24
identity_count=0;pf_counts={};hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('t,u,v,w,x,y,X,Z,A,C,D=s.symbols',src.index("for rec in proof['families']:"))].replace('pars=[t];checked','pars=[t,v,x];checked');a=body.index('assert identity_count==29');body=body[:a]+"assert identity_count==0 and len(hzero)==24 and set(checked)==set(models)\n"
tail=Path('work/cy0_358_transform.py').read_text();tail=tail[tail.index('a,b,c,d=Y;'):];tail+='''
# Rational parametrizations of the only nonlinear exceptional divisors.
cf=[a*b,a*(c+d),(v-1)*c*c+v*v*a*a,d*d+v*a*a+a*c,b*c]
space(BCD(v*v/(v-1),v,1,0,0),cf,{})
avf=[a*b,a*(c+d),(x+1)*c*c-x*x*a*a,(x+1)*d*d+x*a*a+(x+1)*a*c,b*c+x*a*a+a*c]
space(BCD(-x*x/(x+1),x/(x+1),1,x,1),avf,{})
assert s.cancel(((t-v)**2+t).subs(t,v*v/(v-1))-v**3/(v-1)**2)==0
assert s.cancel((t+x*x).subs(t,-x*x/(x+1))-x**3/(x+1))==0
# Distinguish minors' chart factors from genuine extra base points.
assert s.expand((t-v+x).subs(t,-x*x)+v+x*x-x)==0
assert s.expand((t*v-t-v*v).subs(v,1))==-1
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D0=<c²,d²,bc>,U cap aV=<ab,a(c+d)>.','normal_model_count':11,'full_kernel_count':24,'all_H_zero_count':24,'conclusion':'Every graph coefficient and every admissible rank boundary is excluded.','limitations':['Other D0 bd/cbd flags and D1,R0,R1,higher plane dimensions remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: the mixed bcd flag of the one-point double-axis net is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body+tail)
