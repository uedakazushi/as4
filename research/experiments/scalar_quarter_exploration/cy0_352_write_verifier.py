from pathlib import Path
import json
slug='scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded';names=['BC_G','BC_H','BC_J','BC_K','BC_L0','BC_L1','BC_M','BC_N'];fams=[];ids=[]
for name in names:
 r=json.loads(Path('work/352_'+name+'_full.json').read_text());r['name']=name;p=Path('work/352_'+name+'_pf.json')
 if p.exists():r['pf']=json.loads(p.read_text())
 fams.append(r)
for name,indices in [('BC_G',range(1,7)),('BC_H',range(1,4)),('BC_J',range(1,7)),('BC_K',range(1,4)),('BC_L0',[1,3,4,5,6]),('BC_L1',range(1,7))]:
 w=[]
 for line in Path('work/352_'+name+'_lift_witness.txt').read_text().splitlines():
  j,k,e=line.split('|',2);w.append([int(j)-1,int(k)-1,e])
 ids.append(dict(family=name,bases=['H'+str(j)for j in indices],exponents=[2]*len(indices),witness=w))
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams,'identities':ids},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_cd_excluded.py').read_text();head=src[:src.index('def graph(')].replace('scalar_quarter_one_point_curvilinear_net_transverse_cd_excluded',slug)
models='''def BC(t,u,v,w,x):return[a*b,a*c,c*c+t*a*a+u*a*d,c*d+v*a*a+w*a*d,b*c+d*d+x*a*a]
models={'BC_G':(BC(0,1,1,0,t),4,81,-18*s.I),'BC_H':(BC(0,1,0,0,1),4,4,-8*s.I),'BC_J':(BC(t,0,0,1,0),4,6*(t-1)**2,-12*s.I*t**3*(t-1)**2),'BC_K':(BC(1,0,0,0,0),4,4,-8*s.I),'BC_L0':(BC(1,0,0,1,0),4,6,-48*s.I),'BC_L1':(BC(1,0,1,1,0),4,12,-48),'BC_M':(BC(0,0,0,1,1),5,1,4*s.I),'BC_N':(BC(0,0,1,0,0),5,3,12)};assert len(proof['families'])==8;identity_count=0;pf_counts={};hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('# Universal graph action')];i=body.index(" if name=='C_cd_B2T1':");body=body[:i]+''' indices=[j+1 for j,h in enumerate(H)if h];ident=[i for i in proof['identities']if i['family']==name];assert len(ident)==1 and ident[0]['bases']==['H'+str(j)for j in indices]
assert identity_count==29 and len(hzero)==2 and set(checked)==set(models)
'''
tail=Path('work/352_verifier_tail.txt').read_text();Path('code/verify_'+slug+'.py').write_text(head+models+body+tail)
