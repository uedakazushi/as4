from pathlib import Path
import json
slug='scalar_quarter_one_point_curvilinear_net_complete';names=['BD_A','BD_B','BD_C','BD_D','BD_E0','BD_E1','BD_F','BD_G','BD_H0','BD_H1','BD_A_x0','BD_A_tm1','BD_B_x0','BD_C_x1','BD_F_t0'];fams=[];ids=[]
for name in names:
 r=json.loads(Path('work/353_'+name+'_full.json').read_text());r['name']=name;p=Path('work/353_'+name+'_pf.json')
 if p.exists():
  r['pf']=json.loads(p.read_text());indices=[j+1 for j,h in enumerate(r['pf']['H'])if h!='0'];w=[]
  for line in Path('work/353_'+name+'_lift_witness.txt').read_text().splitlines():
   j,k,e=line.split('|',2);w.append([int(j)-1,int(k)-1,e])
  ids.append(dict(family=name,bases=['H'+str(j)for j in indices],exponents=[2]*len(indices),witness=w))
 fams.append(r)
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams,'identities':ids},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded.py').read_text();head=src[:src.index('def BC(')].replace('scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded',slug)
models='''def BD(t,v,w,x,y):return[a*b,a*d,c*c+t*a*a,c*d+v*a*a+w*a*c,b*c+d*d+x*a*a+y*a*c]
models={
'BD_A':(BD(t,1,1,x,0),[t,x],4,-81*x*(t+1)**5,-18*s.I*x*(t+1)**2),
'BD_B':(BD(1,0,1,x,0),[x],4,-9*x,-18*s.I*x),
'BD_C':(BD(0,0,1,x,0),[x],4,3*(x-1),-24*x**3*(x-1)),
'BD_D':(BD(t,1,0,0,1),[t],4,27,18*s.I),
'BD_E0':(BD(0,1,0,0,0),[t],4,6,12*s.I),'BD_E1':(BD(1,1,0,0,0),[t],4,6,12*s.I),
'BD_F':(BD(t,0,0,1,1),[t],5,2*t,(-2-2*s.I)*t*t*(t+1)**2),
'BD_G':(BD(1,0,0,0,1),[t],5,2,4),
'BD_H0':(BD(0,0,0,1,0),[t],5,2,4*s.I),'BD_H1':(BD(1,0,0,1,0),[t],5,2,-2-2*s.I),
'BD_A_x0':(BD(t,1,1,0,0),[t],4,6,12*s.I*(t+1)**3),
'BD_A_tm1':(BD(-1,1,1,x,0),[x],4,-12,48*s.I*x**3),
'BD_B_x0':(BD(1,0,1,0,0),[t],4,6,12*s.I),
'BD_C_x1':(BD(0,0,1,1,0),[t],4,6,48*s.I),
'BD_F_t0':(BD(0,0,0,1,1),[t],5,2,4*s.I)
};assert len(proof['families'])==15;identity_count=0;pf_counts={};hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index("t,u,v,w,x,y,X,Z,A,C,D=")];body=body.replace('U,n,kdet,mdet=models[tail];pars=[t];','U,pars,n,kdet,mdet=models[tail];').replace('identity_count==29 and len(hzero)==2','identity_count==47 and len(hzero)==5')
tail=Path('work/353_verifier_tail.txt').read_text();Path('code/verify_'+slug+'.py').write_text(head+models+body+tail)
