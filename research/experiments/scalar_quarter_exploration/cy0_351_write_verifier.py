from pathlib import Path
import json
slug='scalar_quarter_one_point_curvilinear_net_transverse_cd_excluded';fams=[];ids=[]
for name in ['C_cd_B1T2','C_cd_B1T3','C_cd_B2T1','C_cd_B2T3']:
 r=json.loads(Path('work/351_'+name+'_full.json').read_text());r['name']=name
 p=Path('work/351_'+name+'_pf.json')
 if p.exists():r['pf']=json.loads(p.read_text())
 fams.append(r)
for name,bases in [('C_cd_B1T2',['H2','H3']),('C_cd_B2T3',['H'+str(j)for j in range(1,7)]),('C_cd_B2T1',['H1','H3','H4','H5','H6','xi2*H2','xi4*H2','xi6*H2','(2*xi1+xi5)*H2'])]:
 p='work/351_'+name+'_lift';w=[]
 for line in Path(p+'_witness.txt').read_text().splitlines():
  j,k,e=line.split('|',2);w.append([int(j)-1,int(k)-1,e])
 ids.append(dict(family=name,bases=bases,exponents=list(map(int,Path(p+'_exponents.txt').read_text().split())),witness=w))
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams,'identities':ids},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_square_flags_excluded.py').read_text();head=src[:src.index('def Sb(')].replace('scalar_quarter_one_point_curvilinear_net_square_flags_excluded',slug)
models='''def graph(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,c*d+v*a*a+w*a*b,b*c+d*d+x*a*a+y*a*b]
models={'C_cd_B1T2':(graph(0,1,1,0,0,0),4,2,-4*s.I),'C_cd_B1T3':(graph(0,1,0,0,1,0),5,2,(-1-s.I)/2),'C_cd_B2T1':(graph(1,0,0,1,0,0),7,3,-3*s.I/32),'C_cd_B2T3':(graph(0,0,0,1,1,0),7,1,s.Rational(1,4))};assert len(proof['families'])==4;identity_count=0;pf_counts={};hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('# The normalized graph cover')]
i=body.index(" if name in ['C_sd_000'");j=body.index(" if 'pf'not in rec:",i);body=body[:i]+body[j:]
i=body.index(" if name=='C_sd_010':")
body=body[:i]+''' if name=='C_cd_B2T1':
  sub={vv[2]:0,vv[4]:0,vv[6]:0,vv[5]:-2*vv[1]};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);hh=[s.expand(h.subs(sub,simultaneous=True))for h in hs]
  assert hh==[0,-36*vv[1]*vv[3]**2,0,0,0,0]
  assert all(FF[k,j]==0 for j in [3,5]for k in range(16)if k not in [2,8])
  assert s.expand(FF[[2,8],[3,5]].det()-8*s.I*vv[3]**2)==0
 elif name=='C_cd_B1T2':assert hs==[0,vv[1]**2*vv[3],-vv[1]**2*vv[2],0,0,0]
 else:assert name=='C_cd_B2T3'
assert identity_count==17 and len(hzero)==1 and set(checked)==set(models)
'''
tail=Path('work/351_verifier_tail.txt').read_text();Path('code/verify_'+slug+'.py').write_text(head+models+body+tail)
