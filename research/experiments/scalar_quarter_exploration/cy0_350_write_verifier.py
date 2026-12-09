from pathlib import Path
import json
slug='scalar_quarter_one_point_curvilinear_net_square_flags_excluded'
names=['C_sb_100','C_sb_110','C_sb_001','C_sb_010','C_sb_000','C_sd_100','C_sd_010','C_sd_110','C_sd_000','C_sd_001','C_sc_u1','C_sc_w1','C_sc_v1','C_sc_x1','C_sc_zero','C_sc_w1_0','C_sc_w1_4'];fams=[];ids=[]
for name in names:
 r=json.loads(Path('work/350_'+name+'_full.json').read_text());r['name']=name
 if name in ['C_sb_100','C_sb_110','C_sb_001','C_sd_010','C_sc_w1','C_sc_w1_4']:r['pf']=json.loads(Path('work/350_'+name+'_pf.json').read_text())
 fams.append(r)
for name,exps in [('C_sb_100',[2]*6),('C_sb_110',[2]*6),('C_sb_001',[2]*6),('C_sc_w1_4',[2,3,2,2,2,2]),('C_sd_010',[2]*6+[1,1])]:
 tag='force'if name=='C_sd_010'else'nil';w=[]
 for line in Path('work/350_'+name+'_'+tag+'_witness.txt').read_text().splitlines():
  j,k,p=line.split('|',2);w.append([int(j)-1,int(k)-1,p])
 bases=['H1','H4','H5','H6','H3','xi2*H2','xi4*H2','xi6*H2']if tag=='force'else['H'+str(j)for j in range(1,7)]
 ids.append(dict(family=name,bases=bases,exponents=exps,witness=w))
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams,'identities':ids},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_plane_pencil_excluded.py').read_text();head=src[:src.index('models={')].replace('scalar_quarter_one_point_plane_pencil_excluded',slug)
models='''def Sb(v,w,x):return[a*a,a*b,c*c+v*a*d,c*d+w*a*c+x*a*d,b*c+d*d]
def Sd(u,w,y):return[a*a,a*d,c*c+u*a*b,c*d+w*a*b,b*c+d*d+y*a*b]
def Sc(u,v,w,x):return[a*a,a*c,c*c+u*a*b+v*a*d,c*d+w*a*b+x*a*d,b*c+d*d]
models={
'C_sb_100':(Sb(1,0,0),4,9,36),'C_sb_110':(Sb(1,1,0),4,27,36),
'C_sb_001':(Sb(0,0,1),4,6,-96),'C_sb_010':(Sb(0,1,0),4,6,-96*s.I),'C_sb_000':(Sb(0,0,0),4,6,-96),
'C_sd_100':(Sd(1,0,0),5,4,4+4*s.I),'C_sd_010':(Sd(0,1,0),7,3,s.Rational(3,4)),
'C_sd_110':(Sd(1,1,0),4,2,-16),'C_sd_000':(Sd(0,0,0),7,6,-3-3*s.I),'C_sd_001':(Sd(0,0,1),7,3,(3+3*s.I)/2),
'C_sc_u1':(Sc(1,0,0,0),5,6,12+12*s.I),'C_sc_w1':(Sc(0,t,1,0),7,-4*t*(t-4)**2,t*(t-4)*(t+1)**3),
'C_sc_v1':(Sc(0,1,0,0),7,4,1+s.I),'C_sc_x1':(Sc(0,0,0,1),10,6,(3+3*s.I)/8),
'C_sc_zero':(Sc(0,0,0,0),10,12,-s.Rational(3,2)),
'C_sc_w1_0':(Sc(0,0,1,0),7,4,8),'C_sc_w1_4':(Sc(0,4,1,0),7,2,-1000*s.I)
};assert len(proof['families'])==17;identity_count=0;pf_counts={};hzero=[];checked=[];geometry=[];squares=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('# Plane-pencil transformations')]
body=body.replace("tail=name.removeprefix('one_pencil_');",'tail=name;')
start=body.index(" if tail=='C_cd00':");end=body.index(" pfrec=rec['pf'];",start)
body=body[:start]+''' if name in ['C_sd_000','C_sd_001','C_sc_v1','C_sc_x1','C_sc_zero']:
  geometry.append(name);continue
 if name in ['C_sb_010','C_sb_000']:
  F=Z*phaseinv*C0;assert F[:,1]==2*s.I*z[0]*tensor_quad(a*a)
  assert all(h.subs(z[0],0)==0 for h in HH);squares.append(name);continue
 if name=='C_sd_110':
  F=Z*phaseinv*C0;assert F[:,8]==-2*z[2]*tensor_quad(a*a) and F[:,9]==4*z[3]*tensor_quad(a*a)
  assert all(h.subs({z[2]:0,z[3]:0})==0 for h in HH);squares.append(name);continue
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
'''+body[end:]
start=body.index(' for ident in ')
body=body[:start]+''' for ident in [j for j in proof['identities']if j['family']==name]:
  local={'H'+str(j+1):H[j].as_expr()for j in range(6)};bases=[rr.from_expr(s.sympify(e,locals=local))for e in ident['bases']];targets=[v**e for v,e in zip(bases,ident['exponents'])];actual=[rr.zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',name,len(targets),flush=True)
 if name=='C_sd_010':
  sub={vv[2]:0,vv[4]:0,vv[6]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
  assert s.expand(hs[1].subs(sub)-vv[3]**3)==0 and FF[:,4]==2*vv[3]*tensor_quad(a*a);squares.append(name)
 elif name=='C_sc_w1':
  assert F[:,9]==4*t*vv[6]*tensor_quad(a*a)/3
  assert (F[:,4].subs(vv[6],0)+2*t*(vv[3]+3*vv[5])*tensor_quad(a*a)).applyfunc(s.expand)==s.zeros(16,1)
  assert all(s.expand(h.subs({vv[6]:0,vv[3]:-3*vv[5]},simultaneous=True))==0 for h in hs);squares.append(name)
 else:assert name in ['C_sb_100','C_sb_110','C_sb_001','C_sc_w1_4']
assert identity_count==32 and len(hzero)==3 and len(geometry)==5 and len(squares)==5 and set(checked)==set(models)
'''
tail=Path('work/350_verifier_tail.txt').read_text();Path('code/verify_'+slug+'.py').write_text(head+models+body+tail)
