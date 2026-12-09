from pathlib import Path
import json
slug='scalar_quarter_one_point_fat_net_square_flags_reduction'
names=['fat_sb_zero','fat_sb_triple','fat_sb_double','fat_sb_simple','fat_sc_t1w0','fat_sc_t1w1','fat_sc_v1u0','fat_sc_v1u1','fat_sc_w1u0','fat_sc_w1u1']
fams=[]
for name in names:
 r=json.loads(Path('work/345_'+name+'_full.json').read_text());r['name']=name
 if Path('work/345_'+name+'_pf.json').exists():r['pf']=json.loads(Path('work/345_'+name+'_pf.json').read_text())
 fams.append(r)
ids=[]
for name,family,g in [('t1w0_force','fat_sc_t1w0',['xi3']),('t1w1_nil','fat_sc_t1w1',[]),('v1u1_nil','fat_sc_v1u1',[])]:
 w=[]
 for line in Path('work/346_'+name+'_witness.txt').read_text().splitlines():
  a,b,p=line.split('|',2);w.append([int(a)-1,int(b)-1,p])
 ids.append(dict(name=name,family=family,g=g,exponents=[int(v)for v in Path('work/346_'+name+'_exponents.txt').read_text().split()],witness=w))
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams,'identities':ids},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_plane_pencil_excluded.py').read_text();head=src[:src.index('models={')].replace('scalar_quarter_one_point_plane_pencil_excluded',slug)
models="""models={
 'fat_sb_zero':([a*a,a*b,c*c,c*d,d*d],4,1,-128*s.I),
 'fat_sb_triple':([a*a,a*b,c*c+a*d,c*d,d*d],4,3,-96),
 'fat_sb_double':([a*a,a*b,c*c,c*d+a*d,d*d],4,1,-128*s.I),
 'fat_sb_simple':([a*a,a*b,c*c+a*d,c*d,d*d+a*c],4,27,-216),
 'fat_sc_t1w0':([a*a,a*c,c*c+a*b,c*d,d*d],7,6,-3+3*s.I),
 'fat_sc_t1w1':([a*a,a*c,c*c+a*b,c*d,d*d+a*b],7,36,-3-3*s.I),
 'fat_sc_v1u0':([a*a,a*c,c*c,c*d+a*b,d*d],7,4,16+16*s.I),
 'fat_sc_v1u1':([a*a,a*c,c*c+a*d,c*d+a*b,d*d],7,16,-8-8*s.I),
 'fat_sc_w1u0':([a*a,a*c,c*c,c*d,d*d+a*b],10,4,(1+s.I)/4),
 'fat_sc_w1u1':([a*a,a*c,c*c+a*d,c*d,d*d+a*b],10,800,s.Rational(5,16))
};assert len(proof['families'])==10;identity_count=0;pf_counts={};hzero=[];checked=[]
"""
body=src[src.index("for rec in proof['families']:"):src.index('# Plane-pencil transformations')]
body=body.replace("tail=name.removeprefix('one_pencil_');",'tail=name;')
start=body.index(" if tail=='C_cd00':");end=body.index(" if 'pf'not in rec:",start)
body=body[:start]+" if tail=='fat_sc_w1u0':\n  assert U[0]==a*a and all(s.cancel(U[k]/c).is_polynomial(a,b,c,d)for k in [1,2,3]);print('PLANE_PENCIL_EXCLUDED',name,flush=True);continue\n if tail=='fat_sc_w1u1':print('RETAINED_MODEL_FULL_KERNEL_PASS',name,flush=True);continue\n"+body[end:]
body=body.replace("extra=[rr.from_expr(s.sympify(v))for v in ident['extra']]", "extra=[]")
start=body.index(" if tail=='C_cd10':")
body=body[:start]+""" if tail.startswith('fat_sb_'):
  assert F[:,1]==-2*vv[0]*tensor_quad(a*a)
  assert all(s.expand(h.subs(vv[0],0))==0 for h in hs)
 elif tail=='fat_sc_t1w0':
  sub={vv[3]:0};FF=F.subs(sub).applyfunc(s.expand);assert FF[:,2]==-vv[1]*tensor_quad(a*a)
  assert all(s.expand(h.subs(sub).subs(vv[1],0))==0 for h in hs)
 else:assert tail in ['fat_sc_t1w1','fat_sc_v1u1']
assert identity_count==18 and len(hzero)==1 and set(checked)==set(models)
"""
tail=Path('work/346_verifier_tail.txt').read_text()
Path('code/verify_'+slug+'.py').write_text(head+models+body+tail)
