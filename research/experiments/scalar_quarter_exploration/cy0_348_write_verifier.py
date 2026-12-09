from pathlib import Path
import json
slug='scalar_quarter_one_point_fat_net_transverse_cd_excluded'
names=['fat_free_cd_square_axis','fat_free_cd_square_other','fat_free_cd_nonsquare_axis','fat_free_cd_nonsquare_other'];fams=[];ids=[]
for name in names:
 r=json.loads(Path('work/348_'+name+'_full.json').read_text());r['name']=name;r['pf']=json.loads(Path('work/348_'+name+'_pf.json').read_text());fams.append(r)
for tag,gs in [('square_axis_force',['xi1','xi5']),('square_other_nil',[]),('nonsquare_axis_force',['xi0','xi4','2*xi2-xi5']),('nonsquare_other_force',['xi3','xi5'])]:
 fam='fat_free_cd_'+tag.rsplit('_',1)[0];w=[]
 for line in Path('work/348_'+tag+'_witness.txt').read_text().splitlines():
  j,k,p=line.split('|',2);w.append([int(j)-1,int(k)-1,p])
 ids.append(dict(name=tag,family=fam,g=gs,extra=[],exponents=[int(v)for v in Path('work/348_'+tag+'_exponents.txt').read_text().split()],witness=w))
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams,'identities':ids},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_plane_pencil_excluded.py').read_text();head=src[:src.index('models={')].replace('scalar_quarter_one_point_plane_pencil_excluded',slug)
head+='from exact_gaussian_hilbert import GaussianField\nfrom exact_multivariate_hilbert import hilbert\n'
models="""models={
 'fat_free_cd_square_axis':([a*c,a*d,c*c,c*d+a*b,d*d+a*a],7,1,(1+s.I)/2),
 'fat_free_cd_square_other':([a*c,a*d,c*c,c*d+a*a,d*d+a*b],7,2,(-1+s.I)/2),
 'fat_free_cd_nonsquare_axis':([a*c,a*d,c*c+a*b,c*d,d*d+a*a],7,2,(1+s.I)/8),
 'fat_free_cd_nonsquare_other':([a*c,a*d,c*c+a*b,c*d,d*d+a*a+a*b],7,4,-(1+s.I)/16)
};assert len(proof['families'])==4;identity_count=0;pf_counts={};hzero=[];checked=[];hilbert_bounds={}
"""
body=src[src.index("for rec in proof['families']:"):src.index('# Plane-pencil transformations')]
body=body.replace("tail=name.removeprefix('one_pencil_');",'tail=name;')
start=body.index(" if tail=='C_cd00':");end=body.index(" if 'pf'not in rec:",start);body=body[:start]+body[end:]
start=body.index(" if tail=='C_cd10':")
body=body[:start]+''' if tail=='fat_free_cd_square_axis':
  sub={vv[1]:0,vv[5]:0};hh=[s.factor(h.subs(sub))for h in hs];assert hh==[vv[3]*vv[6]**2,-2*vv[0]*vv[6]**2,-vv[4]*vv[6]**2,0,0,-2*vv[3]*vv[6]**2]
  target=2*vv[6]**2*(vv[0]*vv[6]+vv[2]*vv[3]);assert s.expand(target)in [s.expand(s.sympify(p).subs(sub))for p in pfrec['pfaffians']]
  p,q,r=s.symbols('p q r');sub.update({vv[6]:1,vv[0]:-p*q,vv[2]:p,vv[3]:q,vv[4]:r});FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
  field=GaussianField([p,q,r]);rels=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(FF[:,j])if v]for j in range(11)];dims=hilbert(rels,field,5)[0];assert dims==[1,4,10,20,35,62];hilbert_bounds[tail]=dims
 elif tail=='fat_free_cd_nonsquare_axis':
  sub={vv[0]:0,vv[4]:0,vv[2]:vv[5]/2};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
  hh=[s.factor(h.subs(sub,simultaneous=True))for h in hs];assert all(s.expand(h.subs(vv[5],0))==0 for h in hh)
  assert all(FF[k,j]==0 for j in [2,5]for k in range(16)if k not in [3,12])
  assert s.expand(FF[[3,12],[2,5]].det()-2*s.I*vv[5]**2)==0
 elif tail=='fat_free_cd_nonsquare_other':
  sub={vv[3]:0,vv[5]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);hh=[s.factor(h.subs(sub))for h in hs]
  assert all(s.expand(h.subs({vv[0]:0,vv[1]:0}))==0 for h in hh)
  aa=s.Matrix([1,0,0,0]);ell=s.Matrix([0,0,vv[0],vv[1]]);av=s.kronecker_product(aa,ell);va=s.kronecker_product(ell,aa)
  assert FF[:,4]+FF[:,2]==2*(1-s.I)*av+2*(1+s.I)*va
  assert FF[:,5]==-(1+s.I)*av-(1-s.I)*va
  assert s.det(s.Matrix([[2*(1-s.I),2*(1+s.I)],[-(1+s.I),-(1-s.I)]]))==8*s.I
 else:assert tail=='fat_free_cd_square_other'
assert identity_count==48 and not hzero and set(checked)==set(models)
'''
tail=Path('work/348_verifier_tail.txt').read_text();Path('code/verify_'+slug+'.py').write_text(head+models+body+tail)
