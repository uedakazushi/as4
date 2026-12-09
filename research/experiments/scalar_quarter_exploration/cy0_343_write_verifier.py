from pathlib import Path
src=Path('code/verify_scalar_quarter_two_point_third_net_transverse_bc_flag_excluded.py').read_text()
head=src.split('J=v*v+v+x;models=')[0].replace('scalar_quarter_two_point_third_net_transverse_bc_flag_excluded','scalar_quarter_one_point_plane_pencil_excluded')
head=head[:head.index('def Vbc(')]
models='''models={
 'C_outside10':([a*b,a*c,a*d,c*c+a*a,d*d],7,1,(1+s.I)/2),
 'C_outside11':([a*b,a*c,a*d,c*c+a*a,d*d+a*a],7,1,(-1+s.I)/2),
 'T_outside10':([a*b,a*c,a*d,c*c+a*a,b*c+d*d],7,4,s.I/8),
 'T_outside01':([a*b,a*c,a*d,c*c,b*c+d*d+a*a],7,1,-s.Rational(1,4)),
 'C_cd00':([a*a,a*c,a*d,c*c,d*d],10,1,-2+2*s.I),
 'C_cd10':([a*a,a*c,a*d,c*c+a*b,d*d],10,12,s.Rational(3,2)),
 'C_cd11':([a*a,a*c,a*d,c*c+a*b,d*d+a*b],10,36,-9*s.I/4),
 'C_bc0':([a*a,a*b,a*c,c*c,d*d],7,1,8+8*s.I),
 'C_bc1':([a*a,a*b,a*c,c*c+a*d,d*d],7,12,-12+12*s.I),
 'C_bcd':([a*a,a*b,a*(c+d),c*c,d*d],7,1,-8-8*s.I),
 'T_cd0':([a*a,a*c,a*d,c*c,b*c+d*d],10,2,(1+s.I)/8),
 'T_cd1':([a*a,a*c,a*d,c*c+a*b,b*c+d*d],10,16,s.Rational(1,8)),
 'T_bc0':([a*a,a*b,a*c,c*c,b*c+d*d],7,1,4),
 'T_bc1':([a*a,a*b,a*c,c*c+a*d,b*c+d*d],7,12,6*s.I),
 'T_bd':([a*a,a*b,a*d,c*c,b*c+d*d],7,2,1)
};assert len(proof['families'])==15;identity_count=0;pf_counts={};hzero=[];checked=[]
'''
body='for rec,'+src.split('for rec,',1)[1].split('# Full six-parameter graph,')[0]
body=body.replace("for rec,(tail,U,pars,n,kdet,mdet)in zip(proof['families'],models):\n name='N3_sf_bc_'+tail;", "for rec in proof['families']:\n name=rec['name'];tail=name.removeprefix('one_pencil_');U,n,kdet,mdet=models[tail];pars=[t];checked.append(tail);")
body=body.replace("if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue", "if tail=='C_cd00':\n  assert all(s.diff(q,b)==0 for q in U);print('PROPER_VARIABLE_SUPPORT_EXCLUDED',name,flush=True);continue\n if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue")
start=body.index(' targets=[h*h for h in H]')
body=body[:start]+''' for ident in [j for j in proof['identities']if j['family']==name]:
  extra=[rr.from_expr(s.sympify(v))for v in ident['extra']];generators=P+extra;gs=[rr.from_expr(s.sympify(v))for v in ident['g']]or[rr.one];bases=[g*h for g in gs for h in H];assert len(bases)==len(ident['exponents']);targets=[v**e for v,e in zip(bases,ident['exponents'])];actual=[rr.zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(generators)and 0<=k<len(targets);actual[k]+=generators[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',ident['name'],len(targets),flush=True)
 if tail=='C_cd10':
  sub={vv[6]:0,vv[8]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);assert FF[:,5]==vv[2]*tensor_quad(a*a)/2
  # The additional six identities in I+(xi6,xi8,xi2) force xi2!=0 when H!=0.
 elif tail=='C_cd11':
  sub={vv[5]:0,vv[6]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);assert FF[:,5]==(vv[2]+vv[4])*tensor_quad(a*a)/2
  assert all(s.expand(h.subs(sub,simultaneous=True).subs(vv[4],-vv[2]))==0 for h in hs)
 elif tail=='T_cd0':
  sub={vv[7]:0,vv[8]:0,vv[9]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);assert FF[:,4]==2*vv[5]*tensor_quad(a*a)
  assert all(s.expand(h.subs(sub,simultaneous=True).subs(vv[5],0))==0 for h in hs)
 else:assert tail=='T_cd1'
assert identity_count==54 and len(hzero)==10 and set(checked)==set(models)
'''
tail='''# Plane-pencil transformations and the complete plane-flag cover.
B,C,D,X,Z,rr0,ss0,tt0,al,ga,de=s.symbols('B C D X Z rr0 ss0 tt0 al ga de',nonzero=True)
normal=s.Matrix([rr0,ss0,tt0]);LC=s.Matrix([[B,0,0],[X,C,0],[Z,0,D]]);dual=LC.T.inv()*normal
assert(dual-s.Matrix([rr0/B-X*ss0/(B*C)-Z*tt0/(B*D),ss0/C,tt0/D])).applyfunc(s.cancel)==s.zeros(3,1)
# C: s=t=0; one nonzero coordinate; two nonzero coordinates, with c,d exchange allowed.
assert(dual.subs({B:1,C:1,D:1,X:rr0/ss0,Z:0},simultaneous=True)-s.Matrix([0,ss0,tt0])).applyfunc(s.cancel)==s.zeros(3,1)
assert(dual.subs({B:1,C:1,D:1,ss0:0,X:0,Z:rr0/tt0},simultaneous=True)-s.Matrix([0,0,tt0])).applyfunc(s.cancel)==s.zeros(3,1)
LT=s.Matrix([[D*D/C,0,0],[Z,C,X],[-2*D*X/C,0,D]]);assert s.cancel(LT.det()-D**3)==0
sub={b:D*D*b/C-2*D*X*d/C+Z*c,c:C*c,d:D*d+X*c}
assert s.expand((c*c).subs(sub,simultaneous=True)-C*C*c*c)==0
assert s.expand((b*c+d*d).subs(sub,simultaneous=True)-D*D*(b*c+d*d)-(C*Z+X*X)*c*c)==0
dualT=(LT.T.inv()*normal).applyfunc(s.cancel)
assert(dualT.subs({C:1,D:1,X:tt0/ss0,Z:rr0/ss0},simultaneous=True)-s.Matrix([0,ss0,0])).applyfunc(s.cancel)==s.zeros(3,1)
assert(dualT.subs({C:1,D:1,ss0:0,X:-rr0/(2*tt0),Z:0},simultaneous=True)-s.Matrix([0,0,tt0])).applyfunc(s.cancel)==s.zeros(3,1)
assert dualT.subs({ss0:0,tt0:0})==s.Matrix([C*rr0/D**2,0,0])
def Ccd(u,v):return[a*a,a*c,a*d,c*c+u*a*b,d*d+v*a*b]
def Cbc(u,v):return[a*a,a*b,a*c,c*c+u*a*d,d*d+v*a*d]
def Cbcd(u,v):return[a*a,a*b,a*(c+d),c*c+u*a*d,d*d+v*a*d]
def Tcd(u,v):return[a*a,a*c,a*d,c*c+u*a*b,b*c+d*d+v*a*b]
def Tbc(u,v):return[a*a,a*b,a*c,c*c+u*a*d,b*c+d*d+v*a*d]
def Tbd(u,v):return[a*a,a*b,a*d,c*c+u*a*c,b*c+d*d+v*a*c]
def space(source,target,change):
 A=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(change,simultaneous=True)))for q in source]);B=s.Matrix.hstack(*map(tensor_quad,target));rows=list(B.subs({u:0,v:0,t:0,x:0,y:0}).T.rref()[1]);dd=s.factor(B[rows,:].det());assert dd!=0 and not dd.free_symbols;T=(B[rows,:].inv()*A[rows,:]).applyfunc(s.cancel);assert(B*T-A).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return T
assert space(Cbc(u,v),Cbc(u,0),{d:d-v*a/2}).det()==1
assert space(Cbcd(u,v),Cbcd(0,0),{c:c+u*a/2,d:d-v*a/2}).det()==1
assert space(Tcd(u,v),Tcd(u,0),{c:c-v*a}).det()==1
assert space(Tbc(u,v),Tbc(u,0),{d:d-v*a/2}).det()==1
assert space(Tbd(u,v),Tbd(0,0),{c:c-u*a/2,b:b-v*a}).det()==1
for f in [Cbc,Tcd,Tbc]:
 T=space(f(u,0),f(1,0),{a:a/u});assert s.cancel(T.det())!=0
space(Ccd(ga*ga,de*de),Ccd(1,1),{c:ga*c,d:de*d});space(Ccd(ga*ga,0),Ccd(1,0),{c:ga*c});space(Ccd(0,u),Ccd(u,0),{c:d,d:c})
def outside(typ,t,v):return[a*b,a*c,a*d,c*c+t*a*a,(d*d if typ=='C'else b*c+d*d)+v*a*a]
assert space(outside('T',t,v),outside('T',t,v-Z*t),{b:b+Z*c}).det()==1
space(outside('C',ga*ga,de*de),outside('C',1,1),{c:ga*c,d:de*d});space(outside('C',ga*ga,0),outside('C',1,0),{c:ga*c});space(outside('C',0,t),outside('C',t,0),{c:d,d:c})
space(outside('T',ga*ga,0),outside('T',1,0),{c:ga*c,b:b/ga});space(outside('T',0,de*de),outside('T',0,1),{d:de*d,b:de*de*b})
for typ in ['C','T']:assert [q.subs({a:1,b:0,c:0,d:0},simultaneous=True)for q in outside(typ,0,0)]==[0]*5
# The two plane pencils have precisely the b-point, each of length four.
for qs,expected in [([c*c,d*d],[c*c,d*d]),([c*c,b*c+d*d],[c+d*d,d**4])]:
 gb=s.groebner([q.subs(b,1)for q in qs],c,d);assert[p.as_expr()for p in gb.polys]==expected
for qs in [[c*c,d*d],[c*c,b*c+d*d]]:assert not any(q.has(b)for q in [s.expand(v.subs(b,0))for v in qs])
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite base with exactly one support point,and a support plane with restriction dimension two.','conclusion':'All such objects are excluded;intersection dimension three is impossible.','full_kernel_count':15,'polynomial_identity_count':54,'exclusions':'Ten H-zero kernels;one proper-variable-support model;one all-H-nilpotent model;three forced actual-square models.','coverage':'Two plane-pencil normal forms;all three square-containing plane flags for each;all full graph coefficients;all normalized zero/nonzero cases.','limitations':['The plane-pencil local classification uses the written complete-intersection argument.','Other one-support plane restriction dimensions remain incomplete.','Independent audit, novelty search and global classification remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: finite one-support plane pencils excluded')
'''
Path('code/verify_scalar_quarter_one_point_plane_pencil_excluded.py').write_text(head+models+body+tail)
