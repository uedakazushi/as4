from pathlib import Path
import json,gzip
slug='scalar_quarter_one_point_edim2_length5_excluded'
r=json.loads(Path('work/343_one_AG_edim2_full.json').read_text());r['name']='one_AG_edim2';r['pf']=json.loads(Path('work/343_one_AG_edim2_pf.json').read_text());ids=[]
for name in ['global_nil','ac_chart','ad_hom']:
 w=[]
 for line in Path('work/347_'+name+'_witness.txt').read_text().splitlines():
  j,k,p=line.split('|',2);j=int(j)-1;k=int(k)-1
  if name=='ac_chart':
   if k==0:continue
   k-=1
  w.append([j,k,p])
 ids.append({'name':name,'witness':w})
Path('research_inputs/'+slug+'_witness.json.gz').write_bytes(gzip.compress(json.dumps({'families':[r],'identities':ids},separators=(',',':')).encode(),mtime=0))
src=Path('code/verify_scalar_quarter_one_point_curvilinear5_embedding_excluded.py').read_text();head=src[:src.index('models=')].replace('scalar_quarter_one_point_curvilinear5_embedding_excluded',slug)
head=head.replace('"""Exclude the one-point length-five embedding (a,b,c,d)=(t²,1,t,t³)."""','"""Exclude the one-point Gorenstein length-five edim-two embedding using its two commutator orbits."""')
body=src[src.index('for rec,'):src.index(" assert rec['exponents']")]
models="models=[('one_AG_edim2',[a*a,a*d,c*d,c*c-a*b,d*d-a*c],[t],10,800,5*s.I/16)];assert len(proof['families'])==1;identity_count=0;pf_counts={};hzero=[]\n"
body+=''' for ident in proof['identities']:
  tag=ident['name']
  if tag=='global_nil':generators=P;targets=[H[0]**2,H[3]**2,H[4]**2,H[5]**3]
  elif tag=='ac_chart':generators=P+[H[k]-(one if k==1 else zero)for k in range(6)];targets=[fp(vv[k])for k in [4,6,7,8]]
  else:
   assert tag=='ad_hom';generators=P+[H[k]for k in [0,1,3,4,5]];targets=[(fp(g)*H[2])**2 for g in [vv[6],vv[8],2*vv[4]+vv[7]]]
  actual=[zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(generators)and 0<=k<len(targets);actual[k]=actual[k]+generators[j]*fp(e)
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',tag,len(targets),flush=True)
 F=Z*phaseinv*C;hs=[s.sympify(h)for h in pfrec['H']]
 # ac: four vanishing coordinates suffice; xi3 is not needed.
 sub={vv[k]:0 for k in [4,6,7,8]};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
 assert FF[:,3]==vv[2]*tensor_quad(a*a)
 assert s.expand(hs[1].subs(sub)+50*vv[2]**2*(vv[2]+vv[9]))==0
 # ad: three forced linear conditions, then exclude xi7=0 by a Pfaffian.
 sub={vv[6]:0,vv[8]:0,vv[4]:-vv[7]/2};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
 assert FF[:,3]+s.I*vv[7]*K[2]==tensor_quad(vv[2]*a*a+2*vv[7]*a*d)
 hz=[s.factor(h.subs(sub,simultaneous=True).subs(vv[7],0))for h in hs]
 assert hz[1]==-50*vv[2]**2*(vv[2]+vv[9]) and hz[2]==-25*vv[2]**2*vv[3]
 target=125*vv[2]**2*(vv[2]**2+8*vv[2]*vv[9]+8*vv[9]**2)
 ps=[s.expand(s.sympify(p).subs(sub,simultaneous=True).subs(vv[7],0))for p in pfrec['pfaffians']]
 assert s.expand(target)in ps and s.expand(target.subs(vv[9],-vv[2]))==125*vv[2]**4
 # Actual commutator and the symmetric column give a two-cycle for xi7!=0.
 e0=s.Matrix([1,0,0,0]);ed=s.Matrix([vv[2]/(2*vv[7]),0,0,1]);Q=FF[:,3]+s.I*vv[7]*K[2]
 assert(s.kronecker_product(e0,ed)-Q/(2*vv[7])-K[2]/2).applyfunc(s.cancel)==s.zeros(16,1)
 assert(s.kronecker_product(ed,e0)-Q/(2*vv[7])+K[2]/2).applyfunc(s.cancel)==s.zeros(16,1)
assert identity_count==11
'''
tail='''# Stabilizer shear acts transitively on the nonzero-ac commutator directions.
L,r0,s0=s.symbols('L r0 s0');change={a:a,b:b+L*L*c,c:c+L*d,d:d-L*a};U=models[0][1];B=s.Matrix.hstack(*map(tensor_quad,U));A=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(change,simultaneous=True)))for q in U]);rows=list(B.T.rref()[1]);T=(B[rows,:].inv()*A[rows,:]).applyfunc(s.expand);assert B*T==A and T.det()==1
G=s.Matrix([[s.Poly(change[y],*Y).coeff_monomial(x)for y in Y]for x in Y]);assert G.det()==1
assert(s.kronecker_product(G,G)*(r0*K[1]+s0*K[2])-r0*K[1]-(r0*L+s0)*K[2]).applyfunc(s.expand)==s.zeros(16,1)
assert s.cancel((r0*L+s0).subs(L,-s0/r0))==0
# The two commutator orbits are ac (r0!=0) and ad (r0=0,s0!=0).
# A nonzero H_ac can be normalized to 1 by scaling the top tensor over the algebraically closed field.
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,U=<a²,ad,cd,c²-ab,d²-ac>.','conclusion':'All AS candidates are excluded. Together with the preceding reduction, both square-containing flags of the fat3 plane net are excluded.','full_kernel_count':1,'kernel_dimension':10,'pfaffian_count':140,'polynomial_identity_count':11,'identity_groups':{'global_nil':4,'ac_normalized_chart':4,'ad_homogeneous_chart':3},'coverage':'The full stabilizer shear covers both possible commutator directions; all nonzero and zero coordinate boundaries are handled.','limitations':['Other one-support plane nets and square-free fat-net flags remain incomplete.','Independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: edim-two length-five model excluded in both commutator orbits')
'''
Path('code/verify_'+slug+'.py').write_text(head+models+body+tail)
