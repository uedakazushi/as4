from pathlib import Path
import json
slug='scalar_quarter_one_point_mixed_axis_net_generic_square_flags_excluded';names=['L0','L000','L001','L000_km1','L001_km1','L0_t0','L0_t0_km1','L1_t1','L1_t1_km1','L0_hyp','L1_hyp'];fams=[]
for name in names:
 r=json.load(open('work/361_D1_sq_'+name+'_full.json'));r['name']='D1_sq_'+name;p=Path('work/361_D1_sq_'+name+'_pf.json')
 if p.exists():r['pf']=json.loads(p.read_text())
 fams.append(r)
zero=json.load(open('work/366_zero_uw_identities.json'));ident=[i for i in zero if i['family']=='D1_sq_L000']+json.load(open('work/366_zero_uw_alternate_identities.json'))+json.load(open('work/366_L1t1_identities.json'))
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(dict(families=fams,identities=ident),indent=2)+'\n')
base=Path('code/verify_scalar_quarter_one_point_double_axis_net_transverse_bd_excluded.py').read_text();head=base[:base.index('modeldata=[]')].replace('scalar_quarter_one_point_double_axis_net_transverse_bd_excluded',slug)
head+='''from verify_scalar_large_commutators import INDEX,WORDS
k=s.Symbol('k');perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];phinv=[s.Integer(1)]*5+[s.I]*6;colphase=s.diag(*[phinv[j]*phinv[l]for j,l in ij])
def constraint_minor(M,rec,pars,expected,n):
 if 'real_constraint_rows'in rec:
  Mp=M*colphase;bar=Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));RR=((Mp+bar)/2).applyfunc(s.expand);assert(Mp-RR+s.I*RR[perm,:]).applyfunc(s.expand)==s.zeros(256,55);rows,cols=rec['real_constraint_rows'],rec['real_constraint_cols'];assert len(rows)==len(cols)==55-n;val=ordered_det(RR[rows,cols],pars);assert s.expand(val-expected)==0
 else:minor(M,rec,pars,expected,n)
'''
models='''def L(k,u,w,y):return[a*a,a*(c+k*d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b]
def Hyp(k,e):return[a*a,a*(c+k*d),c*c+a*b,k*d*d-a*b,b*(c+d)+e*a*b]
modeldata=[('D1_sq_L0',L(k,1,t,0)),('D1_sq_L000',L(k,0,0,0)),('D1_sq_L001',L(k,0,0,1)),('D1_sq_L000_km1',L(-1,0,0,0)),('D1_sq_L001_km1',L(-1,0,0,1)),('D1_sq_L0_t0',L(k,1,0,0)),('D1_sq_L0_t0_km1',L(-1,1,0,0)),('D1_sq_L1_t1',L(k,1,1,1)),('D1_sq_L1_t1_km1',L(-1,1,1,1)),('D1_sq_L0_hyp',Hyp(k,0)),('D1_sq_L1_hyp',Hyp(k,1))]
'''
meta={r['name']:(len(r['N']),r['kernel_determinant'],r.get('real_constraint_determinant',r.get('constraint_determinant')))for r in fams};models+='metadata='+repr(meta)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==11
identity_count=0;pf_counts={};hzero=[];checked=[]
'''
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded.py').read_text();body=src[src.index("for rec in proof['families']:"):src.index('t,u,v,w,x,y,X,Z,A,C,D=s.symbols',src.index("for rec in proof['families']:"))];a=body.index('assert identity_count==29');body=body[:a];body=body.replace('pars=[t];checked','pars=[k,t];checked').replace('minor(M,rec,pars,mdet,n)','constraint_minor(M,rec,pars,mdet,n)')
body=body.replace("targets=[v**e for v,e in zip(bases,ident['exponents'])]","targets=[rr.from_expr(s.sympify(m))*v**e for v,e,m in zip(bases,ident['exponents'],ident['multipliers'])]")
body=body.replace('for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val','for val,(j,l)in zip(N.T*s.Matrix(z),ij):T[j,l]=val;T[l,j]=-val').replace("for j,k,e in ident['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=","for j,col,e in ident['witness']:assert 0<=j<len(P)and 0<=col<len(targets);actual[col]+=")
body+='''assert identity_count==12 and len(hzero)==8 and set(checked)==set(models)
for i in proof['identities']:
 for m in i['multipliers']:
  for f,e in s.factor_list(s.sympify(m),k)[1]:assert f in [k,k-1]
# The entire L0(t=1) line changes plane to the already excluded curvilinear net.
U=L(k,1,1,0);P=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs(c,-d)))for f in U]);Q=s.Matrix.hstack(*map(tensor_quad,[a*a,a*d,d*d+a*b]));TT=s.Matrix([[1,0,0,0,0],[0,k-1,0,0,0],[0,0,1,1,0]]);assert Q*TT==P and TT[:,[0,1,2]].det()==k-1
for e in [0,1]:
 P=s.Matrix.hstack(*map(tensor_quad,Hyp(k,e)));Q=s.Matrix.hstack(*map(tensor_quad,L(k,1,-1/k,e)));assert(P-Q*s.diag(1,1,1,k,1)).applyfunc(s.cancel)==s.zeros(16,5)
# L1 and the two u=0,w=1 charts are covered by the previously verified real-constraint proposition.
previous=json.loads((ROOT/'certificates/scalar_quarter_real_cyclic_constraints_certificate.json').read_text());assert previous['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,D1 plane net,square flag ell=c+kd,k!=0,1.','new_full_kernel_charts':11,'membership_identity_count':12,'geometric_boundary':'L0(t=1) restricts to C net;both hyp curves rescaled by nonzero k;all k=-1 intersections included.','dependencies':['scalar_quarter_real_cyclic_constraints','scalar_quarter_one_point_curvilinear_net_complete'],'conclusion':'All graph coefficients and every admissible parameter boundary for k!=0,1 are excluded.','limitations':['The k=1 square flag and square-free flags require separate results.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: every generic-direction square flag of the mixed-axis net is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+models+body)
