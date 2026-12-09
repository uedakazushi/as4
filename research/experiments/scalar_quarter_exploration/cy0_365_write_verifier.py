from pathlib import Path
import json
slug='scalar_quarter_real_cyclic_constraints';fams=[]
for name in ['L1','Kuy','L010','L011']:
 r=json.load(open('work/365_'+name+'_real.json'));r['name']='D1_sq_'+name;fams.append(r)
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams},indent=2)+'\n')
base=Path('code/verify_scalar_quarter_one_point_double_axis_net_transverse_bd_excluded.py').read_text();head=base[:base.index('modeldata=[]')].replace('scalar_quarter_one_point_double_axis_net_transverse_bd_excluded',slug)
body='''from verify_scalar_large_commutators import S,INDEX,WORDS
perm=[INDEX[(w[::-1])[1:]+(w[::-1])[:1]]for w in WORDS]
assert all(perm[perm[j]]==j for j in range(256))
def real_constraints(symm):
 B=symm+[s.I*v for v in K];pairs=list(combinations(range(len(B)),2));W=s.Matrix.hstack(*[s.kronecker_product(B[j],B[k])-s.kronecker_product(B[k],B[j])for j,k in pairs]);M=s.Matrix.hstack(*[cyclic(W[:,j],s.I)for j in range(len(pairs))]);bar=M.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));assert(bar-s.I*M[perm,:]).applyfunc(s.expand)==s.zeros(M.rows,M.cols);R=((M+bar)/2).applyfunc(s.expand);assert all(not v.has(s.I)for v in R);assert(M-R+s.I*R[perm,:]).applyfunc(s.expand)==s.zeros(M.rows,M.cols);return W,M,R
W,M,R=real_constraints(S);assert len(DomainMatrix.from_Matrix(W).convert_to(s.QQ_I).rref()[1])==120 and len(DomainMatrix.from_Matrix(R).convert_to(s.QQ).rref()[1])==60
k,t,z=s.symbols('k t z');pars=[k,t,z]
def L(k,u,w,y):return[a*a,a*(c+k*d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b]
def KK(u,w,y,z):return[a*a,a*(c+d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b+z*a*d]
models={'D1_sq_L1':(L(k,1,t,1),3,-(k-1)**3*(t-1)*(k*t+1)/8192),'D1_sq_Kuy':(KK(1,t,1,z),5,s.Rational(1,2048)),'D1_sq_L010':(L(k,0,1,0),3,-k*(k-1)**3/16384),'D1_sq_L011':(L(k,0,1,1),3,-k**3*(k-1)**3/32768)}
assert len(proof['families'])==4
phase_entries=[s.Integer(1)]*5+[-s.I]*6;coords=s.diag(*[phase_entries[j]*phase_entries[l]for j,l in ij])
for rec in proof['families']:
 U,n,det=models[rec['name']];assert all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));W,M,R=real_constraints(list(map(tensor_quad,U)));assert rec['real_constraint_permutation']==perm;N=s.Matrix(rec['N'])*coords;assert N.shape==(n,55)and(R*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars))!=0
 value=ordered_det(R[rec['real_constraint_rows'],rec['real_constraint_cols']],pars);assert s.expand(value-det)==0 and s.expand(value-s.sympify(rec['real_constraint_determinant']))==0
 # These polynomial minors, together with the kernel minors, state the exact open charts. No real-valued assumption is imposed on k,t,z.
 assert s.expand(s.sympify(rec['kernel_determinant']))!=0
 v=s.symbols('eta:'+str(n));C=s.zeros(11)
 for e,(j,l)in zip(N.T*s.Matrix(v),ij):C[j,l]=e;C[l,j]=-e
 def pf4(ix):
  i,j,l,m=ix;return s.expand(C[i,j]*C[l,m]-C[i,l]*C[j,m]+C[i,m]*C[j,l])
 rad=[(-1)**j*pf4(tuple(l for l in range(5)if l!=j))for j in range(5)];H=[s.expand(sum(rad[j]*C[j,5+l]for j in range(5)))for l in range(6)];assert H==[0]*6;print('REAL_CONSTRAINT_CHART_PASS',rec['name'],flush=True)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Coefficient-conjugation identity for scalar quarter cyclic tensors;four exact D1 square-flag chart improvements.','universal_pair_skew_dimension':120,'universal_cyclic_constraint_rank':60,'real_constraint_identity':'bar(M)=i P M,R=(M+bar(M))/2,M=(I-iP)R,P²=I','full_kernel_charts':4,'exact_R_minors':{name:str(val[2])for name,val in models.items()},'conclusion':'Kuy is excluded for all t,z;L010/L011 for k!=0,1;L1 for k!=0,1,t!=1,kt!=-1.','limitations':['These charts do not cover the omitted L1 rank boundaries or the whole D1 net.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: universal rational cyclic constraints and four full D1 chart improvements')
'''
Path('code/verify_'+slug+'.py').write_text(head+body)
