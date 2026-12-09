from pathlib import Path
import json,hashlib,sys,time,itertools,functools,subprocess,os
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_all_closed_axis_Punit_classification'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','parent_linear_proof','parent_linear_certificate','necessary_quadrics_input','necessary_quadrics_proof','origin_AS_proof','constructed_axis_proof','normalizer_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
st=time.monotonic();D=json.loads((ROOT/inp['family_input']).read_text());Qd=json.loads((ROOT/inp['necessary_quadrics_input']).read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x',));g=ctx.gens();v=g[:12];x=g[-1];Z=ctx.constant(0);O=ctx.constant(1);pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[Z]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((fmpq_mpoly(co,pc).compose(x,Z,Z)*v[k]for k,co in enumerate(row)if co!='0'),Z);C[i][j]=q;C[j][i]=-q
@functools.lru_cache(None)
def pf(ix):
 if not ix:return O
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
sc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));quad=[fmpq_mpoly(q,sc).compose(*v,x,Z,Z)for q in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];border=[pf(tuple(range(6))+(j,k))for j,k in itertools.combinations(range(6,12),2)];P=pf(tuple(range(6)));raw=quad+border
nc=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('q',));ug=nc.gens();u=ug[:12];q=ug[-1];zero=nc.constant(0);one=nc.constant(1);alpha=inp['coordinate_weights_alpha'];checkctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('xx',));cg=checkctx.gens();cu=cg[:12];cx=cg[-1];records=[]
def descend(poly):
 groups={}
 for m,c in poly.to_dict().items():
  e=int(m[12])+sum(alpha[j]*int(m[j])for j in range(12));res=e%3;key=tuple(int(m[j])for j in range(12))+(e//3,);groups.setdefault(res,{})[key]=c
 assert len(groups)<=1
 res=next(iter(groups),0);out=nc.from_dict(next(iter(groups.values()),{}));left=poly.compose(*[cx**a*cu[j]for j,a in enumerate(alpha)],cx);right=cx**res*out.compose(*cu,cx**3);assert left==right
 return out,res
F=[]
for i,p in enumerate(raw):
 ff,res=descend(p);F.append(ff);records.append({'source_index':i,'x_character':res,'q_polynomial_sha256':hashlib.sha256(str(ff).encode()).hexdigest()})
PP,pr=descend(P);assert pr==0
L=[]
for row,res in zip(D['linear_rows'],[0,1,2]):
 rawL=sum((fmpq_mpoly(co,pc).compose(x,Z,Z)*v[k]for k,co in enumerate(row)),Z);ll,character=descend(rawL);assert character==res;L.append(ll)
assert L[0]==u[0]-4*q*u[5]+6*u[7];assert L[1]==u[0]+fmpq(2,3)*u[2]+fmpq(4,3)*q*u[5]+fmpq(2,3)*u[7]-4*u[9];assert L[2]==-u[0]+u[10]-3*u[5]-2*u[7]+2*u[9]

import gzip
from flint import nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
for key in ['all_closed_linear_proof','all_closed_linear_certificate','constructed_generic_proof','coordinate_table','nonzero_minor','function_field_backend']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
parent=json.loads((ROOT/inp['all_closed_linear_certificate']).read_text());assert parent['all_nonzero_x_original_candidate_threeL_necessary'] and parent['geometric_generic_axis_original_Punit_candidates_v11_nonzero']
nv=[4*q*u[5]-6*u[7],u[1],-8*q*u[5]+8*u[7]+6*u[9],u[3],u[4],u[5],u[6],u[7],u[8],u[9],(4*q+3)*u[5]-4*u[7]-2*u[9],u[11]];free_variables=[1,3,4,5,6,7,8,9,11];qb=[f.compose(*nv,q)for f in F[:15]];fb=[descend(pf(ix))[0].compose(*nv,q)for ix in itertools.combinations(range(12),8)];PB=PP.compose(*nv,q);mon2=[u[i]*u[j]for ii,i in enumerate(free_variables)for j in free_variables[ii:]];source=[a*m for a in qb for m in mon2]+fb;assert len(source)==1170
keys=[]
for tup in itertools.combinations_with_replacement(free_variables,4):
 ee=[0]*12
 for j in tup:ee[j]+=1
 keys.append(sum(e<<(4*j)for j,e in enumerate(ee)))
assert len(keys)==495
K=GaussianMultivariateFunctionField('q');fc=K.context
def lift(p):return GaussianMultivariateFraction(K,p,K.polynomial_zero,K.polynomial_one,False)

from flint import fmpq_poly,fmpz_poly
import math,struct
for key in ['generic_exhaustion_proof','generic_exhaustion_certificate','reverse_coordinate_table','closed_rank_minors','rank_backend','origin_candidates_proof','critical_nonAS_proof','boundary_AS_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
def verify_coordinate_table(table_key):
 table=json.loads(gzip.decompress((ROOT/inp[table_key]).read_bytes()));basis=table['free_monomial_keys'];coords={int(k):{int(j):GaussianMultivariateFraction(K,fmpq_mpoly(c[0],fc),K.polynomial_zero,fmpq_mpoly(c[1],fc))for j,c in dd.items()}for k,dd in table['coordinates'].items()};assert len(basis)==24 and set(coords)==set(keys);assert all((k>>44)&15 for k in basis)
 for j,k in enumerate(basis):assert coords[k]=={j:K.one}
 def terms(poly):
  dd={}
  for m,c in poly.to_dict().items():
   key=sum(int(m[j])<<(4*j)for j in range(12));e=(int(m[12]),);dd.setdefault(key,{})[e]=c
  return {k:lift(fc.from_dict(d))for k,d in dd.items()}
 def combine(dd):
  out={}
  for k,c in dd.items():
   for j,a in coords[k].items():out[j]=out.get(j,K.zero)+c*a
  return {j:a for j,a in out.items()if a}
 for n,ss in enumerate(source):
  assert not combine(terms(ss)),n
  if n%200==0:print('PASS_ORIGINAL_QQ_FUNCTION_KERNEL',n,time.monotonic()-st,flush=True)
 # A NONZERO minor, rather than vanishing modular reductions, proves the lower rank.
 minor=json.loads((ROOT/inp['nonzero_minor']).read_text());prime=minor['prime'];sample=minor['q_value'];rr=minor['source_indices'];cc=minor['monomial_indices'];assert len(rr)==len(cc)==471 and len(set(rr))==len(set(cc))==471;column_position={keys[c]:j for j,c in enumerate(cc)};rows=[]
 for i in rr:
  row=[0]*471
  for m,c in source[i].to_dict().items():
   key=sum(int(m[j])<<(4*j)for j in range(12))
   if key in column_position:
    j=column_position[key];row[j]=(row[j]+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(sample,int(m[12]),prime))%prime
  rows.append(row)
 det=int(nmod_mat(rows,prime).det());assert det==minor['determinant_mod_prime'] and det!=0
 print('PASS_EXACT_SOURCE_RANK471_AND_COORDINATES',det,time.monotonic()-st,flush=True)
 unit=1<<44;mat={j:[coords[k-unit+(1<<(4*j))]for k in basis]for j in free_variables if j!=11}
 def mv(M,v):
  out={}
  for k,c in v.items():
   for j,a in M[k].items():out[j]=out.get(j,K.zero)+c*a
  return {j:a for j,a in out.items()if a}
 pd=terms(PB);PM=[]
 for col in range(24):
  out={}
  for key,c in pd.items():
   vv={col:c}
   for j in mat:
    for _ in range((key>>(4*j))&15):vv=mv(mat[j],vv)
   for j,a in vv.items():out[j]=out.get(j,K.zero)+a
  PM.append({j:a for j,a in out.items()if a})
 def rank(M):
  piv={}
  for col in M:
   dd=col.copy()
   while dd:
    r=min(dd)
    if r not in piv:
     a=dd[r];piv[r]={j:c/a for j,c in dd.items()};break
    a=dd[r]
    for j,c in piv[r].items():
     z=dd.get(j,K.zero)-a*c
     if z:dd[j]=z
     else:dd.pop(j,None)
  return len(piv)
 prank=rank(PM);assert prank==12
 
 denominators={str(c.den)for dd in coords.values()for c in dd.values()};pole_factors=set()
 for ss in denominators:
  dd=fmpq_mpoly(ss,fc).to_dict();deg=max((m[0]for m in dd),default=0);a=fmpq_poly([dd.get((j,),0)for j in range(deg+1)]);unit,factors=a.factor();assert a==unit*functools.reduce(lambda a,ff:a*ff[0]**ff[1],factors,fmpq_poly([1]))
  for f,m in factors:
   f=f/f[f.degree()];pole_factors.add(tuple(str(f[j])for j in range(f.degree()+1)))
 return pole_factors

poles1=verify_coordinate_table('coordinate_table');poles2=verify_coordinate_table('reverse_coordinate_table');common=poles1&poles2;assert common=={('0','1'),('27/4','1'),('704969/576','1561/4','151/4','1')}
print('PASS_TWO_COORDINATE_CHARTS_COMMON_POLES',sorted(common,key=str),time.monotonic()-st,flush=True)
work=ROOT/'work';stem=work/SLUG;binary=work/(SLUG+'_rank');bp=work/(SLUG+'_M4.bin')
# Clear constant rational denominators per source; this is valid at every char0 parameter.
dummy=zero
for key in keys:
 ee=tuple((key>>(4*j))&15 for j in range(12));dummy+=nc.from_dict({ee+(0,):1})
with bp.open('wb')as out:
 out.write(struct.pack('<IIII',0x4153345A,0,len(source),1))
 for key,poly in enumerate(source+[dummy]):
  dd=poly.to_dict();den=1
  for c in dd.values():den=math.lcm(den,int(c.denominator))
  groups={}
  for m,c in dd.items():
   vk=sum(int(m[j])<<(4*j)for j in range(12));e=int(m[12]);co=int(c.numerator)*(den//int(c.denominator));assert abs(co)<2**63;groups.setdefault(vk,{})[e]=co
  out.write(struct.pack('<II',key,len(groups)))
  for vk,dd in groups.items():
   n=max(dd)+1;out.write(struct.pack('<QI',vk,n));out.write(struct.pack('<'+'q'*n,*[dd.get(e,0)for e in range(n)]))
lib='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';compile_run=subprocess.run(['g++','-std=c++17','-O2','-fopenmp','-I'+str(work/'native_deps/usr/include'),str(ROOT/inp['rank_backend']),lib+'/libflint.so.19.0.0','-lgmp','-Wl,-rpath,'+lib,'-o',str(binary)],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=45);assert compile_run.returncode==0,compile_run.stdout
env=os.environ.copy();env['LD_LIBRARY_PATH']=lib;run=subprocess.run([str(binary),str(bp),str(stem),'90'],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=100);assert run.returncode==0,run.stdout
profile=json.loads(Path(str(stem)+'_rank_profile.json').read_text());trace=json.loads(Path(str(stem)+'.json').read_text());assert profile['pivots']==471 and profile['remaining_nonzero_source_columns']==0 and not profile['partial_pivot'];assert trace['primitive_divisions']+trace['pivots']<100000
chart_factors=set()
for ss in set(Path(str(stem)+'_generic_factors.txt').read_text().splitlines()):
 a=list(map(int,ss.split()));assert len(a)==a[0]+1;poly=fmpz_poly(a[1:]);unit,ff=poly.factor();assert poly==unit*functools.reduce(lambda a,z:a*z[0]**z[1],ff,fmpz_poly([1]))
 for f,m in ff:
  cc=tuple(int(f[j])for j in range(f.degree()+1));assert cc[-1]>0;chart_factors.add(cc)
rank_records=json.loads(gzip.decompress((ROOT/inp['closed_rank_minors']).read_bytes()))['records'];by_factor={tuple(r['factor']):r for r in rank_records};assert len(by_factor)==len(rank_records)and set(by_factor)==chart_factors
for n,(factor,record)in enumerate(by_factor.items()):
 if factor in [(0,1),(27,4)]:continue
 assert record['status']=='PROVED_CHAR0_RANK_AT_LEAST471_ON_ALL_CONJUGATE_ROOTS';prime=record['prime'];sample=record['root'];assert sum(c*pow(sample,j,prime)for j,c in enumerate(factor))%prime==0 and factor[-1]%prime
 rr=record['source_indices'];cc=record['monomial_indices'];assert len(rr)==len(cc)==471 and len(set(rr))==len(set(cc))==471;column_position={keys[c]:j for j,c in enumerate(cc)};rows=[]
 for i in rr:
  row=[0]*471
  for m,c in source[i].to_dict().items():
   key=sum(int(m[j])<<(4*j)for j in range(12))
   if key in column_position:
    j=column_position[key];row[j]=(row[j]+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(sample,int(m[12]),prime))%prime
  rows.append(row)
 det=int(nmod_mat(rows,prime).det());assert det==record['determinant_mod_prime']and det
 if n%20==0:print('PASS_CLOSED_CONJUGATE_RANK_MINOR',n,time.monotonic()-st,flush=True)
assert len(chart_factors)==98
print('PASS_ALL_CLOSED_SOURCE_RANK471_OUTSIDE_ZERO_AND_MINUS27_OVER4',time.monotonic()-st,flush=True)
env['SINGULAR_PROCS_DIR']=lib+'/singular/MOD';records=[]
for label,value in [('minus343_over8',fmpq(-343,8)),('minus125_over6',fmpq(-125,6)),('minus125_over16',fmpq(-125,16)),('minus27_over4',fmpq(-27,4)),('Phi3',None)]:
 for chart in ['v11_one','v11_zero_v4_one']:
  if chart!='v11_one'and label not in ['Phi3','minus27_over4']:continue
  nv=[4*q*u[5]-6*u[7],u[1],-8*q*u[5]+8*u[7]+6*u[9],u[3],one if chart!='v11_one'else u[4],u[5],u[6],u[7],u[8],u[9],(4*q+3)*u[5]-4*u[7]-2*u[9],one if chart=='v11_one'else zero];qq=q if value is None else nc.constant(value);nv=[nn.compose(*u,qq)for nn in nv];eq=[f.compose(*nv,qq)for f in F];sat=PP.compose(*nv,qq);names=['u5','u7','u9','u1','u3','u6','u8'];names+=['u4']if chart=='v11_one'else[];names+=['zp'];coeff='(0,q)'if value is None else'0';lines=['ring r='+coeff+',('+','.join(names)+'),dp;','short=0;','option(redSB);']
  if value is None:lines+=['minpoly=q^3+(151/4)*q^2+(1561/4)*q+704969/576;']
  lines+=['ideal I='+','.join(str(f)for f in eq if f)+',zp*('+str(sat)+')-1;','ideal G=std(I);','print("EXACT_FIBER_DIM="+string(dim(G)));','print("EXACT_FIBER_LENGTH="+string(vdim(G)));','if(dim(G)==0){LIB "primdec.lib"; ideal R=std(radical(G));print("EXACT_FIBER_GEOMETRIC_POINTS="+string(vdim(R)));}','print("EXACT_FIBER_DONE");','quit;'];lines=[l for l in lines if value is not None or 'radical(G)'not in l];stem=str(work/(SLUG+'_fiber_'))+label+'_'+chart;Path(stem+'.sing').write_text('\n'.join(lines)+'\n');t=time.monotonic()
  try:
   run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',stem+'.sing'],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=45);out=run.stdout;status='STRICT_PASS'if run.returncode==0 and'?'not in out and'error'not in out.lower()and'EXACT_FIBER_DONE'in out else'REJECTED_CAS_OUTPUT'
  except subprocess.TimeoutExpired as e:out=(e.stdout or b'').decode()if isinstance(e.stdout,bytes)else(e.stdout or'');status='TIMEOUT'
  Path(stem+'.txt').write_text(out);record={'label':label,'chart':chart,'status':status,'seconds':time.monotonic()-t,'output':out};assert status=='STRICT_PASS',record;records.append(record);print('CLOSED_FIBER',label,chart,status,record['seconds'],out[-400:],flush=True)

expected=[('minus343_over8','v11_one',12,10),('minus125_over6','v11_one',12,10),('minus125_over16','v11_one',10,10),('minus27_over4','v11_one',4,4),('minus27_over4','v11_zero_v4_one',0,None),('Phi3','v11_one',10,None),('Phi3','v11_zero_v4_one',2,None)]
assert len(records)==len(expected)
for r,(label,chart,length,points)in zip(records,expected):
 assert r['label']==label and r['chart']==chart and 'EXACT_FIBER_LENGTH='+str(length)+'\n'in r['output']
 if points is not None:assert 'EXACT_FIBER_GEOMETRIC_POINTS='+str(points)+'\n'in r['output']
report={'status':'PASS_ALL_CLOSED_FIRST_I_AXIS_ORIGINAL_PUNIT_AS_CLASSIFICATION','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'two_QQ_coordinate_kernel_identity_counts':[1170,1170],'two_basis_counts':[24,24],'two_exact_P_matrix_ranks':[12,12],'common_coordinate_poles':[list(f)for f in sorted(common,key=str)],'full_exact_source_rank_trace':profile,'division_factor_count':len(chart_factors),'nonzero_closed_conjugate_rank_minor_count':len(chart_factors)-2,'closed_fiber_computations':records,'AS_class_counts':{'q_zero':1,'q_minus27_over4':0,'q_minus125_over6':5,'q_minus125_over16':5,'other_nonzero_q':6},'AS_automorphism_groups':'Gm except the two q=-343/8 f=0 classes with Gm x mu2','all_closed_original_Punit_AS_candidates_in_projective_construction':True,'origin_case_uses_existing_complete_classification':True,'Pzero_candidate_exhaustion_claim':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Original Punit chart only; Pzero and offaxis candidates not exhausted.','Independent audit, novelty and full AS4 classification remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
