from pathlib import Path
import json,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_three_linear_necessities';parent='scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_v11_open_three_linear_necessities';family='scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family';inp={'scope':'OriginalfirstIaxisALLclosed x withx*(4x³+27)!=0/Punit/rank6: all3LnecessaryWITHOUTv11nonzeroassumption. ExactadditionalPL0v4,xPL1v4,PL2v4identities plusdoubleboundaryQQpolynomialeliminationtwocharts withcommonexcludedfactorsx andx³+27/4. No candidatecount/exhaustion claimed.','family_input':'research_inputs/'+family+'.json','parent_linear_input':'research_inputs/'+parent+'.json','necessary_quadrics_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','necessary_quadrics_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_FIFTEEN_NECESSARY_QUADRICS.tex','elimination_backend_source':'code/exact_univariate_polynomial_module_elimination.cpp','v4_identity_weights':'research_inputs/'+slug+'_V4_original_weights.json.gz'};shutil.copy2('work/3855_axis_V4_verified_original_weights.json.gz',inp['v4_identity_weights'])
for key in list(inp):
 if key!='scope':inp[key+'_sha256']=hashlib.sha256(Path(inp[key]).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
s=Path('code/verify_'+parent+'.py').read_text();s=s[:s.index('# Independent uniform full-kernel replay')];s=s.replace(repr(parent),repr(slug));a=s.index("for key in ['family_input'");b=s.index('st=time.monotonic()',a)
s=s[:a]+"for key in ['family_input','parent_linear_input','necessary_quadrics_input','necessary_quadrics_proof','elimination_backend_source','v4_identity_weights']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']\n"+s[b:]
a=s.index("P=pf(tuple(range(6)))");s=s[:a]+'''P=pf(tuple(range(6)));Ls=[sum((axis(c)*v[k]for k,c in enumerate(row)),zero)for row in D['linear_rows']];allix=list(itertools.combinations(range(12),8));records=[]
parent=json.loads((ROOT/inp['parent_linear_input']).read_text());wp=ROOT/parent['original_identity_weights'];assert hashlib.sha256(wp.read_bytes()).hexdigest()==parent['original_identity_weights_sha256']
for coord,path,expected in [(11,wp,[2,1,0]),(4,ROOT/inp['v4_identity_weights'],[0,1,0])]:
 W=json.loads(gzip.decompress(path.read_bytes()));assert W['target_x_powers']==expected
 for rec,power in zip(W['identities'],expected):
  ans=zero
  for term in rec['source_weights']:
   ii,j=divmod(term['source_key'],12);cs=term['coefficients'];coef=ctx.from_dict({(0,)*12+(e,):fmpq(c)for e,c in enumerate(cs)if c!='0'});ans+=coef*pf(allix[ii])*v[j]
  assert ans==x**power*P*Ls[rec['target_index']]*v[coord];records.append({'multiplier_coordinate':coord,'L_index':rec['target_index'],'x_power':power,'source_count':len(rec['source_weights']),'max_x_degree':rec['max_x_degree']})
print('PASS_ALL6_LITERAL_ORIGINAL_AXIS_QQ_LINEAR_IDENTITIES',time.monotonic()-st,flush=True)
# A polynomial module calculation excludes v4=v11=0; every possible nonconstant division is logged.
import math,struct,subprocess,os
from flint import fmpz_poly,fmpq_poly
Qd=json.loads((ROOT/inp['necessary_quadrics_input']).read_text());sc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));qs=[fmpq_mpoly(q,sc).compose(*v,x,zero,zero)for q in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];nv=[zero if j in[4,11]else v[j]for j in range(12)];qb=[q.compose(*nv,x)for q in qs];fb=[pf(ix).compose(*nv,x)for ix in allix];pb=P.compose(*nv,x);remain=[j for j in range(12)if j not in[4,11]];mon2=[v[i]*v[j]for i in remain for j in remain if i<=j];source=[q*m for q in qb for m in mon2]+fb;target=[pb*v[j]for j in remain];assert len(source)==1320 and len(target)==10
work=ROOT/'work';work.mkdir(exist_ok=True);base=work/(SLUG+'_base.bin')
def encode(key,q):
 den=1;dd=q.to_dict()
 for c in dd.values():den=math.lcm(den,int(c.denominator))
 groups={}
 for m,c in dd.items():
  vk=sum(int(m[j])<<(4*j)for j in range(12));e=int(m[12]);num=int(c.numerator)*(den//int(c.denominator));assert abs(num)<2**63;groups.setdefault(vk,{})[e]=num
 out=bytearray(struct.pack('<II',key,len(groups)))
 for vk,co in groups.items():
  deg=max(co);out.extend(struct.pack('<QI',vk,deg+1));out.extend(struct.pack('<'+'q'*(deg+1),*[co.get(e,0)for e in range(deg+1)]))
 return out
encoded=[encode(i,q)for i,q in enumerate(source+target)];lib='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';binary=work/(SLUG+'_backend');cmd=['g++','-std=c++17','-O2','-fopenmp','-I'+str(ROOT/'work/native_deps/usr/include'),str(ROOT/inp['elimination_backend_source']),lib+'/libflint.so.19.0.0','-lgmp','-Wl,-rpath,'+lib,'-o',str(binary)];build=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=60);assert build.returncode==0,build.stdout
charts=[];cached={}
for reverse in [False,True]:
 stem=work/(SLUG+('_reverse'if reverse else'_forward'));bp=Path(str(stem)+'.bin')
 with bp.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153345A,0,1320,10))
  for col in(list(reversed(encoded[:1320]))if reverse else encoded[:1320])+encoded[1320:]:f.write(col)
 run=subprocess.run([str(binary),str(bp),str(stem),'60'],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=90);assert run.returncode==0 and'ERROR'not in run.stdout,run.stdout;Path(str(stem)+'.txt').write_text(run.stdout);rep=json.loads(Path(str(stem)+'.json').read_text());assert rep['status']=='EXACT_QQ_PARAMETER_TARGET_MEMBERSHIP_ALL_ZERO'and rep['target_zero_count']==10 and not rep['partial_pivot'];assert rep['primitive_divisions']+rep['pivots']<100000
 factors=set();lines=Path(str(stem)+'_generic_factors.txt').read_text().splitlines()
 for line in lines:
  vals=list(map(int,line.split()));assert vals[0]==len(vals)-1;p=fmpz_poly(vals[1:]);assert p;monic=fmpq_poly(p);monic=monic/monic[monic.degree()];key=tuple(str(c)for c in monic.coeffs())
  if key not in cached:
   content,ff=p.factor();product=fmpz_poly([content]);found=set()
   for q,e in ff:
    product*=q**int(e)
    if q.degree()>0:
     q1=fmpq_poly(q);q1=q1/q1[q1.degree()];found.add(tuple(str(c)for c in q1.coeffs()))
   assert product==p;cached[key]=found
  factors|=cached[key]
 charts.append({'source_order':'reverse'if reverse else'forward','exact_elimination':rep,'nonconstant_division_factor_count':len(lines),'irreducible_exception_factors':[list(v)for v in sorted(factors,key=lambda v:(len(v),v))]});print('PASS_EXACT_CLOSED_BOUNDARY_CHART',reverse,len(factors),time.monotonic()-st,flush=True)
common=set(map(tuple,charts[0]['irreducible_exception_factors']))&set(map(tuple,charts[1]['irreducible_exception_factors']));expected={('0','1'),('27/4','0','0','1')};assert common<=expected;assert len(charts)==2
report={'status':'PASS_ALL_CLOSED_AXIS_THREE_LINEAR_NECESSITIES_WITHOUT_CHART_ASSUMPTION','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'literal_original_QQ_identities':records,'double_boundary_charts':charts,'common_excluded_factors':[list(v)for v in sorted(common,key=len)],'boundary_empty_condition':'x*(4*x³+27)!=0 andP!=0','necessary_conditions':'rankC<=6,P!=0,x*(4*x³+27)!=0 implyL0=L1=L2=0;nov11hypothesis','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['x³=-27/4 doubleboundary andx=0 not covered.','No candidate count or constructed-family exhaustion follows from these linearnecessitiesalone.','Off-axisnecessity, independent audit and fullAS4classificationremainopen.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(s)
print(slug)
