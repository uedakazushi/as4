#!/usr/bin/env python3
"""Fresh A0 input and finite-field source-frame diagnostic, not an AS proof."""
import argparse,gzip,hashlib,itertools,functools,json,shutil,subprocess,sys,time
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
from first_I_unit_lift_probe import generate
ROOT=Path(__file__).resolve().parents[1]
SPEC='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json'
CERT=ROOT/'certificates/first_I_A0_source_diagnostic.json'
def sha(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def prepare(base):
 (base/'work').mkdir(parents=True,exist_ok=True)
 for name in ['code','research_inputs','certificates','research']:
  dest=base/name
  if not dest.exists():dest.symlink_to(ROOT/name,target_is_directory=True)
 spec=json.loads((ROOT/SPEC).read_text())
 for item in spec['archive_sources'][:4]:
  source=ROOT/item['archive'];assert sha(source)==item['uncompressed_sha256'];shutil.copyfile(source,base/'work'/item['scratch_name'])
 for index in [0,1]:
  source=base/'work'/spec['archive_sources'][index]['scratch_name']
  with(base/'work'/('build'+str(index)+'.txt')).open('w')as log:subprocess.run([sys.executable,str(source)],cwd=base,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=120)
 assert sha(base/'work/5894_double_surface_conditional_708_plus9.bin')==spec['fresh_source_sha256']
 return spec

def evaluate_point(root,base,k0,tau0,factors):
 P=1009;st=time.monotonic();r=next(a for a in range(1,P)if pow(a,3,P)==k0);tt=next(a for a in range(1,P)if a*a%P==tau0);xx=(r*r+2*pow(r,-1,P))%P;yy=(2*r+pow(r,-2,P))%P
 family=json.load(open(root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qd=json.load(open(root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));lit=json.load(gzip.open(root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz','rt'));model=json.load(open(base/'work/5889_double_surface_conditional_model.json'));spec=json.load(open(root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json'));extra=json.load(open(base/'work/5875_double_surface_extra_Pf_selection.json'))
 wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));pc=fmpq_mpoly_ctx.get(('x','y','t'));kc=fmpq_mpoly_ctx.get(('k','tau'));nc=nmod_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)),P);W=nc.gens();zero=nc.constant(0)
 def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,P)%P
 def w_eval(text):
  d={}
  for e,c in fmpq_mpoly(text,wc).to_dict().items():
   ex=e[:9];d[ex]=(d.get(ex,0)+scalar(c)*pow(k0,e[9],P)*pow(tau0,e[10],P))%P
  return nc.from_dict(d)
 def p_eval(text):return sum(scalar(c)*pow(xx,e[0],P)*pow(yy,e[1],P)*pow(tt,e[2],P)for e,c in fmpq_mpoly(text,pc).to_dict().items())%P
 assert all(sum(scalar(c)*pow(k0,a,P)*pow(tau0,b,P)for(a,b),c in fmpq_mpoly(text,kc).to_dict().items())%P for text in factors)
 images=[w_eval(text)*pow(r,-a,P)*pow(tt,b,P)for text,a,b in zip(model['restricted12top_scaled'],lit['V_x_powers'],lit['V_t_powers'])]
 C=[[zero for _ in range(12)]for _ in range(12)]
 for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
  C[i][j]=sum((p_eval(text)*images[a]for a,text in enumerate(row)),zero);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return nc.constant(1)
  return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 def ratio(a,b):
  if not a or not b:assert not a and not b;return None
  da,db=a.to_dict(),b.to_dict();key=next(iter(db));v=int(da.get(key,0))*pow(int(db[key]),-1,P)%P;assert v and a==v*b;return v
 q=[w_eval(s)for s in model['quadrics']];p=w_eval(model['P']);p_ratio=ratio(pf(tuple(range(6))),p);print('P ratio',p_ratio,flush=True)
 for ij,text in zip(itertools.combinations(range(6,12),2),model['border_Phi']):ratio(pf(tuple(range(6))+ij),w_eval(text))
 print('PASS all15 border Pfaffian ratios to original matrix',time.monotonic()-st,flush=True)
 vctx=nmod_mpoly_ctx.get(tuple('v'+str(i)for i in range(12)),P);oq=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'))
 for raw,reduced in zip(qd['known_six_quadrics']+[z['quadric']for z in qd['records']]+[qd['reflected_quadric']],q):
  d={}
  for e,c in fmpq_mpoly(raw,oq).to_dict().items():d[e[:12]]=(d.get(e[:12],0)+scalar(c)*pow(xx,e[12],P)*pow(yy,e[13],P)*pow(tt,e[14],P))%P
  ratio(vctx.from_dict(d).compose(*images),reduced)
 print('PASS all15 original quadric ratios',time.monotonic()-st,flush=True)
 quadric_ranks={}
 for degree,cols in [(2,q),(3,[f*w for f in q for w in W])]:
  mm=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),degree)];mi={m:i for i,m in enumerate(mm)};mat=nmod_mat(len(mm),len(cols),P)
  for j,f in enumerate(cols):
   for e,c in f.to_dict().items():mat[mi[e],j]=int(c)
  quadric_ranks[str(degree)]=mat.rank()
 qs=[f*W[i]*W[j]for f in q for i in range(9)for j in range(i,9)];all_subsets=list(itertools.combinations(range(12),8));all_pf=[pf(ix)for ix in all_subsets];selected=[pf(tuple(range(6))+ij)for ij in itertools.combinations(range(6,12),2)]+[pf(tuple(ix))for ix in extra['extra_Pf_subsets']]
 print('BUILT all495 original Pfaffians',time.monotonic()-st,flush=True)
 A0=zero
 for w,text in zip(W,spec['A0']['linear_coefficients']):A0+=w*sum(scalar(c)*pow(k0,a,P)*pow(tau0,b,P)for(a,b),c in fmpq_mpoly(text,kc).to_dict().items())
 target=p*A0
 mons=[]
 for ii in itertools.combinations_with_replacement(range(9),4):
  ex=[0]*9
  for j in ii:ex[j]+=1
  mons.append(tuple(ex))
 rows={m:i for i,m in enumerate(mons)}
 out=[]
 for label,columns in [('selected33',qs+selected),('all495',qs+all_pf)]:
  M=nmod_mat(495,len(columns)+1,P)
  for j,f in enumerate(columns+[target]):
   for e,c in f.to_dict().items():M[rows[e],j]=int(c)
  source=nmod_mat([[M[i,j]for j in range(len(columns))]for i in range(495)],P);rec={'source':label,'source_columns':len(columns),'source_rank':source.rank(),'augmented_rank':M.rank()};out.append(rec);print(rec,time.monotonic()-st,flush=True)
 M=nmod_mat(495,1203,P)
 for j,f in enumerate(qs+selected+all_pf):
  for e,c in f.to_dict().items():M[rows[e],j]=int(c)
 R,rank=M.rref();pivots=[next(j for j in range(1203)if R[i,j])for i in range(rank)];new=[j-708 for j in pivots if j>=708];print('ADDITIONAL_PF_PIVOTS',[(j,all_subsets[j])for j in new],flush=True)
 return {'prime':P,'kappa':k0,'tau':tau0,'r':r,'t':tt,
  'all_original_Pfaffians_rebuilt':True,'all_15_quadric_and_15_border_ratios_checked':True,
  'P_ratio':p_ratio,'quadric_product_ranks':quadric_ranks,'ranks':out,
  'additional_Pf_indices':new,'additional_Pf_subsets':[list(all_subsets[j])for j in new]}

def verify(base,write):
 spec=prepare(base);model=generate(base/'coefficient_unit_input');factors=model['S21_factors']
 pc=fmpq_mpoly_ctx.get(('k','tau'));units=[fmpq_mpoly(s,pc)for s in factors]
 source=json.loads((base/'work/5889_double_surface_conditional_model.json').read_text());extra=json.loads((base/'work/5894_double_surface_conditional_source_report.json').read_text());normalizations=[]
 for label,text in [('embedding',source['embedding_common_denominator'])]+[(f'Q_Phi_P_{i}',p)for i,p in enumerate(source['parameter_contents'])]+[(f'extra_Phi_{i}',p)for i,p in enumerate(extra['extra_parameter_contents'])]:
  original=fmpq_mpoly(text,pc);p=original;exponents=[];product=pc.constant(1)
  assert p
  for unit in units:
   n=0
   while p.gcd(unit).degrees()!=(0,0):
    quotient=p//unit;assert quotient*unit==p;p=quotient;product*=unit;n+=1
   exponents.append(n)
  assert p.degrees()==(0,0) and p and product*p==original
  normalizations.append({'label':label,'S21_exponents':exponents,'remaining_constant':str(p)})
 wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));w=wc.gens();images=[fmpq_mpoly(p,wc)for p in source['restricted12top_scaled']]
 assert images[0]+2*images[7]==w[9]*w[0]
 for j,row in enumerate(source['free'][1:],1):assert images[row]==w[9]*w[j]
 family_path='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json';family=json.loads((ROOT/family_path).read_text());cc=fmpq_mpoly_ctx.get(('x','y','t'));rows=[[fmpq_mpoly(row[j],cc)for j in [11,2,10]]for row in family['linear_rows']];det=cc.constant(0)
 for perm in itertools.permutations(range(3)):
  sign=(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));v=cc.constant(sign)
  for i,j in enumerate(perm):v*=rows[i][j]
  det+=v
 assert det*3==-4*cc.gens()[2]
 pf=spec['archive_sources'][5];data=gzip.decompress((ROOT/pf['archive']).read_bytes());assert hashlib.sha256(data).hexdigest()==pf['uncompressed_sha256'];witness=json.loads(data);p=fmpq_mpoly(witness['common_denominator'],pc);unit=pc.constant(1);removed=[]
 for u in units:
  n=0
  while p.gcd(u).degrees()!=(0,0):p=p//u;unit*=u;n+=1
  removed.append(n)
 content,parts=p.factor();reconstructed=pc.constant(content)
 for f,e in parts:reconstructed*=f**e
 assert reconstructed==p and p*unit==fmpq_mpoly(witness['common_denominator'],pc)
 observations=[evaluate_point(ROOT,base,k,t,factors)for k,t in [(374,3),(27,25)]]
 names=[SPEC,family_path,'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz',pf['archive']]+[r['archive']for r in spec['archive_sources'][:4]]
 result={'status':'EXACT_UNIFORM_INPUT_AND_FINITE_FIELD_A0_DIAGNOSTIC_NOT_A_CLOSED_A0_PROOF','inputs':{name:sha(ROOT/name)for name in names},'all_50_normalizations_are_S21_units':normalizations,'split_kernel_projection':'image0+2image7=k*w0; other displayed free rows=k*wj','original_linear_minor':'-4*t/3','Pf_witness_denominator_after_S21':{'degrees':list(map(int,p.degrees())),'terms':len(p.coeffs()),'removed_S21_exponents':removed,'factor_polynomials':[str(f)for f,e in parts],'factor_exponents':[int(e)for f,e in parts]},'observations':observations,'limits':['Finite-field ranks are not characteristic-zero membership or rank upper bounds.','Selected33 failure is not an AS counterexample; all495 restore the PA0 direction at the recorded point.','All-closed A0 necessity and AS exclusion remain open.']}
 if write:CERT.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
 else:assert json.loads(CERT.read_text())==result
 print('PASS exact uniform-input audit and fresh finite-field A0 source diagnostic; not a closed A0 or AS proof')

if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_A0_probe');parser.add_argument('--write-certificate',action='store_true');args=parser.parse_args();verify(args.scratch.resolve(),args.write_certificate)
