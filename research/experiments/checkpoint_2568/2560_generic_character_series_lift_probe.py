"""GF(z) Hensel/Padé probe, accepted only after all original polynomial coefficients vanish."""
import sys,json,gzip,itertools,time,argparse,math
from pathlib import Path
sys.path.insert(0,'code')
import sympy as sy
from flint import fmpq,nmod_mat,nmod_poly
from scalar_quarter_native_pfaffians import native_pfaffians
parser=argparse.ArgumentParser();parser.add_argument('--character',type=int,choices=[0,1],default=0);parser.add_argument('--max-order',type=int,default=64);args=parser.parse_args();char=args.character;prime=1000000007;at=3;start=time.monotonic();z=sy.Symbol('z',real=True);rec=json.loads(gzip.decompress(Path('work/2555_character_kernel_polynomial_reduction.json.gz').read_bytes()));N=sy.Matrix([[sy.sympify(c,locals={'z':z})for c in row]for row in rec['polynomial_kernel']]);native=native_pfaffians(N,(z,),());ctx=native['context'];weights=rec['kernel_characters'];fw=rec['frame_characters'];symbols=sy.symbols('v:12');T=sy.Matrix([[sy.sympify(c,locals={'z':z})for c in row]for row in rec['old_to_reduced_top_basis']]);old=T*sy.Matrix(symbols);qe=old[2]**2+old[8]**2-2*old[8]*old[11]if char==0 else old[2]*(old[11]-old[8]);num,den=sy.cancel(qe).as_numer_denom();assert not set(den.free_symbols)-{z};pp=sy.Poly(num,*symbols,z,domain=sy.QQ);quad=ctx.from_dict({m:fmpq(int(c.p),int(c.q))for m,c in pp.terms()});target=native['SS']*quad
mons=[]
for combo in itertools.combinations_with_replacement(range(12),5):
 mm=[0]*12
 for j in combo:mm[j]+=1
 if sum(weights[j]*mm[j]for j in range(12))%2==char:mons.append(tuple(mm))
mons.sort();lookup={m:j for j,m in enumerate(mons)}
def numeric(pp):
 out={}
 for m,c in pp.to_dict().items():
  mm=tuple(map(int,m[:12]));co=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,int(m[-1]),prime)%prime;out[lookup[mm]]=(out.get(lookup[mm],0)+co)%prime
 return{j:c for j,c in out.items()if c}
source=[];mods=[]
for ix,pf in native['sources']:
 parity=sum(fw[j]for j in ix)%2
 for j in range(12):
  if(parity+weights[j])%2!=char:continue
  source.append((ix,j));mods.append(numeric(pf*ctx.gens()[j]))
def dense_row(pp,cols=None):
 mapping=None if cols is None else{j:k for k,j in enumerate(cols)};out=[0]*(len(mons)if cols is None else len(cols))
 for j,c in pp.items():
  if mapping is None:out[j]=c
  elif j in mapping:out[mapping[j]]=c
 return out
E,rank=nmod_mat([dense_row(pp)for pp in mods],prime).rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];tar=numeric(target);test=nmod_mat([dense_row(tar)],prime)-nmod_mat([[tar.get(j,0)for j in cc]+[0]*(E.nrows()-rank)],prime)*E;assert not any(int(test[0,j])for j in range(test.ncols())),'TargetFailsGFMembership';del E,test
order=sorted(range(len(source)),key=lambda j:len(mods[j]));EE,rank2=nmod_mat([dense_row(mods[j],cc)for j in order],prime).transpose().rref();assert rank2==rank;selected=[order[next(j for j in range(EE.ncols())if EE[k,j])]for k in range(rank)];del EE,mods;descriptors=[source[j]for j in selected];maxdeg=max(int(m[-1])for ix,j in descriptors for m in native['pfaffian'](ix).to_dict());Af=[nmod_mat(len(mons),rank,prime)for _ in range(maxdeg+1)]
for i,(ix,j)in enumerate(descriptors):
 for m,c in native['pfaffian'](ix).to_dict().items():
  mm=list(map(int,m[:12]));mm[j]+=1;row=lookup[tuple(mm)];e=int(m[-1]);co=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime
  for k in range(e+1):Af[k][row,i]=(int(Af[k][row,i])+co*math.comb(e,k)*pow(at,e-k,prime))%prime
Bdeg=max(int(m[-1])for m in target.to_dict());Bfull=nmod_mat(len(mons),Bdeg+1,prime)
for m,c in target.to_dict().items():
 row=lookup[tuple(map(int,m[:12]))];e=int(m[-1]);co=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime
 for k in range(e+1):Bfull[row,k]=(int(Bfull[row,k])+co*math.comb(e,k)*pow(at,e-k,prime))%prime
A=[nmod_mat([[int(a[i,j])for j in range(rank)]for i in cc],prime)for a in Af];B=nmod_mat([[int(Bfull[i,j])for j in range(Bdeg+1)]for i in cc],prime);Ainv=A[0].inv();print('GF_SERIES_SQUARE_SYSTEM_READY','CHAR',char,'RANK',rank,'ADEG',maxdeg,'BDEG',Bdeg,'SECONDS',time.monotonic()-start,flush=True);X=[];zero=nmod_mat(rank,1,prime)
def pade(values):
 n=len(values);r0=nmod_poly([0]*n+[1],prime);r1=nmod_poly(values,prime);t0=nmod_poly([],prime);t1=nmod_poly([1],prime)
 if not r1:return nmod_poly([],prime),nmod_poly([1],prime)
 while r1.degree()>=n//2:
  quotient,rem=divmod(r0,r1);r0,r1=r1,rem;t0,t1=t1,t0-quotient*t1
  if not r1:return None
 gg=r1.gcd(t1);num=r1//gg;den=t1//gg
 if not den[0]or den.degree()>n//2:return None
 inv=pow(int(den[0]),-1,prime);num*=inv;den*=inv
 assert not(den*nmod_poly(values,prime)-num).truncate(n)
 return num,den
accepted=None;attempts=[]
for degree in range(args.max_order):
 rhs=nmod_mat([[int(B[i,degree])if degree<=Bdeg else 0]for i in range(rank)],prime)
 for k in range(1,min(maxdeg,degree)+1):rhs-=A[k]*X[degree-k]
 X.append(Ainv*rhs)
 if(degree+1)%8==0:print('GF_EXACT_SERIES_ORDER',degree+1,'SECONDS',time.monotonic()-start,flush=True)
 n=degree+1
 if n not in [16,32,64,128]:continue
 solutions=[];D=nmod_poly([1],prime);reason=None
 for i in range(rank):
  rr=pade([int(xx[i,0])for xx in X])
  if rr is None:reason='pade_pole_or_degree';break
  solutions.append(rr);D=(D*rr[1])//D.gcd(rr[1]);D*=pow(int(D[0]),-1,prime)
  if D.degree()>2*n:reason='incompatible_Pade_denominators';break
 if reason:attempts.append({'order':n,'reason':reason,'common_denominator_degree':D.degree()});print('GF_PADE_ATTEMPT',attempts[-1],flush=True);continue
 # Reject false rational guesses by full-word evaluation before coefficient expansion.
 good=True
 for value in [7,11]:
  if any(not den(value)for num,den in solutions):continue
  numericX=[int(num(value))*pow(int(den(value)),-1,prime)%prime for num,den in solutions];lhs=nmod_mat(len(mons),1,prime)
  for k,a in enumerate(Af):lhs+=a*nmod_mat([[co*pow(value,k,prime)%prime]for co in numericX],prime)
  rhs=Bfull*nmod_mat([[pow(value,j,prime)]for j in range(Bdeg+1)],prime)
  if lhs!=rhs:good=False;break
 if not good:attempts.append({'order':n,'reason':'full_word_evaluation_rejected','common_denominator_degree':D.degree()});print('GF_PADE_ATTEMPT',attempts[-1],flush=True);continue
 weights_poly=[num*(D//den)for num,den in solutions];Wd=max(pp.degree()for pp in weights_poly);L=max(Wd+maxdeg,D.degree()+Bdeg);Wmat=nmod_mat([[int(pp[j])for j in range(Wd+1)]for pp in weights_poly],prime);conv=nmod_mat([[int(D[j-k])if 0<=j-k<=D.degree()else 0 for j in range(L+1)]for k in range(Bdeg+1)],prime);residue=Bfull*conv
 for k,a in enumerate(Af):
  shift=nmod_mat([[int(pp[j-k])if 0<=j-k<=pp.degree()else 0 for j in range(L+1)]for pp in weights_poly],prime);residue-=a*shift
 assert not any(int(residue[i,j])for i in range(residue.nrows())for j in range(residue.ncols())),'FullOriginalPolynomialIdentityRejected'
 accepted={'order':n,'common_denominator_degree':D.degree(),'max_numerator_degree':max(num.degree()for num,den in solutions),'max_denominator_degree':max(den.degree()for num,den in solutions),'full_original_GF_polynomial_coefficients_verified':True,'common_denominator':[int(D[j])for j in range(D.degree()+1)],'solutions':[{'numerator':[int(num[j])for j in range(num.degree()+1)],'denominator':[int(den[j])for j in range(den.degree()+1)]}for num,den in solutions]};print('PASS_FULL_ORIGINAL_GF_FUNCTION_FIELD_IDENTITY','CHAR',char,'ORDER',n,'DDEG',D.degree(),'SECONDS',time.monotonic()-start,flush=True);break
report={'status':'PASS_GF_FUNCTION_FIELD_IDENTITY_NEEDS_QQ_LIFT'if accepted else'UNRESOLVED_PADE_ORDER_BOUND','scope':'GF(z) only; full original polynomial coefficient identity checked ifPASS, still needs rational characteristiczero reconstruction. No QQnecessity/coverage theorem.','prime':prime,'parameter_at':at,'character':char,'rank':rank,'source_descriptors':[[list(ix),j]for ix,j in descriptors],'column_indices':cc,'attempts':attempts,'accepted':accepted,'seconds':time.monotonic()-start};Path('work/2560_character_'+str(char)+'_series_lift.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));print('GF_FUNCTION_FIELD_SERIES_PROBE_FINISHED',report['status'],'SECONDS',time.monotonic()-start,flush=True)
