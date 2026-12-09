"""Independent Hermite discovery and full native positive-identity replay.

The reconstructed scalar q is a candidate input, not an assumed theorem.
Ordinary exact samples and matrix Taylor recurrence reconstruct polynomial
weights; two heldout samples screen candidates. ALL QQ[r,s] coefficients
must then agree. Existing2m-cell/40000bit/1mproduct/120s/600s/2GiB caps.
"""
import gc,gzip,hashlib,itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly,fmpq_mpoly_ctx,fmpz
from first_I_diagonal_quadratic_parent_rs_s_interpolation_matrix import build
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));samples=json.load(open(ROOT/'work/quadratic_parent_rs_rational_s_evaluation_candidates.json'));profile=archive('work/quadratic_parent_rs_modular_rational_s_prime1000000007_points512.json.gz');qc=json.load(open(ROOT/'work/quadratic_parent_rs_packed_decoded_Q_candidate.json'));Q=[fmpq(fmpz(c))for c in qc['Q']];q=fmpq_poly(Q);Dn=profile['numerator_degree'];assert q.degree()==profile['common_denominator_degree'];data=build();N=data['N'];assert data['variables']==samples['variables']and data['pinned_inputs']==samples['pinned_inputs'];prefix=samples['seconds'];available=samples['samples'];assert len(available)>=64
 heldout=available[-2:];ordinary=available[:-2];K=len(ordinary);L=Dn+1-K;assert 0<=L<=64;Dsource=max(p.degree()for p in data['polys']);maxorder=min(L,Dsource);print('HERMITE_RS_INPUT','N',N,'ordinary',K,'extraTaylor',L,'degree',Dn,'sample_prefix_seconds',prefix,flush=True)
 def mat(rows,ncols=0):
  if not rows:return fmpq_mat(0,ncols)
  assert len(rows)*len(rows[0])<=2000000;return fmpq_mat(rows)
 # Translate the source univariate polynomials at s=3 in bounded matrix blocks.
 trans=mat([[math.comb(d,k)*3**(d-k)if d>=k else 0 for d in range(Dsource+1)]for k in range(maxorder+1)]);taylor=[[None]*len(data['polys'])for _ in range(maxorder+1)]
 for begin in range(0,len(data['polys']),4096):
  signal.alarm(120);block=data['polys'][begin:begin+4096];P=mat([[poly[d]for poly in block]for d in range(Dsource+1)]);T=trans*P
  for k in range(maxorder+1):
   for j in range(len(block)):taylor[k][begin+j]=T[k,j]
  assert prefix+time.monotonic()-st<600
 Acoeff=[];Bcoeff=[]
 for k in range(maxorder+1):
  values=taylor[k];Acoeff.append(mat([[values[j]for j in row]for row in data['matrixids']]));Bcoeff.append(mat([[values[j]for j in row]for row in data['targetids']]))
 taylor.clear();gc.collect();at3=next(v for v in available if v['s']==3);X=[mat([[fmpq(v)for v in row]for row in at3['actual_candidate_weights']])];maximum_bits=0
 def scan(M):
  nonlocal maximum_bits
  for i in range(M.nrows()):
   for j in range(M.ncols()):c=M[i,j];maximum_bits=max(maximum_bits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())
  assert maximum_bits<=40000
 for k in range(1,L+1):
  signal.alarm(120);rhs=Bcoeff[k]if k<=maxorder else fmpq_mat(N,2)
  for j in range(1,min(k,maxorder)+1):rhs-=Acoeff[j]*X[k-j]
  scan(rhs);X.append(Acoeff[0].solve(rhs,algorithm='dixon'));scan(X[-1]);assert prefix+time.monotonic()-st<600;print('HERMITE_RS_EXACT_TAYLOR',k,'bits',maximum_bits,'seconds',time.monotonic()-st,flush=True)
 qt=[sum((Q[d]*math.comb(d,k)*3**(d-k)for d in range(k,len(Q))),fmpq(0))for k in range(L+1)];Y=[];V=[]
 for rec in ordinary:
  x=rec['s'];value=q(x);Y.append([value*fmpq(v)for row in rec['actual_candidate_weights']for v in row]);V.append([x**d for d in range(Dn+1)])
 for k in range(1,L+1):
  Nk=fmpq_mat(N,2)
  for j in range(k+1):Nk+=X[k-j]*qt[j]
  scan(Nk);Y.append([Nk[i,h]for i in range(N)for h in range(2)]);V.append([math.comb(d,k)*3**(d-k)if d>=k else 0 for d in range(Dn+1)])
 assert len(V)==Dn+1;Acoeff.clear();Bcoeff.clear();X.clear();gc.collect();signal.alarm(120);Vi=mat(V).inv();coeff=Vi*mat(Y);scan(coeff);print('HERMITE_RS_NUMERATOR_COEFFICIENTS','shape',[coeff.nrows(),coeff.ncols()],'bits',maximum_bits,'seconds',time.monotonic()-st,flush=True)
 for rec in heldout:
  x=rec['s'];value=q(x)
  assert all(sum((coeff[k,2*j+h]*x**k for k in range(Dn+1)),fmpq(0))==value*fmpq(rec['actual_candidate_weights'][j][h])for j in range(N)for h in range(2)),('Hermiteheldoutfailed',x)
 print('HERMITE_RS_BOTH_EXACT_HELDOUTS_PASS',[rec['s']for rec in heldout],flush=True);weights=[{},{}]
 for j,(i,aa,unused)in enumerate(data['variables']):
  for h in range(2):
   pp={(aa,k):coeff[k,2*j+h]for k in range(Dn+1)if coeff[k,2*j+h]}
   if pp:weights[h].setdefault(i,{}).update(pp)
 packed=[[ [i,[[a,b,str(c)]for(a,b),c in sorted(co.items())]]for i,co in sorted(wh.items())]for wh in weights];candidate={'status':'HERMITE_POLYNOMIAL_WEIGHT_CANDIDATE_BEFORE_FULL_NATIVE_REPLAY','Q':list(map(str,Q)),'positive_weights':packed,'pinned_inputs':data['pinned_inputs'],'exact_ordinary_sample_count':K,'extra_exact_Taylor_orders':L,'exact_heldout_points':[rec['s']for rec in heldout],'maximum_coefficient_bits':maximum_bits,'sample_prefix_seconds':prefix,'seconds':time.monotonic()-st};path=ROOT/'work/quadratic_parent_rs_Hermite_polynomial_weight_candidate.json.gz';write_new_archive(path,candidate);del coeff,Vi,Y,V;gc.collect()
 # Full original bivariate polynomial identities: this is the proof stage.
 signal.alarm(120);src=json.load(open(ROOT/'work/quadratic_parent_rs_unit_congruence_full495_first_complete.json'));ctx=fmpq_mpoly_ctx.get(('r','s'));zero=ctx.constant(0);rows={};used=sorted(set(weights[0])|set(weights[1]))
 for i in used:
  rec=src['row_files'][i];raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];rows[i]={tuple(m):ctx.from_dict({(a,b):fmpq(c)for a,b,c in co})for m,co in json.loads(gzip.decompress(raw))['actual_unit_normalized_phase_coefficients']}
 targets=[{tuple(m):ctx.from_dict({(a,b):fmpq(c)for a,b,c in co})for m,co in src['actual_unit_normalized_original_P_L_targets'][i]}for i in [0,2]];qq=ctx.from_dict({(0,k):c for k,c in enumerate(Q)if c});products=0;degrees=[0,0]
 def bound(poly):
  nonlocal maximum_bits
  dd=poly.to_dict();assert len(dd)<=100000
  for j,d in enumerate(poly.degrees()):degrees[j]=max(degrees[j],int(d));assert d<=24000
  for c in dd.values():maximum_bits=max(maximum_bits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())
  assert maximum_bits<=40000;return poly
 for h in range(2):
  signal.alarm(120);replay={}
  for i,co in weights[h].items():
   W=ctx.from_dict(co)
   for m,F in rows[i].items():products+=1;assert products<=1000000;replay[m]=bound(replay.get(m,zero)+bound(W*F))
  assert all(replay.get(m,zero)==qq*F for m,F in targets[h].items());assert all(m in targets[h]or not v for m,v in replay.items());assert prefix+time.monotonic()-st<600;print('HERMITE_RS_FULL_NATIVE_QQ_RS_REPLAY_PASS',h,'products',products,'degrees',degrees,'bits',maximum_bits,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_GENERAL_QUADRATIC_PARENT_POSITIVE_Q_PL_E_M_IDENTITIES','Q_in_s':list(map(str,Q)),'positive_weights':packed,'all_two_times210_phase_and_all_r_s_coefficients_exact':True,'native_polynomial_products':products,'native_max_parameter_degrees':degrees,'native_max_coefficient_bits':maximum_bits,'source_necessary_Pf_rows':{str(i):src['row_files'][i]for i in used},'pinned_inputs':data['pinned_inputs'],'discovery':'Exact791QQsamplesandmatrixTaylorrecurrence/Hermite134squareinterpolationonlydiscoverweights. Fullnativebivariatepolynomialreplayistheevidence. Allmatrixallocations<=2mcells;backendproductsuninstrumented.','scope':'Workingn!=-1,0,1,3;158alreadyhandlesn1. OriginalmainPunitandQ(s)unitforceoriginalThreeL. ClosedQrootsstillOPEN.','sample_prefix_seconds':prefix,'seconds':time.monotonic()-st};write_new_archive(ROOT/'research_inputs/first_I_diagonal_general_quadratic_parent_rs_positive_E_M_Hermite_weights.json.gz',out);signal.alarm(0);return out

if __name__=='__main__':run()
