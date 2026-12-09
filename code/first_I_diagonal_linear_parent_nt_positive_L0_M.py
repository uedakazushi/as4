"""Exact QQ[n,t] positivePf identities with separate scalar multipliers.

Finite source-only Schur discovery chooses actualindices only. A fresh
constantQQ solve and ALL phase/n/t coefficients prove the identities.
Native24000degree/40000bit/100kterms/1mproducts;2m matrixcells;
120s per target replay/600s/2GiB. No backend productcount claimed.
"""
import gzip,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_linear_parent_n_t_kernel_full_Pf_source.json'));td=json.load(open(ROOT/'work/first_I_diagonal_linear_parent_preconditioned_PL_targets.json'));g=archive('research_inputs/first_I_diagonal_linear_parent_nt_positive_L0_M_actual_indices.json.gz');ctx=fmpq_mpoly_ctx.get(('n','t'));zero=ctx.constant(0);qz=fmpq(0);p=g['p'];rows=[]
 for rec in s['row_files']:
  raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];rows.append({tuple(m):{(a,b):fmpq(v)for a,b,v in co}for m,co in json.loads(gzip.decompress(raw))['actual_unit_normalized_phase_coefficients']})
 targets=[{tuple(m):{(a,b):fmpq(v)for a,b,v in co}for m,co in row}for row in td['actual_unit_normalized_targets']];selectors=sorted(g['individual_target_positive_selectors'],key=lambda s:s['target_index']);assert len(selectors)==2;Q=[[v if v<=p//2 else v-p for v in sel['annihilator']['coefficients']]for sel in selectors]
 while Q[0]and Q[0][-1]==0:Q[0].pop()
 while Q[1]and Q[1][-1]==0:Q[1].pop()
 assert Q==[[-2,1],[-2,0,1]],Q;variables=[g['actual_Pf_nshift_tshift_variables'][j]for j in g['source_square_variable_indices']];equations=[(tuple(m),a,b)for m,a,b in g['source_square_coefficient_equations']];N=len(variables);assert N==len(equations)and N*N<=2000000
 def coeff(i,na,tb,m,a,b):return rows[i].get(m,{}).get((a-na,b-tb),qz)if a>=na and b>=tb else qz
 A=fmpq_mat([[coeff(i,na,tb,m,a,b)for i,na,tb in variables]for m,a,b in equations]);B=fmpq_mat([[sum((fmpq(c)*tar.get(m,{}).get((a,b-k),qz)for k,c in enumerate(q)if c and b>=k),qz)for q,tar in zip(Q,targets)]for m,a,b in equations]);print('GENERAL_LINEAR_NT_CONSTANTQQ_POSITIVE_SYSTEM',N,'cells',N*N,'q',Q,'seconds',time.monotonic()-st,flush=True);signal.alarm(120);X=A.solve(B,algorithm='dixon');print('GENERAL_LINEAR_NT_DIXON_FINISHED','seconds',time.monotonic()-st,flush=True);weights=[{}for h in range(2)];bits=0
 for j,(i,na,tb)in enumerate(variables):
  for h in range(2):
   c=X[j,h];bits=max(bits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert bits<=40000
   if c:weights[h].setdefault(i,{})[(na,tb)]=c
 native_rows=[{m:ctx.from_dict(co)for m,co in row.items()}for row in rows];native_targets=[{m:ctx.from_dict(co)for m,co in row.items()}for row in targets];products=0;maxdegree=[0,0];maxbits=bits
 def bound(c):
  nonlocal maxbits
  dd=c.to_dict();assert len(dd)<=100000
  for j,d in enumerate(c.degrees()):maxdegree[j]=max(maxdegree[j],int(d));assert d<=24000
  for v in dd.values():maxbits=max(maxbits,abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length())
  assert maxbits<=40000;return c
 allW=[];mons=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)]
 for h in range(2):
  signal.alarm(120);replay={};W={i:ctx.from_dict(co)for i,co in weights[h].items()}
  for i,weight in W.items():
   for m,c in native_rows[i].items():products+=1;assert products<=1000000;replay[m]=bound(replay.get(m,zero)+bound(weight*c))
  q=ctx.from_dict({(0,k):fmpq(c)for k,c in enumerate(Q[h])if c});assert all(replay.get(m,zero)==q*native_targets[h].get(m,zero)for m in mons);assert time.monotonic()-st<600;allW.append([[i,[[int(a),int(b),str(v)]for(a,b),v in sorted(co.items())]]for i,co in sorted(weights[h].items())]);print('GENERAL_LINEAR_NT_ALL210_PHASE_POLYNOMIAL_REPLAY_PASS',h,'products',products,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_GENERAL_LINEAR_PARENT_POLYNOMIAL_POSITIVE_PF_IDENTITIES_FOR_L0_AND_M','target_labels':['P*L0','P*(3L1+nL0)'],'actual_target_scalar_polynomials_in_t':Q,'identity':'q_h(t)*unit_normalized_actualP*Ltarget_h=sum W_hi(n,t)*unit_normalized_actualoriginalPf_i','actual_positive_polynomial_weights':allW,'all_two_times210_phase_n_t_polynomial_coefficients_replayed_exact':True,'actual_original_Pf_labels':s['original_Pf_labels'],'candidate_constant_QQ_dimension':N,'candidate_constant_QQ_matrix_cells':N*N,'native_replay_products':products,'native_max_parameter_degrees':maxdegree,'native_max_coefficient_bit_length':maxbits,'backend_internal_product_count':'UninstrumentedconstantQQDixon;freshnativefullcoefficientreplayisproof','working_scope':'n!=-1,0,1,3,t(t2-4)unit;158alreadyhandlesn1. L0/L2 necessaryALLregularclosedt;L1 necessaryawayt2=2. Generalnclosedt2=2 L1 notyetclaimed.','seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_linear_parent_nt_positive_L0_M.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'products',products,'degrees',maxdegree,'bits',maxbits,flush=True);return out

if __name__=='__main__':run()
