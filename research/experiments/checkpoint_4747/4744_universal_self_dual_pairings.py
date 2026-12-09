from pathlib import Path
import sys,json,itertools,time,hashlib,runpy
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();reduce_constraints=runpy.run_path('work/4743_exact_binomial_constraint_reduction.py')['reduce_constraints'];rec=json.load(open('work/4743_universal_quadric_linear_syzygies.json'));assert rec['status']=='PASS_FIFTEEN_UNIVERSAL_QQ_XYT_POLYNOMIAL_LINEAR_SYZYGIES_GENERICALLY_INDEPENDENT';pc=fmpq_mpoly_ctx.get(('x','y','t'));polys=[[fmpq_mpoly(s,pc) for s in row] for row in rec['linear_syzygy_coefficient_polynomials']];Sco=[[[polys[l][12*a+k] for l in range(15)] for a in range(15)] for k in range(12)];Sd=[[[p.to_dict() for p in row] for row in mat] for mat in Sco];prime=1000000007;history=[]
def qmod(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
point=[2,3,7];J=[[[sum(qmod(co)*point[0]**ex[0]*point[1]**ex[1]*point[2]**ex[2] for ex,co in p.to_dict().items())%prime for p in row] for row in mat] for mat in Sco];point_rows=[]
for k in range(12):
 for i in range(15):
  for l in range(i,15):
   row=[0]*225
   for a in range(15):row[15*i+a]=(row[15*i+a]+J[k][a][l])%prime;row[15*l+a]=(row[15*l+a]+J[k][a][i])%prime
   point_rows.append(row)
P=nmod_mat(point_rows,prime);R,rk=P.rref();assert int(rk)==222;pivpoint=[next(j for j in range(225) if R[i,j]) for i in range(222)];PP=nmod_mat([[P[i,j] for i in range(1440)] for j in pivpoint],prime);RR,rk=PP.rref();rp=[next(j for j in range(1440) if RR[i,j]) for i in range(222)];detpoint=int(nmod_mat([[P[i,j] for j in pivpoint] for i in rp],prime).det());assert detpoint;point_upper={'prime':prime,'parameter_point':point,'rows':rp,'columns':pivpoint,'determinant':detpoint,'rank_lower':222,'generic_kernel_dimension_at_most':3}
for degree in range(3):
 pm=[tuple(w.count(j) for j in range(3)) for d in range(degree+1) for w in itertools.combinations_with_replacement(range(3),d)];width=len(pm);unknown=225*width;rowmap={}
 for k in range(12):
  for i in range(15):
   for l in range(i,15):
    for a in range(15):
     for base,d in [(15*i+a,Sd[k][a][l]),(15*l+a,Sd[k][a][i])]:
      if not d:continue
      for mi,mon in enumerate(pm):
       col=base*width+mi
       for ex,c in d.items():
        key=(k,i,l)+tuple(int(ex[j])+mon[j] for j in range(3));row=rowmap.setdefault(key,{});row[col]=row.get(col,fmpq(0))+c
 rows=[{j:c for j,c in r.items() if c} for r in rowmap.values()];original_rows=len(rows);variables,lift,rows,reduction_stats=reduce_constraints(rows,unknown);summary={'degree':degree,'original_unknowns':unknown,'original_equations':original_rows,'forced_zero_variables':reduction_stats['forced_zero_original_variables'],'binomial_unions':reduction_stats['binomial_unions'],'binomial_passes':reduction_stats['passes'],'remaining_unknowns':len(variables),'deduplicated_equations':len(rows)};print('UNIVERSAL_POLYNOMIAL_SYZYGY_SYSTEM',summary,time.monotonic()-st,flush=True)
 if not variables:summary.update(polynomial_kernel_dimension=0,evaluation_field_rank=0);history.append(summary);continue
 gfrows=[{j:qmod(c) for j,c in r.items()} for r in rows];M=nmod_mat([[r.get(j,0) for j in variables] for r in gfrows],prime);E,rank=M.rref();rank=int(rank);piv=[next(j for j in range(len(variables)) if E[i,j]) for i in range(rank)];free=[j for j in range(len(variables)) if j not in set(piv)];summary['polynomial_kernel_dimension']=len(free);print('POLYNOMIAL_SYZYGY_GF_NULLITY',degree,rank,len(free),time.monotonic()-st,flush=True)
 if not free:summary['evaluation_field_rank']=0;history.append(summary);continue
 chosen=None
 for point in [[2,3,7],[3,5,7],[2,5,11]]:
  values=[__import__('functools').reduce(lambda a,b:a*b%prime,(pow(point[k],mon[k],prime) for k in range(3)),1) for mon in pm];evaluated=[]
  for f in free:
   v=[0]*225;coefs={variables[f]:1}
   for i,k in enumerate(piv):
    co=-int(E[i,f])%prime
    if co:coefs[variables[k]]=co
   for root,co in coefs.items():
    for j,w in lift[root]:v[j//width]=(v[j//width]+co*qmod(w)*values[j%width])%prime
   evaluated.append(v)
  EV=nmod_mat(evaluated,prime).transpose();RE,rho=EV.rref();rho=int(rho)
  if chosen is None or rho>chosen[0]:chosen=(rho,point,RE,EV)
  if rho==3:break
 rho,point,RE,EV=chosen;summary.update(evaluation_field_rank=rho,evaluation_point=point);history.append(summary);Path('work/4744_universal_syzygy_search_history.json').write_text(json.dumps(history,indent=2)+'\n');print('POLYNOMIAL_SYZYGY_EVALUATION_RANK',degree,rho,point,time.monotonic()-st,flush=True)
 if rho<3:continue
 assert rho==3;selected_kernel=[next(j for j in range(len(free)) if RE[i,j]) for i in range(3)];selected_free=[free[j] for j in selected_kernel];
 if rank:
  transpose=nmod_mat([[M[i,j] for i in range(len(rows))] for j in piv],prime);RR,rk=transpose.rref();assert int(rk)==rank;selected_rows=[next(j for j in range(len(rows)) if RR[i,j]) for i in range(rank)];minor=nmod_mat([[M[i,j] for j in piv] for i in selected_rows],prime);det=int(minor.det());assert det;A=fmpq_mat([[rows[i].get(variables[j],0) for j in piv] for i in selected_rows]);B=fmpq_mat([[-rows[i].get(variables[j],0) for j in selected_free] for i in selected_rows]);print('UNIVERSAL_SYZYGY_QQ_DIXON_READY',degree,rank,3,time.monotonic()-st,flush=True);X=A.solve(B,algorithm='dixon');assert A*X==B
 else:
  selected_rows=[];det=1;X=fmpq_mat(0,3)
 solutions=[];evaluated_QQ=[]
 for c,f in enumerate(selected_free):
  data=[{} for _ in range(225)];coefs={variables[f]:fmpq(1)}
  for i,k in enumerate(piv):
   if X[i,c]:coefs[variables[k]]=X[i,c]
  for root,co in coefs.items():
   for j,w in lift[root]:
    value=co*w
    if value:data[j//width][pm[j%width]]=value
  polynomials=[pc.from_dict(d) for d in data];matrix=[polynomials[15*i:15*i+15] for i in range(15)]
  for k in range(12):
   for i in range(15):
    for l in range(i,15):
     value=sum((matrix[i][a]*Sco[k][a][l]+matrix[l][a]*Sco[k][a][i] for a in range(15)),pc.constant(0));assert not value,('SELF_DUALITY_POLYNOMIAL_NONZERO',c,k,i,l)
  solutions.append([str(v) for v in polynomials]);ev=[fmpq(0)]*225
  for j,d in enumerate(data):
   for mon,co in d.items():ev[j]+=co*point[0]**mon[0]*point[1]**mon[1]*point[2]**mon[2]
  evaluated_QQ.append(ev);print('PASS_UNIVERSAL_QQ_POLYNOMIAL_SELF_DUAL_PAIRING',c,time.monotonic()-st,flush=True)
 GF=nmod_mat([[qmod(v) for v in row] for row in evaluated_QQ],prime);R,rk=GF.rref();assert int(rk)==3;columns=[next(j for j in range(225) if R[i,j]) for i in range(3)];det15=int(nmod_mat([[GF[i,j] for j in columns] for i in range(3)],prime).det());assert det15
 Hmat=[]
 for solution in solutions:
  pols=[fmpq_mpoly(s,pc) for s in solution];vals=[]
  for p in pols:vals.append(sum(qmod(co)*point[0]**ex[0]*point[1]**ex[1]*point[2]**ex[2] for ex,co in p.to_dict().items())%prime)
  Hmat.append(nmod_mat([vals[15*i:15*i+15] for i in range(15)],prime))
 candidates=list(itertools.product([-1,0,1],repeat=3));best=None
 for weights in candidates:
  if not any(weights):continue
  H=nmod_mat(15,15,prime)
  for a,B in zip(weights,Hmat):H=H+a*B
  determinant=int(H.det())
  if determinant:
   score=sum(len(fmpq_mpoly(s,pc).to_dict()) for w,solution in zip(weights,solutions) if w for s in solution)
   if best is None or score<best[0]:best=(score,list(weights),determinant)
 assert best is not None
 report={'status':'PASS_THREE_UNIVERSAL_QQ_XYT_SELF_DUAL_PAIRINGS_GENERICALLY_INDEPENDENT','degree_bound':degree,'generic_pairing_dimension_upper_positive_minor':point_upper,'invertible_pairing_combination':{'weights':best[1],'prime':prime,'parameter_point':point,'determinant':best[2]},'source_syzygy_literal_sha256':hashlib.sha256(Path('work/4743_universal_quadric_linear_syzygies.json').read_bytes()).hexdigest(),'coefficient_variable_order':['x','y','t'],'generator_order':'H00,H01,...,H0_14,H10,...,H14_14','self_dual_pairing_entry_polynomials':solutions,'all_self_duality_polynomial_equations_zero':True,'generic_independence_positive_minor':{'prime':prime,'parameter_point':point,'source_coordinate_rows':columns,'determinant':det15},'search_history':history,'discovery_coefficient_matrix_positive_minor':{'prime':prime,'rank':rank,'determinant':det,'rows':selected_rows,'unknowns':[variables[j] for j in piv],'free_chosen_unknowns':[variables[j] for j in selected_free]},'source_hashes':{p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in ['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']},'limitations':'Universal self-dual pairings only; generic cubic algebra closure and full source rank upper remain open','seconds':time.monotonic()-st};Path('work/4744_universal_quadric_linear_syzygies.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True);break
else:
 Path('work/4744_universal_syzygy_search_history.json').write_text(json.dumps(history,indent=2)+'\n');print('NO_COMPLETE_PAIRING_BASIS_THROUGH_DEGREE_TWO_NOT_NONEXISTENCE',time.monotonic()-st,flush=True)
