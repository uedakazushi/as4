from pathlib import Path
import json,itertools,time,sys,collections,hashlib
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,nmod_mat
st=time.monotonic();p=Path('work/4737_generic_source_block_rank_profile.py');source=p.read_text().split('for degree in [3,4]:')[0];env={'__name__':'universal_Q_syzygy','__file__':str(p.resolve())};exec(compile(source,str(p),'exec'),env);Q=env['Q'];ctx=env['ctx'];V=env['v'];prime=1000000007;pc=fmpq_mpoly_ctx.get(('x','y','t'));base=[q*V[k] for q in Q for k in range(12)];qd=[q.to_dict() for q in Q];history=[]
def qmod(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
for degree in range(3):
 pm=[tuple(w.count(j) for j in range(3)) for d in range(degree+1) for w in itertools.combinations_with_replacement(range(3),d)];width=len(pm);unknown=180*width;rowmap={}
 for qi,d in enumerate(qd):
  for vk in range(12):
   for mi,mon in enumerate(pm):
    col=(12*qi+vk)*width+mi
    for ex,c in d.items():
     vv=sum(int(ex[j])<<(4*j) for j in range(12))+(1<<(4*vk));key=(vv,)+tuple(int(ex[12+j])+mon[j] for j in range(3));row=rowmap.setdefault(key,{});row[col]=row.get(col,fmpq(0))+c
 rows=[{j:c for j,c in r.items() if c} for r in rowmap.values()];original_rows=len(rows);inc=[[] for _ in range(unknown)]
 for i,r in enumerate(rows):
  for j in r:inc[j].append(i)
 queue=collections.deque(i for i,r in enumerate(rows) if len(r)==1);forced=set()
 while queue:
  i=queue.popleft()
  if len(rows[i])!=1:continue
  j,c=next(iter(rows[i].items()));assert c
  if j in forced:continue
  forced.add(j)
  for a in inc[j]:
   if j in rows[a]:del rows[a][j]
   if len(rows[a])==1:queue.append(a)
 variables=[j for j in range(unknown) if j not in forced];unique={}
 for r in rows:
  if not r:continue
  items=sorted(r.items());co=items[0][1];key=tuple((j,str(c/co)) for j,c in items);unique[key]={j:c/co for j,c in items}
 rows=list(unique.values());summary={'degree':degree,'original_unknowns':unknown,'original_equations':original_rows,'forced_zero_variables':len(forced),'remaining_unknowns':len(variables),'deduplicated_equations':len(rows)};print('UNIVERSAL_POLYNOMIAL_SYZYGY_SYSTEM',summary,time.monotonic()-st,flush=True)
 if not variables:summary.update(polynomial_kernel_dimension=0,evaluation_field_rank=0);history.append(summary);continue
 gfrows=[{j:qmod(c) for j,c in r.items()} for r in rows];M=nmod_mat([[r.get(j,0) for j in variables] for r in gfrows],prime);E,rank=M.rref();rank=int(rank);piv=[next(j for j in range(len(variables)) if E[i,j]) for i in range(rank)];free=[j for j in range(len(variables)) if j not in set(piv)];summary['polynomial_kernel_dimension']=len(free);print('POLYNOMIAL_SYZYGY_GF_NULLITY',degree,rank,len(free),time.monotonic()-st,flush=True)
 if not free:summary['evaluation_field_rank']=0;history.append(summary);continue
 chosen=None
 for point in [[2,3,7],[3,5,7],[2,5,11]]:
  values=[__import__('functools').reduce(lambda a,b:a*b%prime,(pow(point[k],mon[k],prime) for k in range(3)),1) for mon in pm];evaluated=[]
  for f in free:
   v=[0]*180;j=variables[f];v[j//width]=values[j%width]
   for i,k in enumerate(piv):
    j=variables[k];v[j//width]=(v[j//width]-int(E[i,f])*values[j%width])%prime
   evaluated.append(v)
  EV=nmod_mat(evaluated,prime).transpose();RE,rho=EV.rref();rho=int(rho)
  if chosen is None or rho>chosen[0]:chosen=(rho,point,RE,EV)
  if rho==15:break
 rho,point,RE,EV=chosen;summary.update(evaluation_field_rank=rho,evaluation_point=point);history.append(summary);Path('work/4742_universal_syzygy_search_history.json').write_text(json.dumps(history,indent=2)+'\n');print('POLYNOMIAL_SYZYGY_EVALUATION_RANK',degree,rho,point,time.monotonic()-st,flush=True)
 if rho<15:continue
 assert rho==15;selected_kernel=[next(j for j in range(len(free)) if RE[i,j]) for i in range(15)];selected_free=[free[j] for j in selected_kernel];transpose=nmod_mat([[M[i,j] for i in range(len(rows))] for j in piv],prime);RR,rk=transpose.rref();assert int(rk)==rank;selected_rows=[next(j for j in range(len(rows)) if RR[i,j]) for i in range(rank)];minor=nmod_mat([[M[i,j] for j in piv] for i in selected_rows],prime);det=int(minor.det());assert det;A=fmpq_mat([[rows[i].get(variables[j],0) for j in piv] for i in selected_rows]);B=fmpq_mat([[-rows[i].get(variables[j],0) for j in selected_free] for i in selected_rows]);print('UNIVERSAL_SYZYGY_QQ_DIXON_READY',degree,rank,15,time.monotonic()-st,flush=True);X=A.solve(B,algorithm='dixon');assert A*X==B;solutions=[];evaluated_QQ=[]
 for c,f in enumerate(selected_free):
  data=[{} for _ in range(180)];j=variables[f];data[j//width][pm[j%width]]=fmpq(1)
  for i,k in enumerate(piv):
   if X[i,c]:j=variables[k];data[j//width][pm[j%width]]=X[i,c]
  polynomials=[pc.from_dict(d) for d in data];total=ctx.constant(0)
  for j,d in enumerate(data):
   if d:total+=ctx.from_dict({(0,)*12+mon:co for mon,co in d.items()})*base[j]
  assert not total,('UNIVERSAL_QQ_SYZYGY_COEFFICIENT_NONZERO',c);solutions.append([str(v) for v in polynomials]);ev=[fmpq(0)]*180
  for j,d in enumerate(data):
   for mon,co in d.items():ev[j]+=co*point[0]**mon[0]*point[1]**mon[1]*point[2]**mon[2]
  evaluated_QQ.append(ev);print('PASS_UNIVERSAL_QQ_POLYNOMIAL_LINEAR_SYZYGY',c,time.monotonic()-st,flush=True)
 GF=nmod_mat([[qmod(v) for v in row] for row in evaluated_QQ],prime);R,rk=GF.rref();assert int(rk)==15;columns=[next(j for j in range(180) if R[i,j]) for i in range(15)];det15=int(nmod_mat([[GF[i,j] for j in columns] for i in range(15)],prime).det());assert det15
 report={'status':'PASS_FIFTEEN_UNIVERSAL_QQ_XYT_POLYNOMIAL_LINEAR_SYZYGIES_GENERICALLY_INDEPENDENT','degree_bound':degree,'coefficient_variable_order':['x','y','t'],'generator_order':'Q0*V0,...,Q0*V11,Q1*V0,...,Q14*V11','linear_syzygy_coefficient_polynomials':solutions,'all_fifteen_original_QQ_V_XYT_polynomial_sums_zero':True,'generic_independence_positive_minor':{'prime':prime,'parameter_point':point,'source_coordinate_rows':columns,'determinant':det15},'search_history':history,'discovery_coefficient_matrix_positive_minor':{'prime':prime,'rank':rank,'determinant':det,'rows':selected_rows,'unknowns':[variables[j] for j in piv],'free_chosen_unknowns':[variables[j] for j in selected_free]},'source_hashes':{p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in ['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']},'limitations':'Universal syzygies only; self-dual cubic pairing and full source rank upper not yet proved','seconds':time.monotonic()-st};Path('work/4742_universal_quadric_linear_syzygies.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True);break
else:
 Path('work/4742_universal_syzygy_search_history.json').write_text(json.dumps(history,indent=2)+'\n');print('NO_COMPLETE_POLYNOMIAL_SYZYGY_BASIS_THROUGH_DEGREE_TWO_NOT_NONEXISTENCE',time.monotonic()-st,flush=True)
