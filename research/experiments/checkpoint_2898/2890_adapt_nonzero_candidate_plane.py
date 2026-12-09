from pathlib import Path
import json,time,sympy as s
start=time.monotonic();xi,eta,rho,t=s.symbols('xi eta rho t',real=True);data=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N0=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in data['canonical_kernel']]);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());model=[s.expand(s.sympify(c,locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t))for c in model['coordinates']];T=s.eye(12)
for j in range(12):
 if j in[0,9,11]:continue
 a=s.factor(s.diff(model[j],t));b=s.factor(model[j].subs(t,0));assert s.expand(model[j]-a*t-b)==0;T[j,9]=a;T[j,11]=b
assert s.cancel(T.det())==1;N=(N0*T).applyfunc(s.cancel);steps=[]
for j in[9,11]:
 for iteration in range(10):
  degree=max(s.degree(c,xi)if c else -1 for c in N[:,j])
  if degree<=1:break
  lead=s.Matrix([s.Poly(c,xi,domain=s.QQ.frac_field(eta)).coeff_monomial(xi**degree)for c in N[:,j]]);row=next(k for k in range(66)if N[k,0]);co=s.cancel(lead[row]/N[row,0]);
  if any(s.cancel(a-co*b)!=0 for a,b in zip(lead,N[:,0])):break
  factor=co*xi**degree;N[:,j]=(N[:,j]-factor*N[:,0]).applyfunc(s.cancel);T[:,j]=(T[:,j]-factor*T[:,0]).applyfunc(s.cancel);steps.append({'column':j,'subtract_column0_factor':str(factor)})
assert all(s.cancel(c)==0 for c in N-N0*T);assert s.cancel(T.det())==1 and T[11,:]==s.eye(12)[11,:]and T[9,:]==s.eye(12)[9,:];degrees=[max(s.degree(c,xi)if c else -1 for c in N[:,j])for j in range(12)];print('B_PARTIAL_MODEL_DEFECT_BASIS_DEGREES',degrees,'SHIFT_STEPS',steps,'DENOMINATORS',sorted({str(c.as_numer_denom()[1])for c in N}),time.monotonic()-start,flush=True)
new_model=(T.inv()*s.Matrix(model)).applyfunc(s.factor);print('NEW_FREE_U0_MODEL',new_model[0]);assert all(new_model[j]==0 for j in range(12)if j not in[0,9,11]);assert new_model[9]==t and new_model[11]==1
out={'status':'EXACT_INVERTIBLE_NONZERO_CANDIDATE_DEFECT_COORDINATES','scope':'Nine candidate plane equations become coordinate defects, but their necessity is NOT assumed or yet proved.','canonical_kernel':[[str(c)for c in row]for row in N.tolist()],'compact_change_from_reduced':[[str(c)for c in row]for row in T.tolist()],'determinant':'1','preserved_coordinates':[9,11],'defect_indices':[1,2,3,4,5,6,7,8,10],'candidate_remaining_U0':str(new_model[0]),'candidate_t_quadratic':'t^2+xi*t+eta','xi_degrees':list(map(int,degrees)),'column0_shift_steps':steps,'seconds':time.monotonic()-start};Path('work/2890_adapted_nonzero_candidate_kernel.json').write_text(json.dumps(out,indent=2)+'\n')
