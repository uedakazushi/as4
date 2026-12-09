from pathlib import Path
import json,time,math,sys
from flint import fmpq_poly,fmpq_mat,nmod_mat,fmpq
st=time.monotonic();ns={'__name__':'tau2_six_original_source_prefix'};text=Path('work/6240_tau2_six_membership_matrix.py').read_text();exec(compile(text.split('prime=1000000007')[0],'fresh_six_source_prefix','exec'),ns);raw,rows=ns['C'],ns['rows'];assert len(raw)==816 and len(rows)==126
mod=fmpq_poly([1,-6,18,-6,1]);assert mod.gcd(mod.derivative()).degree()==0;prime,at=1009,181;assert not(int(mod(at))%prime)
columns=[]
for col in raw:
 cc={}
 for row,dd in col.items():
  p=fmpq_poly([dd.get(j,0)for j in range(max(dd)+1)])%mod
  if p:cc[row]=p
 columns.append(cc)
free=[0,1,2,4,5];target=813
def ev(c,row):
 p=c.get(row,fmpq_poly([]));v=p(at);assert int(v.denominator)%prime;return int(v.numerator)*pow(int(v.denominator),-1,prime)%prime
order=sorted(range(810),key=lambda j:(len(columns[j]),sum(len(str(c))for p in columns[j].values()for c in p.coeffs()),j));options=order+[810+j for j in free];V=nmod_mat([[ev(columns[j],r)for j in options]for r in rows],prime);RR,rank=V.rref();piv=[next(j for j in range(len(options))if RR[i,j])for i in range(rank)];chosen=[options[j]for j in piv];actual=[j for j in chosen if j<810];assert rank==122 and len(actual)==117 and chosen[-5:]==[810+j for j in free],('UNEXPECTED_QUARTIC_RANK',rank,len(actual))
R,rank=nmod_mat([[ev(columns[j],r)for r in rows]for j in chosen],prime).rref();assert rank==122;minor=[rows[next(j for j in range(len(rows))if R[i,j])]for i in range(rank)];print('QUARTIC_EXACT_BLOCK_SOLVE_START',len(chosen)*4,'selected_source117_free5','seconds',time.monotonic()-st,flush=True)
xi=fmpq_poly([0,1]);powers=[xi**j%mod for j in range(4)]
def expanded(keys,rowkeys):
 A=fmpq_mat(4*len(rowkeys),4*len(keys))
 for i,r in enumerate(rowkeys):
  for j,c in enumerate(keys):
   p=columns[c].get(r,fmpq_poly([]))
   for e in range(4):
    pe=p*powers[e]%mod
    for b,co in enumerate(pe.coeffs()):A[4*i+b,4*j+e]=co
 return A
M=expanded(chosen,minor);T=fmpq_mat(4*len(minor),1)
for i,r in enumerate(minor):
 for b,c in enumerate(columns[target].get(r,fmpq_poly([])).coeffs()):T[4*i+b,0]=c
X=M.solve(T);assert M*X==T;print('QUARTIC_EXACT_BLOCK_SOLVE_PASS','seconds',time.monotonic()-st,flush=True)
coefficients=[fmpq_poly([X[4*j+b,0]for b in range(4)])for j in range(len(chosen))]
for r in rows:
 value=sum((columns[j].get(r,fmpq_poly([]))*c for j,c in zip(chosen,coefficients)),fmpq_poly([]))%mod
 assert value==columns[target].get(r,fmpq_poly([])),('QUARTIC_ALLROW_MEMBERSHIP_REJECT',r)
unselected=min(set(rows)-set(minor));original=columns[target].get(unselected,fmpq_poly([]));assert original+1!=sum((columns[j].get(unselected,fmpq_poly([]))*c for j,c in zip(chosen,coefficients)),fmpq_poly([]))%mod,'ACTUAL_UNSELECTED_NF_TARGET_CORRUPTION_NOT_REJECTED'
L=[fmpq_poly([])for _ in range(6)];L[3]=fmpq_poly([1])
for j,c in zip(free,coefficients[-5:]):L[j]=-c
globalL=json.load(open('work/6273_tau2_last_global_linear_and_natural_split.json'))['global_last_primitive_linear_coefficients_in_six_coordinates']
for a,b in zip(L,globalL):
 n=fmpq_poly(list(map(fmpq,b['n'])));d=fmpq_poly(list(map(fmpq,b['d'])));assert not (a*d-n)%mod
# Earlier source transformations and the natural frame/geometry remain units here.
for filename,fields in [('6217_tau2_initial_nine_univariate_kernel',['native_denominator_union_radical']),('6218_tau2_nine_univariate_source',['all_removed_content_union_radical']),('6233_tau2_six_univariate_source',['new_D_K_and_content_union_radical']),('6276_tau2_two_geometry_domain_gcd',['gcd_radical'])]:
 obj=json.load(open('work/'+filename+'.json'))
 for field in fields:assert fmpq_poly(list(map(fmpq,obj[field]))).gcd(mod).degree()==0,('PRIOR_SOURCE_DOMAIN_NOT_UNIT',filename,field)
out={'status':'PASS_ALL_FOUR_CLOSED_LAST_QUARTIC_EXCEPTION_FIBRES_ORIGINAL_CANDIDATES_FORCED_IN_NATURAL_NON_AS_FIVE_SPACE','modulus':list(map(str,mod.coeffs())),'source':{'original_actual_source_count':810,'selected_actual_source_indices':actual,'free_Pw_indices':free,'target_Pw_index':3,'minor_rows':minor,'all_rows':rows},'selected_square_QQ_matrix_size':488,'exact_NF_coefficients':[list(map(str,p.coeffs()))for p in coefficients],'all126_NF_rows_all504_QQ_components_verified':True,'actual_unselected_same_coefficients_target_constant_plus_one_rejected':unselected,'necessary_linear_row_equals_global_h3_monic_row':True,'all_prior_source_domains_and_natural_geometry_are_units_mod_quartic':True,'all_closed_roots_covered_by_monic_squarefree_quotient_algebra':True,'AS_absence_by_parent768_plane_or_parent779_global_families':True,'scope':'ALL four κ roots of κ4−6κ3+18κ²−6κ+1 atτ2, specified originalchart. Oldinitial/middle unit domains checked coprime, lastnewNF4linearidentity covers quartic without dividing it. Naturalframe/genericgeometric membership parents forceknownNONASplane/Z±. No wholeτ2/fullAS4 completion asserted.','seconds':time.monotonic()-st}
Path('work/6277_tau2_last_quartic_exception_exact.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True)
