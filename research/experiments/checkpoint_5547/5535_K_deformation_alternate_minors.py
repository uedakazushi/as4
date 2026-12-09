from pathlib import Path
exec(Path('work/5534_K_deformation_homogeneous_point_normalization.py').read_text())
from apolar_finite_filtration_basis_trace import certify
from exact_iterated_quadratic_algebra import full_norm
from flint import fmpq_mpoly
p=1009;im=469
assert(im*im+1)%p==0
def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def pol(pp,at):return sum(rat(c)*pow(at[0],int(ex[0]),p)*pow(at[1],int(ex[1]),p)for ex,c in pp.to_dict().items())%p
def base(v,at):return(pol(v.real,at)+im*pol(v.imag,at))*pow(pol(v.den,at),-1,p)%p
for at in itertools.product(range(2,9),range(3,12)):
 try:
  roots=S.sqrt_mod(base(Q.square,at),p,all_roots=True)
  if not roots:continue
  qm=int(roots[0]);sample=lambda v:(base(v.a,at)+qm*base(v.b,at))%p
  assert all(any(sample(c)for c in pt)for pt in points)
  assert len({tuple(sample(c)for c in pt)for pt in points})==6
  break
 except(ZeroDivisionError,ValueError,AssertionError):continue
else:raise AssertionError('NO_SAMPLE')
print('CHOSEN_DISCOVERY_SAMPLE',at,im,qm,time.monotonic()-st,flush=True)
Qdata={'representatives':{deg:[{word:Q(co)for word,co in row.items()}for row in rows]for deg,rows in coordinate_data['representatives'].items()},'coordinates':{deg:[[Q(co)for co in row]for row in rows]for deg,rows in coordinate_data['coordinates'].items()}}
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
from apolar_finite_filtration_basis_trace import NonUnitPivotError
pc=F.context;rr=json.load(open('work/5529_K_deformation_four_patch_factor_cover.json'));targets=[fmpq_mpoly(s,pc)for s in rr['common_bad_components']if s!='k^2 - 4*k + 2']
def regular(v):
 if isinstance(v,GaussianMultivariateFraction):assert all(divmod(v.den,f)[1]for f in targets),('INPUT_POLE',str(v.den))
 else:regular(v.a);regular(v.b)
for v in W+[v for pt in points for v in pt]+[Q.square]+[v for rows in Qdata['representatives'].values()for row in rows for v in row.values()]:regular(v)
rejected=[0]
def unit(nn):
 num=nn.real*nn.real+nn.imag*nn.imag
 if any(not divmod(num,f)[1]or not divmod(nn.den,f)[1]for f in targets):rejected[0]+=1;raise NonUnitPivotError('nonunit at one of eight common components')
result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']),coordinate_data=Qdata,unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms')
print('PASS_ALTERNATE_EXACT_MINORS_ALL_EIGHT_BAD_CURVES',len(norms),len(result['basis_trace']),rejected[0],time.monotonic()-st,flush=True)
Path('work/5535_K_deformation_alternate_minors.json').write_text(json.dumps({'status':'PASS_ALTERNATE_EXACT_MINORS_UNITS_AT_ALL_EIGHT_GENERIC_BAD_CURVES','finite_filtration':result,'target_factors':list(map(str,targets)),'rejected_norms':rejected[0],'norms':[[str(v.real),str(v.imag),str(v.den)]for v in norms],'seconds':time.monotonic()-st},indent=2)+'\n')
