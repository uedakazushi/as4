from pathlib import Path
exec(Path('work/5525_generic_K_deformation_point_model.py').read_text())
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
result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']),coordinate_data=Qdata);norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
print('PASS_GENERIC_KDEFORMATION_FINITE_KOSZUL',len(norms),len(result['basis_trace']),time.monotonic()-st,flush=True)
def enc(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return [enc(v.a),enc(v.b)]
facts={};polys={}
def put(pp):
 if pp and pp.degrees()!=(0,0):polys[str(pp)]=pp
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):put(v.den)
 else:walk(v.a);walk(v.b)
for v in W+[v for pt in points for v in pt]+[Q.square]+[v for rows in Qdata['representatives'].values()for row in rows for v in row.values()]:walk(v)
for v in norms+[Q.square]:
 nn=full_norm(v);walk(nn);put(nn.real*nn.real+nn.imag*nn.imag)
for pp in polys.values():
 for fac,mul in pp.factor()[1]:
  if fac.degrees()!=(0,0):fac=fac/fac.leading_coefficient();facts[str(fac)]=fac
out={'status':'PASS_EXACT_GENERIC_K_DEFORMATION_FINITE_KOSZUL_TEMPLATE','sample':{'prime':p,'i':im,'at':list(at),'eta':qm},'finite_filtration':result,'points':[[enc(v)for v in pt]for pt in points],'point_quadratic_square':enc(Q.square),'norm_count':len(norms),'D_factors':list(facts),'seconds':time.monotonic()-st}
Path('work/5528_generic_K_deformation_finite_Koszul.json').write_text(json.dumps(out,indent=2)+'\n');print('D_FACTOR_COUNT',len(facts),time.monotonic()-st,flush=True)
