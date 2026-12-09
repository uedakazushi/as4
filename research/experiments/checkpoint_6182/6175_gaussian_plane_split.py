from pathlib import Path
import json,gzip,sys,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from exact_number_field_polynomial import NumberFieldPolynomial
st=time.monotonic();s=json.load(open('work/6174_gaussian_four_candidate_RUR.json'));mod=fmpq_poly([1,0,1]);nf=NumberFieldPolynomial(mod);poly=nf.dec(s['univariate_polynomial_Gaussian_coefficients']);top=list(map(nf.dec,s['original12_polynomials_Gaussian_coefficients']));pc=fmpq_mpoly_ctx.get(('k','tau'));ii=fmpq_poly([0,1])
def evparam(text):
 out=fmpq_poly([])
 for ex,c in fmpq_mpoly(text,pc).to_dict().items():out=(out+c*ii**int(ex[0])*fmpq(2)**int(ex[1]))%mod
 return out
plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];gcd=poly;checks=[]
for j,row in enumerate(plane):
 residual=top[j]
 for e,b in zip(row,[4,5,11]):
  co=evparam(e['n'])*nf.iv(evparam(e['d']))%mod;residual=nf.sub(residual,[(co*c)%mod for c in top[b]])
 gcd=nf.gcd(gcd,residual);checks.append(nf.enc(residual))
outside,rem=nf.dm(poly,gcd);assert not rem and len(nf.gcd(gcd,outside))==1
root_proposals=[['3/2','5/6'],['289/181','-61/181'],['5/6','-5/6'],['71/39','-35/39']]
factors=[]
for proposal in root_proposals:
 co=[-fmpq_poly(list(map(fmpq,proposal))),fmpq_poly([1])];e=1
 product=[fmpq_poly([1])]
 for _ in range(e):product=nf.mul(product,co)
 plane_part=nf.gcd(co,gcd);factors.append({'coefficients':nf.enc(co),'degree':len(co)-1,'multiplicity':int(e),'degree_in_parent_plane':len(plane_part)-1})
product=[fmpq_poly([1])]
for factor in factors:
 for _ in range(factor['multiplicity']):product=nf.mul(product,nf.dec(factor['coefficients']))
assert product==poly,'FACTOR_PROPOSAL_NOT_EXACT'
out={'status':'PASS_EXACT_GAUSSIAN_FOUR_CANDIDATE_PLANE_AND_OUTSIDE_SPLIT','plane_factor':nf.enc(gcd),'plane_degree':len(gcd)-1,'outside_factor':nf.enc(outside),'outside_degree':len(outside)-1,'factors':factors,'all12_plane_residuals':checks,'factor_multiplication_verified_natively':True,'CAS_invoked':False,'scope':'Plane factor candidates NONAS by768(tau2!=4); outside candidates requireindividualAS/growthjudgement. Four distinct linear root proposals verified by exact native product and degree4squarefree. No irreducibility oracle required.','seconds':time.monotonic()-st}
Path('work/6175_gaussian_plane_split.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
