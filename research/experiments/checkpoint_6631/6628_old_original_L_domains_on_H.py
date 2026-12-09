"""Restrict proved original-L denominator domains to H, including reflection.
This computes actual exceptional coefficient polynomials; it does not remove
them or claim closed original L necessity.
"""
from pathlib import Path
import gzip,hashlib,json,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity.json'));ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));x=fmpq_poly([0,1]);A=x+5;B=6*(x-1)
def read_D(path):
    with gzip.open(path,'rt')as f:
        buffer=''
        while True:
            block=f.read(65536);assert block;buffer+=block;at=buffer.find('"common_denominator":')
            if at<0:continue
            try:p,_=json.JSONDecoder().raw_decode(buffer[at+len('"common_denominator":'):].lstrip())
            except json.JSONDecodeError:continue
            return fmpq_mpoly(p,ctx)
def restrict(p,reflected=False):
    ma=int(p.degrees()[0]);mb=int(p.degrees()[1]);out=fmpq_poly([])
    for e,c in p.to_dict().items():assert e[2]==0;out+=c*x**(ma-int(e[0])if reflected else int(e[0]))*B**int(e[1])*A**(mb-int(e[1]))
    return out
Ds=[]
for path in inp['integer_literals']:
    with Path(path).open('rb')as f:assert hashlib.file_digest(f,'sha256').hexdigest()==inp['pinned_sha256'][path]
    Ds.append(read_D(path))
known=[x,x-1,x+1,x+5,x-4,x-13,x**3+x*x+17*x+5,x+2,2*x+1];records=[]
for label,p,reflection in [('original_L1',Ds[0],False),('original_L2',Ds[1],False),('original_L0_via_reflection',Ds[1],True)]:
    q=restrict(p,reflection);assert q,('OLD_L_PROOF_DOMAIN_VANISHES_IDENTICALLY_ON_H',label);q=q//q.gcd(q.derivative());q/=q.leading_coefficient();remaining=q;removed=[]
    for factor in known:
        count=0
        while remaining.degree()>0 and not remaining%factor:remaining//=factor;count+=1
        removed.append(count)
    records.append({'label':label,'reflected_k_inverse':reflection,'actual_squarefree_restricted_D_degree':q.degree(),'actual_squarefree_D_coefficients':list(map(str,q.coeffs())),'remaining_degree_after_known_AS_and_chart_divisors':remaining.degree(),'remaining_coefficients':list(map(str,remaining.coeffs())),'known_factor_powers_removed':removed});print('OLD_L_H_DOMAIN',label,'full_degree',q.degree(),'unresolved_degree',remaining.degree(),flush=True)
joint=fmpq_poly([1])
for r in records:
    # Parse rationals explicitly: flint does not accept coefficient strings.
    p=fmpq_poly([fmpq(v)for v in r['remaining_coefficients']]);joint=joint//joint.gcd(p)*p
r={'status':'EXACT_OLD_ORIGINAL_L_OPEN_DOMAINS_ON_H_NOT_CLOSED_NECESSITY','records':records,'joint_remaining_degree':joint.degree(),'joint_remaining_coefficients':list(map(str,joint.coeffs())),'old_source_chart_unit_divisors':['k','k+2','2k+1','tau'],'scope':'Proved old767 integer identities apply only where their actual D and old chart units are nonzero. Chart points k=-2,-1/2 and remaining closed roots still obligations. Original PB/H proof is separate.','seconds':time.monotonic()-started};Path('work/6628_old_original_L_domains_on_H.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],'joint_unknown_degree',joint.degree(),r['seconds'],flush=True)
