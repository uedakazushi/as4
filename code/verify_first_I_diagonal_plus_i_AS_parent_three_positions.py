#!/usr/bin/env python3
"""Original plus-i AS parent support equals a subset of the etale three.

Exact zero nil pairing on all inherited six directions, and exact
nonzero quotient pairing on both full seven sources, at all closed values.
No ThreeL/constructed-family assumption or existence claim.
"""
import argparse,hashlib,json,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_plus_i_parent_nil_pairing_source import run as pairing
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive

ATLAS='certificates/first_I_diagonal_plus_i_all_closed_projective_parent_rank6_rank5_and_full_six_seven_phase_atlas.json.gz'
PRIOR='certificates/first_I_diagonal_Bpoint_all_closed_all_ratio_AS_exclusion_and_distinct_intrinsic_nil_parent_planes.json.gz'
CERT='certificates/first_I_diagonal_plus_i_original_AS_parent_support_etale_three_and_unit_seven_source_nil_pairing.json.gz'

def compute():
 st=time.monotonic();old=archive(ATLAS);prior=archive(PRIOR)
 for data in[old,prior]:
  for p,h in data['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 s,l,q=[pairing(branch)for branch in['six','linear','quadratic']];assert s['all96_six_pairing_coefficients_exact_zero'];assert all(not(c['real']or c['imag'])for row in s['actual_full_nil_plus_pairing_linear_coefficients']for co in row for c in co)
 for a in[l,q]:assert a['all112_seven_pairing_coefficients_equal_one_beta_block']
 K=Field(*sp.symbols('h u'));h,u=map(K,K.parameters);z=K.zero
 def dec(c):
  pp=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 bq=list(map(dec,q['actual_beta_plus_source_row']));assert bq==[z]*6+[(1-K('I'))*(u*u-1)**3/u**4]
 bl=list(map(dec,l['actual_beta_plus_source_row']));assert bl[0]==(1-K('I'))*(u*u-1)**2/(2*u*u)
 assert sum(a['native_products']for a in[s,l,q])<1000000
 pins=[ATLAS,PRIOR,'certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz','research/proofs/FIRST_I_DIAGONAL_PLUS_I_GLOBAL_PARENT_RANK_JUMP_ATLAS.tex','code/first_I_diagonal_plus_i_parent_nil_pairing_source.py']
 out={'status':'ALL_CLOSED_ORIGINAL_PLUS_I_TARGET_AS_PARENT_SUPPORT_ETale_THREE_AND_NONZERO_SEVEN_QUOTIENT','base':'n!=-1,0,1,3;u(u2-1)(u2+1)unit;t=u+1/u;sourceNakayama+i;intrinsicparentratio+i;originalmainPunitAS;noThreeL or constructed-family assumption.','fresh_full_six_source_nil_plus_pairing_zero':s,'fresh_linear_seven_source_pairing':l,'fresh_quadratic_seven_source_pairing':q,'actual_three_positions':old['exact_three_positions'],'closed_parent_support_logic':'OnD=1,away from the three retained etale positions,the full original kernel is exactly the inherited six source. Its entire nilpluspairing is identicallyzero,contrary to retained originalAS rank2. AtD=0,Aunit,actualJ moves the parent toDprime=1,Aprime=0,which is outside allthree positions;the same zero pairing excludes it. The remaining Bpoint is already excluded for every ratio. Hence every originaltargetAS in this ratio hasDunit and precisely one of the retained three parent positions;in particularAunit.No existence or Q/Pf sufficiency claimed.','seven_quotient_logic':'At each parent position the full original kernel hasdimension7,and the inherited regular six source lies in the kernel of the nilpluspairing functional beta=w(v,z,v,a). The fresh block calculation gives one skew2block. At the rational position the coefficient of the first old seven phase is the structuralunit(1-i)(u2-1)^2/(2u2);at the quadratic position beta=(1-i)(u2-1)^3/u4*psi6. Thus the zero-pairing hyperplane equals exactly the inherited six source at EVERY closed basepoint. OriginalAS rank2 forces betaunit,so its seven-source class modulo the inherited six is nonzero. The linear source can equivalently use normalizedbeta as onephase;the quadratic actualextra phase itself must beunit.','other_scalar_sign':'Formal Gaussian conjugation gives sourceNakayama-i with matching intrinsic ratio-i and the same algebraic parentposition support.No realpoint or twist equivalence assumption.','limits':['This is necessary originalAS parent support,not constructed-family recognition or AS sufficiency.','The original fifteen quadrics and fullPf conditions on the seven sources,ThreeL necessity,generalother-ratio parentclosedcomplement,n0/n1gluing,unconstructedPzero,otherformsandcompleteAS4remainOPEN.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS allclosed original+i AS parent supported onthree and sevenquotientpairingunit','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'plus-i AS three-parent support certificate mismatch'
