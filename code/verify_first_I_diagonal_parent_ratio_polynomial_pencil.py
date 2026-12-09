#!/usr/bin/env python3
"""Ratio-polynomial source and uniform closed ratio ranks on a coefficient open.

The open is independent of k. Actual original coefficient identities are
replayed over QQ(i)(n,u,A,C); proper finite reductions witness only nonzero
minors. No claim about the parent-coefficient boundary or full AS4.
"""
import argparse,hashlib,json,math,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_diagonal_generic_parent_pencil_minimal_basis import run as basis
from first_I_diagonal_generic_parent_pencil_regular_three import run as regular
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive

PRIOR='certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz'
CERT='certificates/first_I_diagonal_parent_ratio_polynomial_minimal_basis_and_uniform_closed_ratio_ranks.json.gz'


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive(PRIOR)
 for p,h in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 rr=basis('right');ll=basis('left');gg=regular();signal.alarm(120);K=Field(*sp.symbols('n u A C'));z=K.zero
 def dec(c):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 def mat(a):return[[dec(c)for c in row]for row in a]
 M0,M1=mat(rr['actual_M0']),mat(rr['actual_M1']);RB=[[[dec(c)for c in co]for co in row]for row in rr['actual_polynomial_basis_coefficients']];LB=[[[dec(c)for c in co]for co in row]for row in ll['actual_polynomial_basis_coefficients']]
 SR=mat(gg['actual_right_chain_coefficient_space_basis']);TR=mat(gg['actual_right_chain_image_basis']);SL=mat(gg['actual_left_chain_coefficient_space_basis']);f=mat(gg['actual_constant_left_functionals_f']);X=mat(gg['actual_regular_input_basis']);Y=mat(gg['output_Y0_kernel']['basis']);Q=mat(gg['actual_output_quotient_projection']);A0=mat(gg['actual_regular_pencil_constant_matrix']);A1=mat(gg['actual_regular_pencil_leading_matrix'])
 mv=lambda M,v:[sum((a*b for a,b in zip(row,v)),z)for row in M]
 # Constant coefficient coordinates give a k-independent, unit triangular
 # rank3 right block. This remains exact at k=+1,-1 and at all other k.
 E0=[[z]*7 for _ in range(3)];E1=[[z]*7 for _ in range(3)]
 E1[0][2]=K.one;E0[0][3]=-K.one;E1[1][4]=K.one;E0[1][5]=-K.one;E1[2][5]=K.one;E0[2][6]=-K.one
 for power,M in enumerate([M0,M1]):
  E=[E0,E1][power]
  for h,v in enumerate(SR):assert mv(M,v)==[sum((TR[j][i]*E[j][h]for j in range(3)),z)for i in range(12)]
 assert [v[0]for v in gg['selected_regular_eigenvectors']]==[1,1,-1]
 assert all(A0[i][j]==-([1,1,-1][j])*A1[i][j]for i in range(3)for j in range(3))
 # An explicit open consists of these actual scalar coefficient denominators
 # and these indexed constant-field minors. Unused elimination pivots and
 # k-dependent physical-frame denominators are not gates of this open.
 named={'M0':M0,'M1':M1,'right_coefficients':[[c for co in row for c in co]for row in RB],'left_coefficients':[[c for co in row for c in co]for row in LB],'SR':SR,'TR':TR,'SL':SL,'f':f,'regular_input':X,'output_Y0_basis':Y,'output_quotient':Q,'regular_A0':A0,'regular_A1':A1,'phi0_projection':mat(rr['actual_phi0_projection_coefficients'])}
 p=gg['proper_finite_flag_witnesses']['p'];vals=gg['proper_finite_flag_witnesses']['parameters'];assert p==1009 and vals==[2,3,2,7]
 def ev(c):
  def pol(a):return sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*math.prod(pow(v,int(e),p)for v,e in zip(vals,m))for m,v in a.to_dict().items())%p
  d=pol(c.den);assert d;return(pol(c.real)+469*pol(c.imag))*pow(d,-1,p)%p
 for a in named.values():
  for row in a:
   for c in row:ev(c)
 witnesses=gg['proper_finite_flag_witnesses'];gates=[]
 for key,rows,rank in [('right_coeff_rank7',SR,7),('right_image_rank3',TR,3),('left_coeff_rank6',SL,6),('f_rank2',f,2),('input_X0_rank10',SR+X,10)]:
  w=witnesses[key];assert len(rows)==rank and w['vector_indices']==list(range(rank));cols=w['coordinate_indices'];dd=int(nmod_mat([[ev(v[j])for j in cols]for v in rows],p).det());assert dd==w['det_mod_p']and dd;gates.append({'name':key,'matrix_rows':key,'coordinate_indices':cols,'proper_det_mod_p':dd})
 assert int(nmod_mat([[ev(c)for c in row]for row in A1],p).det())==witnesses['regular_leading_3det']==780
 # The inherited P is the actual main Pfaffian, not a replacement condition.
 oldP=old['fresh_original_polynomial_P_divided_by_actual_parameter_content'];assert oldP and all(m[0]>=2 and sum(m)==3 for m,c in oldP)
 phi=mat(rr['actual_phi0_projection_coefficients']);assert all(not c for row in phi[:3]for c in row);assert phi[3][0]and phi[3][1]==2*phi[3][0]and phi[3][2]==-phi[3][0]
 total=rr['native_products']+ll['native_products']+gg['native_products']+K.multiplications;assert total<1000000
 pins=[PRIOR,'research/proofs/FIRST_I_DIAGONAL_GENERAL_PARENT_RANK_OPEN_GHOST.tex','code/first_I_bounded_primitive_matrix_kernel.py','code/first_I_diagonal_generic_parent_pencil_minimal_basis.py','code/first_I_diagonal_generic_parent_pencil_regular_three.py']
 out={'status':'ORIGINAL_PARENT_RATIO_POLYNOMIAL_MODULE_BASIS_AND_UNIFORM_ALL_CLOSED_RATIO_RANKS_ON_RATIO_INDEPENDENT_COEFFICIENT_OPEN',
 'base':'n!=-1,0,1,3;u(u2-1)(u2+1)unit;t=u+1/u;parent e=(A,0,C,1);sourceNakayama+i;kappa=i*k.No k restriction for the source-rank theorem.',
 'fresh_right_polynomial_kernel':rr,'fresh_left_polynomial_kernel':ll,'fresh_constant_flag_regular_three_quotient':gg,
 'fresh_all168_constant_right_block_coefficient_identities_exact':True,
 'right_block_constant_coefficients':[[encode(c)for c in row]for row in E0],'right_block_linear_coefficients':[[encode(c)for c in row]for row in E1],
 'ratio_independent_open_Omega':{'denominator_matrices':list(named),'denominator_rule':'Every actual rational coefficient denominator in exactly these named matrices is nonzero;all coefficients are in QQ(i)(n,u,A,C),never rational in k.','indexed_minor_gates':gates,'regular_leading_gate':'det(actual_regular_pencil_leading_matrix)!=0','structural_units':'n+1,n,n-1,n-3,u,u2-1,u2+1','proper_common_seed':{'p':p,'parameters':vals,'every_listed_denominator_nonzero':True,'all_five_indexed_minors_nonzero':True,'regular_leading_det_mod_p':780}},
 'closed_ratio_rank_formula':{'k_not_plusminus1':8,'k_plus1':6,'k_minus1':7,'other_ratio_exception_on_Omega':False},
 'source_coverage':'On every closed parent point of Omega,the four right polynomial columns span ker M(k) at every k!=+-1. At k=1 append the first two recorded regular input eigenvectors;at k=-1 append its third. These give the full6/5 dimensional kernels. All have k-independent coefficient denominators.',
 'polynomial_module_logic':'The independent constant SR7 basis contains every generic rational kernel vector. Constant annihilators show that a polynomial kernel vector has every coefficient in SR,so its SR coordinates are polynomials. The exact right block forces l1=k*l0,q1=k*q0,q2=k2*q0,leaving exactly the four polynomial coefficients of the displayed columns. This also works after every parent specialization in Omega. Over the generic coefficient field the left column degrees0,0,1,1 and leading rank4 cancel every leading coefficient in ker M1;the remaining constant kernel is generated by its first two columns.',
 'actual_main_P_factor':'The actual original main Pfaffian evaluated on this polynomial source is divisible by the square of the fourth phase psi3 in F[k,psi]. Over F(k),the old full physical source gives Bnew=Bold*R*Bnew and oldP has phi0^2 factor;R0*Bnew=(1+2k-k2)*Gamma*psi3 exactly. Every coefficient off psi3^2 is therefore zero in F(k),hence zero as a polynomial in k. The identity specializes wherever the new source coefficients are regular,including the roots of k2-2k-1. No parent Gamma-squared factor is claimed.',
 'limits':['The parent coefficient complement of Omega and parent e_d0 remainOPEN.','This theorem classifies the original linear parent source and removes artificial ratio projection poles;it does not exclude the entire remaining general-kappa AS locus.','Original15Q/P analysis on the new polynomial source,+i source exhaustion,n0/n1 and full AS4 remainOPEN.'],
 'tracked_native_products':total,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 signal.alarm(0);assert time.monotonic()-st<600;print('PASS original parent ratio polynomial source;uniform all-closed ratio ranks8/6/7 on Omega;actualP fourth-phase-square factor','seconds',time.monotonic()-st,'products',total,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'ratio polynomial parent pencil certificate mismatch'
