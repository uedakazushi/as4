"""Original Bpoint parent kernel over QQ(i)(n,u,k), with actual poles.

Exploration only until a fixed certificate and all closed pole cover exist.
Native100/40000bit/100k terms/1mproducts;120s stage/600s/2GiB.
"""
import json,resource,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_bounded_primitive_matrix_kernel import primitive_kernel
from first_I_reflected_regular_points import ROOT,archive

CERT='certificates/first_I_diagonal_Bpoint_three_ratios_all_closed_AS_exclusion_and_two_nil_noncommutativity.json.gz'

def run():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=archive(CERT)['fresh_actual_nil_pairing_and_parent_row_identities'];K=Field(*sp.symbols('n u k'));k=K(K.parameters[2]);z=K.zero
 def dec(c):
  p=lambda a:K.context.from_dict({tuple(m)+(0,):fmpq(v) for m,v in a});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 M0,M1=[[[dec(c)for c in row]for row in s[key]]for key in['actual_Bpoint_parent_M0','actual_Bpoint_parent_M1']];M=[[a+k*b for a,b in zip(r0,r1)]for r0,r1 in zip(M0,M1)];ker=primitive_kernel(M,K,'Bpoint_general_ratio');B=ker['basis'];assert ker['rank']==6;beta=[[sum((dec(c)*B[j][h]for j,c in enumerate(row)),z)for h in range(6)]for row in s['actual_two_nil_pairing_rows_beta']];D=K.context.constant(1)
 for row in B+beta:
  for c in row:D=D*(c.den//D.gcd(c.den))
 poles=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]]
 out={'status':'EXACT_BPOINT_GENERIC_RATIO_SIX_KERNEL_WITH_RECORDED_POLES','parameters':['n','u','k'],'actual_parent_matrix':[[encode(c)for c in row]for row in M],'actual_kernel':{key:([[encode(c)for c in row]for row in val]if key=='basis'else val)for key,val in ker.items()},'actual_two_nil_pairing_rows_on_kernel':[[encode(c)for c in row]for row in beta],'actual_source_and_beta_denominator_factors':poles,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};(ROOT/'work/first_I_diagonal_Bpoint_general_ratio_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print('BPOINT_KERNEL_EXACT','poles',poles,'beta',[[str(c.raw)for c in row]for row in beta],'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
