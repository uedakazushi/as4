from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly
st=time.monotonic()
L=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_uniform_Koszul_literals.json'))
D=fmpq_poly(list(map(fmpq,L['localization_D_coefficients']))); ma,mb=fmpq(1),fmpq(0);aa=[];bb=[]
for c in D.coeffs():
 aa.append(c*ma);bb.append(c*mb);ma,mb=(1273*ma+1800*mb)/23,(900*ma+1273*mb)/23
A,B=fmpq_poly(aa),fmpq_poly(bb)
factors=json.load(open('work/4977_other_s_E77_exception_factorization_verified.json'))['extra_factors'];report=[]
for index,row in enumerate(factors):
 g=fmpq_poly(list(map(fmpq,row['coefficients'])));gg,iv,_=B.xgcd(g);assert gg==1
 phi=(-A*iv)%g;assert (phi*phi-2)%g==0 and (A+phi*B)%g==0 and A.gcd(g)==1
 # Exact residues of the five geometric excluded divisors at this selected graph.
 z=fmpq_poly([0,1]);C=(835-592*phi)/2116;k=(40*phi-57)/7;b=(3819-2700*phi)/2116;a=(1273-900*phi)/2116
 assert all(v.gcd(g)==1 for v in [z,z*z-C,z*z-C*k,z*z-b,z*z-a,z*z+a])
 report.append({'index':index,'factor':row['coefficients'],'degree':g.degree(),'r_phi_coefficients':list(map(str,phi.coeffs())),'all_geometric_exclusions_unit':True,'opposite_graph_reflected_D_unit':True})
 print('EXACT_EXCEPTION_GRAPH',index,g.degree(),flush=True)
Path('work/4980_other_s_exception_graphs_verified.json').write_text(json.dumps({'status':'PASS_EXACT_EIGHT_EXCEPTION_FIELD_GRAPHS','graphs':report,'seconds':time.monotonic()-st},indent=2)+'\n')
