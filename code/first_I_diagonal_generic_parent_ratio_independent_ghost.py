"""Exact ratio-independent common-parent tensor in the four-phase source.

Discovery structural identity only: no fullQ/AS exhaustion. Native100/
40000bit/100000terms/1mproducts;120s/600s/2GiB unchanged.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_regular_tensor_source.json'));ker=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_four_tensor_kernel.json'));K=Field(*map(sp.Symbol,src['parameters']));z,o=K.zero,K.one
 def dec(c,power=None):
  def pol(row):
   if power is None:return K.context.from_dict({tuple(m):fmpq(v)for m,v in row})
   return K.context.from_dict({tuple(m[:4])+((int(m[4])-power),):fmpq(v)for m,v in row if m[4]==power})
  assert power is None or all(m[4]==0 for m,v in c['den']);d=K.context.from_dict({tuple(m):fmpq(v)for m,v in c['den']});return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),d))
 M0=[[dec(c,0)for c in row]for row in src['actual_parent_matrix']];M1=[[dec(c,1)for c in row]for row in src['actual_parent_matrix']];B=[[dec(c)for c in row]for row in ker['actual_C_phase_from_four_tensor_coefficients']];v=[[sum((M0[i][j]*B[j][h]for j in range(12)if M0[i][j]and B[j][h]),z)for h in[2,3]]for i in range(12)]
 def score(c):return sum(len(p.to_dict())for p in[c.real,c.imag,c.den])
 _,row=min((score(a)+score(b),i)for i,(a,b)in enumerate(v)if b);rho=-v[row][0]/v[row][1];assert all(m[4]==0 for p in[rho.real,rho.imag,rho.den]for m in p.to_dict());ghost=[B[j][2]+rho*B[j][3]for j in range(12)];assert all(m[4]==0 for c in ghost for p in[c.real,c.imag,c.den]for m in p.to_dict());assert all(not sum((M[i][j]*ghost[j]for j in range(12)),z)for M in[M0,M1]for i in range(12));out={'status':'EXACT_RATIO_INDEPENDENT_ONE_PHASE_COMMON_PARENT_GHOST_IN_GENERAL_FOUR_TENSOR_SOURCE','parameters':src['parameters'],'ghost_tensor_phase_coordinates':['0','0','1','rho'],'actual_rho':encode(rho),'actual_C_phase_ghost':[encode(c)for c in ghost],'all24_parent_constant_and_ratio_coefficient_contractions_exact_zero':True,'all_actual_ghost_coefficients_independent_of_k':True,'limits':'Not a full Q2 locus proof or AS/source exhaustion;ghost has ve=ev=0 and lies on Pzero.','native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_generic_parent_ratio_independent_ghost.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'rho',str(rho.raw),flush=True);return out


if __name__=='__main__':run()
