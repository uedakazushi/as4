"""Bounded all-closed AS-necessary monic quadratic from a 113-operation positive circuit."""
import json,time,resource,signal
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT='research_inputs/first_I_diagonal_A_zero_V_zero_positive_monic_N2_113_node_circuit.json.gz'

def run(retained_fresh,fixed):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));fresh=retained_fresh['fresh_all_sixteen_actual_closed_V_parameter_and_P_sources'];red=retained_fresh['fresh_actual_P_unit_reduction_to_377_term_N_cubic'];m=retained_fresh['fresh_global_positive_monic_N3_and_N4_frames']
 a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('N','c','k'));N,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;source=[a.bound(fmpq_mpoly(t,a.C))for t in red['source_texts']];units=[]
 for rec in fresh['working_units_factorizations']:
  for text,e in rec['factorization']:
   p=fmpq_mpoly(text,a.C);p=p/p.leading_coefficient()
   if p not in units:units.append(p)
 for p in[k**3+k*k+k+3,3*k-1,fmpq_mpoly(red['actual_P_unit_target_text'],a.C),fmpq_mpoly(red['actual_old_P_target_text'],a.C)]:
  p=p/p.leading_coefficient()
  if p not in units:units.append(p)
 assert list(map(str,units))==fixed['units'];a.units=units;values={};records=[]
 for rec in fixed['nodes']:
  idx=rec['id'];op=rec['op'];ps=rec['parents'];assert all(j in values for j in ps)
  if op=='retained197_positive_monic_N3':
   hc=[a.decode(t)for t in m['actual_monic_N3_coefficients']];v=a.total(a.mul(z,a.poly(N**j))for j,z in enumerate(hc));assert not ps
  elif op=='original_necessary_monomial_multiple':
   v=a.poly(a.pmul(source[rec['source_index']],N**rec['N_power']*c**rec['c_power']));assert not ps
  elif op=='divide_proved_AS_unit':
   assert len(ps)==1;u=units[rec['unit_index']];a.unit(u);p,d=values[ps[0]];q,rem=divmod(p,u);assert not rem and a.pmul(q,u)==p;v=a.norm(q,d)
  elif op=='divide_pure_k_unit_leading_coefficient':
   assert len(ps)==1;lc=a.decode(rec['coefficient']);a.unit(lc[0]);a.unit(lc[1]);assert all(not mo[0]and not mo[1]for p in lc for mo in p.to_dict());v=a.mul(values[ps[0]],a.inv(lc))
  elif op=='necessary_minus_pure_k_unit_denominator_multiple':
   assert len(ps)==2;w=a.decode(rec['coefficient']);a.unit(w[1]);assert all(not mo[0]and not mo[1]for p in w for mo in p.to_dict());v=a.sub(values[ps[0]],a.mul(w,values[ps[1]]))
  else:raise AssertionError(op)
  assert v==a.decode(rec['actual_value']),(idx,op);a.bound(v[0]);a.bound(v[1]);a.unit(v[1]);assert all(not mo[0]and not mo[1]for mo in v[1].to_dict());values[idx]=v;records.append({'id':idx,'op':op})
 H=values[fixed['target_node']];hc=[a.norm(a.C.from_dict({(0,mo[1],mo[2]):v for mo,v in H[0].to_dict().items()if mo[0]==j}),H[1])for j in range(3)];assert H[0].degrees()[0]==2 and hc[2]==a.O;assert a.total(a.mul(v,a.poly(N**j))for j,v in enumerate(hc))==H
 out={'status':'ALL_CLOSED_PROPER_V_ZERO_POSITIVE_MONIC_N2_NECESSARY_CIRCUIT_COMPLETE','actual_monic_N2_coefficients':list(map(a.encode,hc)),'actual_monic_N2_value':a.encode(H),'all_circuit_nodes_exact_and_denominators_pure_k_workingunits':True,'nodes':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_FRESH_ALL_CLOSED_V0_POSITIVE_MONIC_N2_PREFIX',len(records),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 return finish(out,a,st)
