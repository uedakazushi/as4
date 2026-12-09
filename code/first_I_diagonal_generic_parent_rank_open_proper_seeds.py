"""Proper finite nonzero witnesses for the concrete rank-open parent exclusion.

Only nonzero reductions prove nonzero characteristic-zero determinants;
no finite vanishing inference. Explicit rational L/M seeds are checked.
120s/600s/2GiB;unchanged source/term/integer bounds.
"""
import json,resource,signal,time
from fractions import Fraction
from flint import fmpq,nmod_mat
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_ghost_shift_Q2_frame.json'));src=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_regular_tensor_source.json'));ker=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_four_tensor_kernel.json'));gate=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_primitive_rank_gate.json'));text=(ROOT/'work/first_I_diagonal_generic_parent_primitive_polynomial_QP.json').read_text();de=json.JSONDecoder()
 def field(name):
  pos=text.index('"'+name+'":')+len(name)+3
  while text[pos].isspace():pos+=1
  return de.raw_decode(text,pos)[0]
 original_contents=field('actual_original_Q_contents');D=field('actual_common_phase_CSS_clearing_polynomial');p=1009;records=[];selected=None
 for label,vals in[('generic',[Fraction(2),Fraction(3),Fraction(3),Fraction(5),Fraction(2)]),('L',[Fraction(91,9),Fraction(3),Fraction(3),Fraction(5),Fraction(2)]),('Mplus',[Fraction(13,3),Fraction(3),Fraction(3),Fraction(5),Fraction(2)]),('Mminus',[Fraction(-7,3),Fraction(3),Fraction(3),Fraction(5),Fraction(2)])]:
  vm=[v.numerator*pow(v.denominator,-1,p)%p for v in vals]
  def ev(c,unit=False):
   def pp(a):return sum(int(fmpq(v).numerator)%p*pow(int(fmpq(v).denominator)%p,-1,p)*__import__('math').prod(pow(v,int(e),p)for v,e in zip(vm,m))for m,v in a)%p
   assert not c['imag'];num,den=pp(c['real']),pp(c['den']);assert den,'improper finite denominator'
   if unit:assert num,'finite seed lies on a recorded open gate'
   return num*pow(den,-1,p)%p
  MM=[[ev(c)for c in row]for row in r['primitive_coefficient_matrix']]
  if selected is None:
   selected=[];rk=0
   for j,row in enumerate(MM):
    rr=int(nmod_mat([MM[i]for i in selected+[j]],p).rank())
    if rr>rk:selected.append(j);rk=rr
    if rk==9:break
   assert rk==9
  det=int(nmod_mat([MM[j]for j in selected],p).det());all_units=True;unit_count=0
  def audit(c):
   nonlocal all_units,unit_count
   try:ev(c,True)
   except AssertionError:all_units=False
   unit_count+=1
  for c in original_contents+r['actual_row_contents_after_ghost_shift']+r['actual_column_contents']+[D]:audit(c)
  for row in ker['actual_C_phase_from_four_tensor_coefficients']:
   for c in row:
    dd={'real':c['den'],'imag':[],'den':[[[0]*5,'1']]};audit(dd)
  for c in gate['initial_original_to_primitive_row_scales']+gate['final_diagonal_pivot_scalars']:audit(c)
  for e in gate['exact_cross_elimination_then_primitive_records']:
   audit(e['cross_pivot_scalar'])
   for a in e['cross_then_primitive_updates']:audit(a['row_primitive_scale'])
  nn,uu,aa,cc,kk=vals;tt=uu+1/uu;F=aa**3+aa*cc*uu+uu;assert F and kk*kk!=1 and nn not in[-1,0,1,3]and tt*(tt*tt-4)
  if label=='L':assert nn+1-tt*tt==0
  elif label=='Mplus':assert nn-1-tt==0
  elif label=='Mminus':assert nn-1+tt==0
  records.append({'label':label,'exact_rational_parameters':list(map(str,vals)),'proper_mod_parameters':vm,'selected9Q_minor_det_mod_p':det,'all_recorded_reconstruction_rank_and_content_gates_nonzero_mod_p':all_units,'audited_gate_count':unit_count});print('GENERIC_PARENT_RANK_OPEN_PROPER_SEED',label,'det',det,'allgates',all_units,'seconds',time.monotonic()-st,flush=True)
 assert records[0]['selected9Q_minor_det_mod_p']and records[0]['all_recorded_reconstruction_rank_and_content_gates_nonzero_mod_p'];out={'status':'PROPER_NONZERO_REDUCTIONS_CERTIFY_ACTUAL9Q_MINOR_AND_NONEMPTY_PARENT_AS_EXCLUSION_OPEN','p':p,'actual9Q_minor_row_indices':selected,'actual9Q_minor_column_indices':list(range(9)),'proper_rational_seeds':records,'no_finite_zero_used_for_characteristic_zero_claim':True,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_generic_parent_rank_open_proper_seeds.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,flush=True);return out


if __name__=='__main__':run()
