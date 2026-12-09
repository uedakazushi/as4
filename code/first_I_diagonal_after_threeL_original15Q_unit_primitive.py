"""Strip only exact structural units from the actual original15Q source."""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/after_threeL_original15Q_adapted_source.json'));C=fmpq_mpoly_ctx.get(('r','s'));allowed={'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 3'};out=[];contents=[];profiles=[]
 def dec(c):
  assert not c['imag']and c['den']==[[[0,0],'1']];return C.from_dict({tuple(m):fmpq(v)for m,v in c['real']})
 def enc(p):return[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())]
 for i,row in enumerate(s['actual_original15Q_two_y_components']):
  signal.alarm(120);pp=[list(map(dec,pair))for pair in row];g=C.constant(0)
  for pair in pp:
   for poly in pair:g=g.gcd(poly)
  U=C.constant(1);rec=[];notremoved=[]
  for factor,power in g.factor()[1]:
   name=str(factor/factor.leading_coefficient())
   if name in allowed:U*=factor**int(power);rec.append([name,int(power)])
   else:notremoved.append([name,int(power)])
  normalized=[]
  for pair in pp:
   vals=[]
   for poly in pair:v=poly//U;assert v*U==poly;vals.append(v)
   normalized.append(vals)
  out.append([[enc(poly)for poly in pair]for pair in normalized]);contents.append({'removed_unit_factors':rec,'retained_nonunit_common_factors':notremoved});deg=[max((int(poly.degrees()[j])for pair in normalized for poly in pair),default=-1)for j in range(2)];profiles.append(deg);print('ORIGINAL_Q_UNIT_PRIMITIVE',i,'degrees',deg,'removed',rec,'retained',notremoved,'seconds',time.monotonic()-st,flush=True)
 result={'status':'EXACT_ORIGINAL15Q_WITH_ONLY_STRUCTURAL_UNIT_CONTENTS_REMOVED_BOTH_Y_COEFFICIENTS','actual_phase_monomial_indices':s['actual_phase_monomial_indices'],'actual_two_y_component_polynomial_coefficients':out,'actual_contents':contents,'actual_column_degree_profiles':profiles,'all30times15_exact_division_reconstructions':True,'scope':'Equivalenttoactualoriginal15QatALLregularclosedrs;bothcomponentsretained,noarbitrarysplittingargument. NoPf=>recognitionclaim.','seconds':time.monotonic()-st};(ROOT/'work/after_threeL_original15Q_unit_primitive.json').write_text(json.dumps(result,indent=2)+'\n');signal.alarm(0);assert time.monotonic()-st<600;print('PASS_ORIGINAL15Q_STRUCTURAL_UNIT_REDUCTION',time.monotonic()-st,flush=True);return result
if __name__=='__main__':run()
