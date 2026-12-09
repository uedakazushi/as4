from pathlib import Path
import sys,json,time
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from first_I_double_cubic_simple_marked_growth import build_simple_marked_chart
st=time.monotonic();m=build_simple_marked_chart('.');F=m['F'];K=m['R']**3+1;lc=fmpq_mpoly_ctx.get(('s','f','t'));ss,ff,tt=lc.gens();zero=lc.constant(0);one=lc.constant(1);rows=[]
for j,v in enumerate(m['V']):
 v=K*v
 def specialize(p):
  out=zero
  for ex,c in p.to_dict().items():out+=c*(-1)**int(ex[0])*ss**int(ex[1])*ff**int(ex[2])*tt**int(ex[3])
  return out
 n,d=specialize(v.real),specialize(v.den);assert d;expr=S.cancel(S.sympify(str(n).replace('^','**'))/S.sympify(str(d).replace('^','**')));rows.append(str(expr));print('POLE_RESIDUE',j,S.factor(expr),flush=True)
Path('work/5800_simple_marker_minusone_pole_residue.json').write_text(json.dumps({'status':'EXACT_POLE_RESIDUES_NOT_YET_FLAT_PLANE_PROOF','K':'r³+1','r':'-1','rows':rows,'seconds':time.monotonic()-st},indent=2)+'\n')
