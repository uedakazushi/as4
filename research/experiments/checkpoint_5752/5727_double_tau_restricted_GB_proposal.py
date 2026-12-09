from pathlib import Path
import sys,json,itertools,time,math
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from first_I_double_cubic_point_exclusion import build_double_cubic_point_model
st=time.monotonic();d=json.load(open('work/5722_double_tau_linear_RR.json'));assert d['all_linear_forms_held_out_pass'];cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(7))+('tau',));ws=cx.gens()[:7];tau=cx.gen(7);z=cx.constant(0);one=cx.constant(1)
def poly(cs):return sum((cx.constant(fmpq(v))*tau**j for j,v in enumerate(cs)),z)
D=one
for row in d['linear_forms']:
 for c in row:
  den=poly(c['d']);D=(D//D.gcd(den))*den
# The five proposed forms have pivots0..4; all substitutions scaled uniformly byD.
images=[-sum((poly(d['linear_forms'][i][j]['n'])*(D//poly(d['linear_forms'][i][j]['d']))*ws[j-5]for j in range(5,12)),z)for i in range(5)]+[D*w for w in ws]+[tau]
m=build_double_cubic_point_model('.');ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];assert len(ixs)==15
raw=m['normalized_Q']+[m['normalized_sources'][1170+i]for i in ixs]+[m['normalized_P']];rr=[]
for p in raw:
 p=p.compose(*images)
 # Remove common parameter content only; legitimate over QQ(tau).
 groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:7],{})[(ex[7],)]=c
 pc=fmpq_mpoly_ctx.get(('tau',));g=pc.constant(0)
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 if g:
  gd=g.to_dict();gg=cx.from_dict({(0,)*7+ex:c for ex,c in gd.items()});p//=gg
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;cont=math.gcd(*(abs(int(c))for c in p.to_dict().values()));p/=cont;rr.append(str(p).replace('^','**'));print('RESTRICTED_SOURCE',len(rr),len(p),time.monotonic()-st,flush=True)
text='ring R=(0,tau),(ss,'+','.join('w'+str(i)for i in range(7))+'),dp;\noption(redSB);\nideal J='+',\n'.join(rr[:-1])+',\n1-ss*('+rr[-1]+');\nideal G=slimgb(J);\nsize(G);\nG;\nquit;\n';Path('work/5727_double_tau_restricted.sing').write_text(text);Path('work/5727_double_tau_restricted_source.json').write_text(json.dumps({'status':'PROPOSAL_BASED_ON_UNPROVED_GENERIC_L_ONLY','source_count':len(rr)-1,'source_term_counts':list(map(len,rr)),'seconds':time.monotonic()-st},indent=2)+'\n');print('READY_SINGULAR',len(text),time.monotonic()-st,flush=True)
