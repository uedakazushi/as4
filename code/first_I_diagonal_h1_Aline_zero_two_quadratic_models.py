"""Exact two-degree2 charts on the Aline-zero boundary,no AS claim."""
import json,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_diagonal_h1_Aline_zero_projective_probe import compute as parent
from first_I_reflected_regular_points import ROOT


def compute():
    start=time.monotonic();r=parent();signal.alarm(120);B=fmpq_mpoly_ctx.get(('t','S','F','W'));t,S,F,W=B.gens();T=t*t;zero=B.constant(0);q=B.from_dict({tuple(m):fmpq(c)for m,c in r['original_conics'][0]});num=-2*t*(T-5)*S-(T-4)*(3*T-16)*F;qq=zero
    for m,c in q.to_dict().items():qq+=c*t**(m[0]+2-m[3])*S**m[1]*F**m[2]*num**m[3]
    factors=qq.factor();geom=[a for a,e in factors[1]if any(any(m[1:])for m in a.to_dict())for _ in range(e)];print('FINITE_BINARY_QUADRIC',str(factors),flush=True);assert len(geom)==1;fin=geom[0];assert all(sum(m[1:])==2 for m in fin.to_dict());C=fmpq_mpoly_ctx.get(('t',));z=C.constant(0);coef=lambda p,a,b:C.from_dict({(m[0],):c for m,c in p.to_dict().items()if m[1]==a and m[2]==b and not m[3]});A,Bb,Cc=coef(fin,2,0),coef(fin,1,1),coef(fin,0,2);disc=Bb*Bb-4*A*Cc;print('FINITE_DISCRIMINANT',str(disc.factor()),flush=True);inf=B.from_dict({tuple(m):fmpq(c)for m,c in r['Fzero_conics'][0]});a=C.from_dict({(m[0],):c for m,c in inf.to_dict().items()if m[3]==2});b=C.from_dict({(m[0],):c for m,c in inf.to_dict().items()if m[1]==1 and m[3]==1});c=C.from_dict({(m[0],):co for m,co in inf.to_dict().items()if m[1]==2});dd=b*b-4*a*c;print('INFINITY_DISCRIMINANT',str(dd.factor()),flush=True);enc=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())];out={'status':'EXACT_ALINE_ZERO_TWO_DISJOINT_QUADRATIC_MODELS_NO_AS_CLAIM','parent':r,'finite_W_times_t':enc(num),'finite_binary_quadric':enc(fin),'finite_S_quadratic_coefficients':[enc(v)for v in[A,Bb,Cc]],'finite_discriminant':enc(disc),'infinity_W_quadratic_coefficients':[enc(v)for v in[a,b,c]],'infinity_discriminant':enc(dd),'finite_chart_infinity_leading_coefficient':enc(A),'finite_line_at_Fzero':'W=-2*(T-5)*S;Q1=(T-4)*(T-8)^2*S^2,so no intersection for T!=4,8'};(ROOT/'work/first_I_diagonal_h1_Aline_zero_two_quadratic_models_report.json').write_text(json.dumps(out,indent=2)+'\n');print('DONE_TWO_QUADRATIC_MODELS',time.monotonic()-start,flush=True);return out


if __name__=='__main__':compute()
