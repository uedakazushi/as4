#!/usr/bin/env python3
"""Exact cubic-times-Gaussian coordinates;finite120s/2GiB preparatory step."""
import json,math,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,fmpz
from first_I_reflected_regular_points import ROOT,archive


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_cubic_integral';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();a=archive('research_inputs/first_I_simple_tau2_sextic_reflection_discovery.json.gz');ctx=fmpq_mpoly_ctx.get(('x',))
    def parse(text):
        D=fmpq_mpoly(text,ctx).to_dict();degree=max((int(m[0])for m in D),default=0);return fmpq_poly([D.get((j,),0)for j in range(degree+1)])
    g=parse(a['coefficient_field_polynomial']);assert g.degree()==6;u=parse(a['invariant_u_polynomial']);q=4*u;theta=fmpq_poly([0,1]);A=theta**3-fmpq(141,4)*theta**2-fmpq(4527,16)*theta-fmpq(261035,256);B=-56*theta**2+fmpq(5533,32)*theta+fmpq(202483,256);gg,iv,_=B.xgcd(g);h=(-A*iv/gg[0])%g
    basis=[fmpq_poly([1]),q,(q*q)%g,h,(q*h)%g,(q*q*h)%g];M=fmpq_mat([[x[j]for x in basis]for j in range(6)]);assert M.rank()==6
    old=json.loads((ROOT/'work/first_I_simple_tau2_actual_cubic/report.json').read_text())['records'][2];values=[parse(text)for text in old['source_metadata']['all_original12_top_polynomials']];V=fmpq_mat([[v[j]for v in values]for j in range(6)]);W=M.solve(V);assert M*W==V
    denominator=math.lcm(*(int(W[i,j].denominator)for i in range(6)for j in range(12)));factors=fmpz(denominator).factor()
    report={'status':'EXACT_CUBIC_GAUSSIAN_TOP_COORDINATES_DISCOVERY','q_minpoly':[-257939,811,-282,1],'coordinates':[[str(W[i,j])for i in range(6)]for j in range(12)],'basis':['1','q','q2','i','i*q','i*q2'],'denominator':str(denominator),'denominator_factors':[[str(p),e]for p,e in factors],'seconds':time.monotonic()-begin};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'denominator',denominator,'factors',report['denominator_factors'],'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
