#!/usr/bin/env python3
"""Exact isolated-point test for the extraneous H8 pencil-resultant component."""
import json,signal,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_pencil_H8_elimination';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed H8 projection stage'
    def expired(a,b):raise TimeoutError('600-second H8 isolated-point elimination')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);inp=archive('research_inputs/first_I_pencil_quotient_discovery.json.gz');tab=inp['all15_quotient_probe'];ctx=fmpz_mpoly_ctx.get(('k','tau'));factorization=next(r for r in inp['two_quotient_probe']['factorizations']if r['label']=='primitive_pair_resultant');H8=fmpz_mpoly(next(r['polynomial']for r in factorization['factors']if r['degrees']==[8,3]),ctx);common=fmpz_mpoly(tab['common_gate_polynomial'],ctx);records=[];g=fmpz_poly([])
    for rec in tab['pair_resultants']:
        full=fmpz_mpoly(rec['after_S21_unit_factors'],ctx);q,rem=divmod(full,common);assert not rem and q*common==full
        if not q%H8:continue
        result=H8.resultant(q,'tau');assert result and all(not b for a,b in result.to_dict());R=fmpz_poly([int(result.to_dict().get((a,0),0))for a in range(int(result.degrees()[0])+1)]);g=g.gcd(R);records.append({'second_quotient_index':rec['second_quotient_index'],'common_gate_cofactor':str(q),'projected_resultant':list(map(int,R.coeffs())),'resultant_degree':R.degree(),'common_gcd_degree':g.degree()});print('H8_EXACT_COFACTOR_RESULTANT',rec['second_quotient_index'],R.degree(),'gcd',g.degree(),'seconds',time.monotonic()-start,flush=True)
    assert records;curves=[]
    for curve in[15,38]:
        F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],ctx);dk=int(F.degrees()[0]);F=ctx.from_dict({(dk-int(a),int(b)):c for(a,b),c in F.to_dict().items()});r=H8.resultant(F,'tau');R=fmpz_poly([int(r.to_dict().get((a,0),0))for a in range(int(r.degrees()[0])+1)]);G=g.gcd(R);cc,fs=G.factor();curves.append({'curve':curve,'curve_resultant':list(map(int,R.coeffs())),'common_gcd':list(map(int,G.coeffs())),'factors':[{'polynomial':list(map(int,p.coeffs())),'degree':p.degree(),'exponent':int(e)}for p,e in fs]});print('H8_CURVE_RANK_LOCUS_PROJECTION',curve,'gcd',G.degree(),'factors',[(p.degree(),int(e))for p,e in fs],'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);report={'status':'EXACT_H8_PENCIL_COMPONENT_ISOLATED_POINT_PROJECTION_REQUIRES_ADOPTION','H8':str(H8),'common_H4_H6':str(common),'cofactor_projections':records,'common_projection_gcd':list(map(int,g.coeffs())),'curve_projections':curves,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
