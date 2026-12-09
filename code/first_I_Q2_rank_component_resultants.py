#!/usr/bin/env python3
"""Bounded exact elimination of the two components of a Schur rank minor."""
import json,math,signal,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_Q2_rank_component_resultants';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed component elimination'
    def expired(a,b):raise TimeoutError('600-second Schur rank-component elimination')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);inp=json.loads((ROOT/'work/first_I_Q2_schur_rank_locus/input.json').read_text());ctx=fmpz_mpoly_ctx.get(('k','tau'));polys=[fmpz_mpoly(r['polynomial'],ctx)for r in inp['primitive_two_minors']];c,ff=polys[0].factor();assert int(c)*math.prod((f**e for f,e in ff),start=ctx.constant(1))==polys[0];records=[]
    for H,ex in ff:
        assert ex==1;ids=[i for i,p in enumerate(polys)if p%H][:8];assert ids;rec={'component':str(H),'degrees':list(map(int,H.degrees())),'resultants':[]};g=fmpz_poly([])
        for i in ids:
            assert time.monotonic()-start<590;R=H.resultant(polys[i],'tau');assert R and all(not b for a,b in R.to_dict());r=fmpz_poly([int(R.to_dict().get((a,0),0))for a in range(int(R.degrees()[0])+1)]);g=g.gcd(r);rec['resultants'].append({'minor_index':i,'polynomial':list(map(int,r.coeffs())),'degree':r.degree(),'gcd_degree_so_far':g.degree()});(scratch/f'component_{len(records)}_partial.json').write_text(json.dumps(rec,indent=2)+'\n');print('EXACT_Q2_COMPONENT_RESULTANT',rec['degrees'],i,r.degree(),'gcd',g.degree(),'seconds',time.monotonic()-start,flush=True)
            if g.degree()==0:break
        rec['common_resultant_gcd']=list(map(int,g.coeffs()));content,fs=g.factor();rec['gcd_factors']=[{'polynomial':list(map(int,p.coeffs())),'degree':p.degree(),'exponent':int(e)}for p,e in fs]
        # Intersect the exact projected rank-failure support with each of
        # the two original reflected denominator curves.
        rec['reflected_curve_projection_checks']=[]
        for curve in[15,38]:
            if g.degree()==0:rec['reflected_curve_projection_checks'].append({'curve':curve,'common_gcd':[1]});continue
            F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],ctx);dk=int(F.degrees()[0]);F=ctx.from_dict({(dk-int(a),int(b)):c for(a,b),c in F.to_dict().items()});R=H.resultant(F,'tau');r=fmpz_poly([int(R.to_dict().get((a,0),0))for a in range(int(R.degrees()[0])+1)]);h=g.gcd(r);content,fs=h.factor();rec['reflected_curve_projection_checks'].append({'curve':curve,'resultant':list(map(int,r.coeffs())),'common_gcd':list(map(int,h.coeffs())),'factors':[{'polynomial':list(map(int,p.coeffs())),'degree':p.degree(),'exponent':int(e)}for p,e in fs]});print('Q2_COMPONENT_REFLECTED_CURVE',rec['degrees'],curve,'common_degrees',[p.degree()for p,e in fs],'seconds',time.monotonic()-start,flush=True)
        records.append(rec)
    signal.alarm(0);report={'status':'EXACT_Q2_SCHUR_RANK_LOCUS_COMPONENT_PROJECTIONS_NOT_YET_ADOPTED','records':records,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
