#!/usr/bin/env python3
"""Exact intersections for the six remaining kernel/third-weight supports."""
import json,signal,time
from flint import fmpz_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_three_roots_unit_frames import inputs
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_remaining_support_resultants';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped remaining resultants'
    def expired(a,b):raise TimeoutError('300-second remaining support resultants')
    signal.signal(signal.SIGALRM,expired);signal.alarm(300);_,_,U=inputs(scratch);records=[]
    for hi,h in enumerate(archive('research_inputs/first_I_remaining_curve_supports.json.gz')['records']):
        H=fmpz_mpoly(h['polynomial'],PC)
        for curve in[15,38]:
            F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],PC);dk=int(F.degrees()[0]);F=PC.from_dict({(dk-a,b):c for(a,b),c in F.to_dict().items()});assert int(F.degrees()[1])+int(H.degrees()[1])<=32;R=H.resultant(F,'tau');r=fmpz_poly([int(R.to_dict().get((a,0),0))for a in range(int(R.degrees()[0])+1)]);c,ff=r.factor();factors=[]
            for g,e in ff:
                gp=PC.from_dict({(a,0):int(v)for a,v in enumerate(g.coeffs())if v});factors.append({'polynomial':list(map(int,g.coeffs())),'degree':g.degree(),'exponent':int(e),'known_localization_unit':U.test(gp)is not None})
            record={'support_index':hi,**h,'curve':curve,'F_reflected':str(F),'resultant':list(map(int,r.coeffs())),'integer_content':str(c),'factors':factors};records.append(record);(scratch/'partial.json').write_text(json.dumps({'records':records},indent=2)+'\n');print('REMAINING_SUPPORT_RESULTANT',hi,h['degrees'],curve,'rawdeg',r.degree(),'field_factors',[(q['degree'],q['exponent'],q['known_localization_unit'])for q in factors],'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);report={'status':'EXACT_REMAINING_SIX_SUPPORT_RESULTANTS_NOT_AS_EXCLUSION','records':records,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');write_new_archive(ROOT/'research_inputs/first_I_remaining_support_resultants.json.gz',report);return report
if __name__=='__main__':run()
