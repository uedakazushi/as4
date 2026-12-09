#!/usr/bin/env python3
"""One finite exact determinant on a sparse numeric basis of the cubic S matrix."""
import json,signal,time
from flint import fmpz_mpoly,nmod_mat
from first_I_uniform_cubic_rank import ROOT,PC,Units,generate
from first_I_reflected_regular_points import archive,Point
from first_I_cyclotomic_closed_point_lift import pivots
from first_I_quadratic_minor_probe import determinant

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_Q3_S_sparse_minor';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped sparse determinant'
    def expired(a,b):raise TimeoutError('180-second sparse cubic S determinant')
    signal.signal(signal.SIGALRM,expired);signal.alarm(180);data=json.loads((ROOT/'work/first_I_Q3_S_matrix_rank/report.json').read_text());M=[[fmpz_mpoly(s,PC)for s in row]for row in data['integer_polynomial_matrix']];factors=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz')['fixed_factor_polynomials'];units=Units(generate(scratch/'units')['S21_factors']+factors);p=Point(4,3)
    for f in generate(scratch/'point_units')['S21_factors']+factors:p.nonzero(f,'sparse_minor_discovery_point')
    order=sorted(range(len(M[0])),key=lambda j:(sum(len(row[j])for row in M),j));A=nmod_mat([[int(row[j](p.k,p.tau))%p.p for j in order]for row in M],p.p);cols=[order[j]for j in pivots(A)];assert len(cols)==22;print('CUBIC_S_SPARSE_MINOR_BEGIN',cols,'seconds',time.monotonic()-start,flush=True)
    try:
        d=determinant([[row[j]for j in cols]for row in M]);assert d;content,ff=d.factor();assert content and all(e>0 for f,e in ff);unit=units.test(d);report={'status':'EXACT_CUBIC_S_SELECTED22_MINOR','columns':cols,'determinant':str(d),'factorization':[{'polynomial':str(f),'degrees':list(map(int,f.degrees())),'exponent':int(e)}for f,e in ff],'integer_content':str(content),'known_unit_test':unit,'seconds':time.monotonic()-start};print('CUBIC_S_MINOR_FACTORS',[(r['degrees'],r['exponent'])for r in report['factorization']],'unit',unit is not None,'seconds',time.monotonic()-start,flush=True)
    except BaseException as e:report={'status':'NO_EXACT_CUBIC_S_MINOR','error':str(e),'columns':cols,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');raise
    signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report

if __name__=='__main__':run()
