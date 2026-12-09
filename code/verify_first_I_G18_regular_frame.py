#!/usr/bin/env python3
"""New G18 fields use the same specific-residual frame, not a large NF solve."""
import argparse,json
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_regular_quartic_frame import compute

def run():
    source=archive('research_inputs/first_I_G18_scalar_pole_intersections.json');cases=[]
    for r in source['records']:
        g=next(f['polynomial']for f in r['factors']if f['degree']>1)
        cases.append(('G18',r['original_curve'],g,r['witness']))
    result=compute(ROOT/'work/first_I_G18_regular_frame',cases)
    assert result['status']=='ALL1062_QUARTIC_POLE_CLOSED_COEFFICIENT_PAIRS_NON_AS_BY_REGULAR_SPECIFIC_RESIDUAL_FRAME'
    assert sum(r['field_degree']for r in result['records']if r['pole']=='G18')==632
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();result=run();path=ROOT/'certificates/first_I_G18_regular_quartic_frame.json'
    if a.generate:assert not path.exists(),'do not overwrite fixed evidence';path.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==archive(str(path.relative_to(ROOT))),'G18 frame witness mismatch'
    (ROOT/'work/first_I_G18_regular_frame/report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],flush=True)
