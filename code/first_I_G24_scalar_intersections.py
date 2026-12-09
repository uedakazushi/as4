#!/usr/bin/env python3
import argparse,json
from first_I_reflected_regular_points import ROOT,archive
from first_I_G18_scalar_intersections import compute

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();scratch=ROOT/'work/first_I_G24_intersection_verify';result=compute(scratch,'G24');path=ROOT/'research_inputs/first_I_G24_scalar_pole_intersections.json'
    if a.generate:assert not path.exists(),'do not overwrite fixed input';path.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==archive(str(path.relative_to(ROOT))),'G24 cofactor/original-equation replay mismatch'
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],flush=True)
