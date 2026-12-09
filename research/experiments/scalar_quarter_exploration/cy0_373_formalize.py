from pathlib import Path
import json
slug='scalar_quarter_one_point_remaining_net_stabilizers'
src=Path('work/cy0_373_plane_stabilizers.py').read_text();src=src.replace("sys.path.insert(0,'code')",'from pathlib import Path\nROOT=Path(__file__).resolve().parents[1]')
src+='''\nreport={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Full GL3 stabilizers of plane quadratic nets R0 and R1; induced square and square-free flag actions.','R0_stabilizer':'diag(D²/C,C,D), C*D nonzero; GL stabilizer Gm², projective Gm','R0_line_and_dual_plane_representatives':['(1,1,lambda), lambda modulo sign','(1,0,1)','(1,0,0)','(0,1,1)','(0,1,0)','(0,0,1)'],'R1_stabilizer':'Gm times S3, generated projectively by diag(1,zeta,zeta²) and interchange c,d','limitations':['These are stabilizers of plane nets, not automorphism groups of AS algebras.','No exclusion or classification of all lifts is inferred; independent audit pending.']}\n(ROOT/'certificates/scalar_quarter_one_point_remaining_net_stabilizers_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n')\n'''
Path('code/verify_'+slug+'.py').write_text(src)
