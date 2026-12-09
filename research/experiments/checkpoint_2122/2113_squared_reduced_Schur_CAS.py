import sys,json
sys.path.insert(0,'code')
from pathlib import Path
ns={};exec(Path('work/2107_squared_residual_squares.py').read_text().split('reports=[]')[0],ns)
from scalar_quarter_parametric_schur_cas import prepare_schur,global_unit_chart
p=prepare_schur({'parameters':(ns['u'],),'inverted_parameters':(),'kernel':ns['N']});p['SS']*=p['polynomial_ring'].from_expr(ns['u']*(ns['u']+1)*(ns['u']+2))
try:r=global_unit_chart(p,'squared_reduced_v11zero_Schur_QQ','scalar_quarter_Kronecker_samples_discovery','SQUARED_REDUCED_SCHUR_QQ_UNIT_PASS',coordinate_substitutions={1:1,5:0,8:0,11:0},timeout=60);print('SCHUR_ALLPARAM_QQ_UNIT',flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-800:]};print(r,flush=True)
Path('work/2113_squared_reduced_Schur_CAS.json').write_text(json.dumps(r,indent=2)+'\n')
