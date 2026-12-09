import sys,json,math,itertools
from pathlib import Path
ns={};exec(Path('work/2107_squared_residual_squares.py').read_text().split('reports=[]')[0],ns);R=ns['R'];q=R.gens[-1];D=ns['D'];v=R.gens;normalize=ns['normalize'];g=q*q+8*q+8
from scalar_quarter_nonreduced_211_cas import replay
def reducep(pp):return pp.compose(v[1],R.one).rem(g)
ss=[reducep(normalize(D['pfaffian'](tuple(range(6))+(j,k)))) for j,k in itertools.combinations(range(6,12),2)];ss=[pp for pp in ss if pp];P=reducep(ns['P0']);targets=[reducep(pp) for pp in ns['targets']];sat=reducep(q*(q+1)*(q+2)*P)
def fmt(pp):
 den=math.lcm(*[int(co.denominator) for co in pp.values()]);return str(pp*den)
script='ring scalarQuarterRing=0,(v0,v2,v3,v4,v6,v7,v9,v10,u,h),dp;\nideal I='+','.join(fmt(pp) for pp in ss)+','+str(g)+',h*('+fmt(sat)+')-1;\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int i=1;i<=ncols(RI);i++){if(RI[i]!=0){ERROR("Originalsource");}}print("GB_BEGIN");print(G);print("GB_END");ideal T='+','.join(fmt(pp) if pp else '0' for pp in targets)+';ideal RT=reduce(T,G);for(int j=1;j<=ncols(RT);j++){if(RT[j]!=0){ERROR("Actualsquaretarget");}}print("SMALL_SQUARED_EXCEPTION_QQ_SQUARE_PASS");quit;\n'
Path('work/2116_squared_exception_small_QQ.sing').write_text(script);print('SMALL_EXCEPTION_INPUT',len(ss),len(script),flush=True)
try:
 rr=replay(script,'squared_exception_small_QQ','scalar_quarter_Kronecker_samples_discovery','SMALL_SQUARED_EXCEPTION_QQ_SQUARE_PASS',timeout=45,return_stdout=True);print(rr.pop('stdout')[-2200:],flush=True)
except Exception as error:rr={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-500:]};print(rr,flush=True)
Path('work/2116_squared_exception_small_QQ.json').write_text(json.dumps(rr,indent=2)+'\n')
