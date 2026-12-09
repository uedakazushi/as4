from pathlib import Path
import sympy as sp,json,time
st=time.monotonic();t=sp.Symbol('t');z=sp.symbols('z0:9');weights=[0,2,2,1,0,1,1,0,2,2,1,0]
def plane(s,f,r):return[-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,-7*s/2-t*f-r/2,s*t+(t*t-1)*f/2+t*r/2,7*s/2+2*t*f+r/2,s*t+(t*t/2+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r]
planes=[plane(*z[3*j:3*j+3])for j in range(3)];V=[planes[w][j]for j,w in enumerate(weights)];u=[V[0]+2*V[7]]+[V[j]for j in [1,3,4,5,6,8,9,11]];M=sp.Matrix(u).jacobian(z);det=sp.factor(M.det());assert not det.has(t)and det
Path('work/4071_global_block_coordinates.json').write_text(json.dumps({'status':'EXACT_GLOBAL_UNIMODULAR_THREE_WEIGHT_BLOCK_COORDINATES','V':list(map(str,V)),'compact_inverse_coordinates':['v0+2v7','v1','v3','v4','v5','v6','v8','v9','v11'],'matrix':[[str(c)for c in row]for row in M.tolist()],'determinant':str(det),'seconds':time.monotonic()-st},indent=2)+'\n');print('EXACT_GLOBAL_BLOCK_DETERMINANT',det,flush=True)
s=Path('work/4066_t_generic_original_Pone.py').read_text();a=s.index('E=[u[');b=s.index('C=[[zero]*12');s=s[:a]+"""def plane(s,f,r):return[-2*s*a+(3-a*a)*f-a*r,3*s+2*a*f+r,(6-a*a)*f,-9*s-4*a*f-r,s,f,-7*s/2-a*f-r/2,s*a+(a*a-1)*f/2+a*r/2,7*s/2+2*a*f+r/2,s*a+(a*a/2+1)*f,-6*s*a+3*(1-a*a)*f-a*r,r]
blocks=[plane(*u[3*j:3*j+3])for j in range(3)];weights=[0,2,2,1,0,1,1,0,2,2,1,0];v=[blocks[w][j]for j,w in enumerate(weights)];assert all(not sum((c*vv for c,vv in zip(row,v)),zero)for row in L)
"""+s[b:];s=s.replace('4066_t_generic_original_Pone','4071_t_block_original_Pone').replace('timeout=120','timeout=90');Path('work/4071_t_block_original_Pone.py').write_text(s)
