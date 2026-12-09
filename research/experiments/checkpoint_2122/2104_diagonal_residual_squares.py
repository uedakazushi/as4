import sys,json,math,itertools
sys.path.insert(0,'code')
from pathlib import Path
ns={};exec(Path('work/2103_diagonal_cross_span.py').read_text().split('degree=int(sys.argv[1])')[0],ns);s=ns['s'];N=ns['N'];u=ns['u'];R=ns['R'];normalize=ns['normalize'];native=ns['native_pfaffians'];replay=__import__('scalar_quarter_nonreduced_211_cas').replay
for j in [9,11]:N[:,j]=s.zeros(66,1)
D=native(N,(u,),());g=D['context'].gens();ctx=D['context'];P=D['SS'];C=D['C'];pf=D['pfaffian'];zero=ctx.constant(0);B=[[zero for j in range(6)] for i in range(6)]
for i,j in itertools.combinations(range(6),2):B[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6) if k not in [i,j]));B[j][i]=-B[i][j]
assert all(sum((C[i][k]*B[k][j] for k in range(6)),zero)==(P if i==j else zero) for i in range(6) for j in range(6))
targets=[normalize(sum((C[i][k]*B[k][j] for k in range(6)),zero)) for i in range(6,12) for j in [0,2]]
raw={}
for ix,pp in D['sources']:
 if pp:
  qq=normalize(pp);raw[str(qq/next(iter(qq.values())))]=qq
P0=normalize(P);h=s.Symbol('h');variables=[s.Symbol('v'+str(j)) for j in [0,1,2,3,5,7,8,10]]+[u,h]
def fmt(pp):
 den=math.lcm(*[int(co.denominator) for co in pp.values()]);return str(pp*den)
reports=[]
for chart in range(3):
 extra=['v3-1'] if chart==0 else ['v3','v7-1'] if chart==1 else ['v3','v7','v10-1'];script='ring scalarQuarterRing=0,('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(fmt(pp) for pp in raw.values())+','+','.join(extra)+',h*u*(u+1)*(u+2)*('+fmt(P0)+')-1;\n'
 script+='ideal G=slimgb(I);ideal RI=reduce(I,G);for(int i=1;i<=ncols(RI);i++){if(RI[i]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}\n'
 script+='ideal T='+','.join(fmt(pp) if pp else '0' for pp in targets)+';ideal RT=reduce(T,G);print("SQUARE_REMAINDERS_BEGIN");print(RT);print("SQUARE_REMAINDERS_END");print("RESIDUAL_SQUARE_DISCOVERY_PASS");quit;\n'
 Path(f'work/2104_diagonal_residual_chart{chart}.sing').write_text(script);print('RESIDUAL_START',chart,len(raw),len(script),flush=True)
 try:
  rr=replay(script,f'diagonal_residual_square_chart{chart}','scalar_quarter_Kronecker_samples_discovery','RESIDUAL_SQUARE_DISCOVERY_PASS',timeout=45,return_stdout=True);out=rr.pop('stdout');rr['computed_unit']='IS_UNIT' in out;rr['output']=out;print('RESIDUAL_RESULT',chart,out[-2400:],flush=True)
 except Exception as error:rr={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:]};print(rr,flush=True)
 reports.append(rr);Path('work/2104_diagonal_residual_squares.json').write_text(json.dumps(reports,indent=2)+'\n')
