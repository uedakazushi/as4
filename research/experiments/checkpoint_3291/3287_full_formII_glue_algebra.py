from pathlib import Path
import json,time,sympy as s
start=time.monotonic();x,r,y,xi,eta=s.symbols('x r y xi eta');Y=(x*x-r*r)/4;X=x*Y;E=Y**3;H1=(x+3*r)*(x*x-r*r)-8;H2=(x+r)*(x-r)**2-8;D=X**2-4*E;L=E-X+1;C=9*E-2*X**2-X+1
assert s.expand(D-Y**2*r**2)==0 and s.expand(C-L+2*D)==0
assert s.expand(H1*H2*H1.subs(r,-r)*H2.subs(r,-r)-4096*L*C)==0
xL=y*y+1/y;rL=1/y-y*y
assert s.cancel(xL*xL-rL*rL-4*y)==0
assert s.cancel(H1.subs({x:xL,r:rL})-8*(1-y**3))==0
assert s.cancel(H2.subs({x:xL,r:rL})-8*(y**3-1))==0
assert s.cancel(H2.subs({x:xL,r:-rL}))==0
xC=xi/y;rC=(xi-2)/(3*y);rel=9*y**3-2*xi**2-xi+1
for expr in [xC*xC-rC*rC-4*y,H1.subs({x:xC,r:rC})-8*(xi-2),H2.subs({x:xC,r:rC})-8*(xi-2)/3,H1.subs({x:xC,r:-rC})]:
 num,den=s.fraction(s.cancel(expr));assert s.rem(num,rel,y)==0
assert s.expand(H1.subs(x,0)+(3*r**3+8))==0 and s.expand(H2.subs(x,0)-(r**3-8))==0
assert s.expand((xi**2-4*eta)-(y*y*(x*x-4*y))).subs({xi:x*y,eta:y**3}).expand()==0
report={'status':'EXACT_QQ_ALL_ORIGINAL_FORMII_CHART_GLUE_IDENTITIES_PASS','identities':['D=y^2*r^2','C=L-2D','Norm(H1H2)=4096LC','L valid r=y^-1-y^2, H1=8(1-y^3),H2=8(y^3-1), opposite H2=0','C valid r=(xi-2)/(3y),H1=8(xi-2),H2=8(xi-2)/3,oppositeH1=0','x0 B agrees with Y-line B_r domain'],'all_full_QII_charts_classified_here':False,'note':'Polynomial glue identities only; use proved626 allclosed R plus619/620/621 and axis classifications for global exhaustion.','seconds':time.monotonic()-start};Path('work/3287_full_formII_glue_algebra.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
