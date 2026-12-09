from pathlib import Path
import json,sympy as S,subprocess,os,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));h=S.Symbol('hh');ss,ff,x,y,t=S.symbols('v4 v5 x y t');sub={x:2,y:3,t:7};H=h**3-3*h*h+2*h-1;den=S.sympify(D['auxiliary_denominator']).subs(sub);iv=S.invert(den,H,h);lines=['ring r=0,(hh,v4,v5),dp;','option(redSB);','poly H='+str(H).replace('**','^')+';'];quads=[]
for q in D['quadrics']:quads.append(str(S.Poly(S.sympify(q).subs({y:3,t:7}),h).rem(S.Poly(H,h)).as_expr()).replace('**','^'))
lines+=['ideal I=H,'+','.join(quads)+';','ideal G=std(I);','print("QUOTIENT_DIM="+string(vdim(G)));','ideal K=kbase(G);','print("KBASE="+string(K));','poly v4=v4;','poly v5=v5;']
# v4 and v5 already ring variables, do not redeclare them.
lines=lines[:-2]
for name,q in zip(D['auxiliary_coordinates'],D['auxiliary_numerators']):lines.append('poly '+name+'=reduce(('+str(S.sympify(q).subs(sub)).replace('**','^')+')*('+str(iv).replace('**','^')+'),G);')
lines+=['poly v1=reduce(2*hh*((3-2*hh)*v4-7*v5+uu),G);','poly v3=reduce((3-2*hh)*v4-2*uu,G);','poly v6=reduce(7*v5-uu,G);','poly v8=reduce(hh*uu,G);','poly v11=1;']
for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 co=[S.sympify(z).subs(sub)for z in row];terms=['('+str(z).replace('**','^')+')*v'+str(k)for k,z in enumerate(co)if k!=j and z];lines.append('poly v'+str(j)+'=reduce(-('+'+'.join(terms)+')/('+str(co[j])+'),G);')
for j in range(12):lines.append('print("VV'+str(j)+'="+string(reduce(v'+str(j)+',G)));')
lines.append('quit;');
# Canonical FLINT output places rational coefficients before monomials; Singular parses x^2/2 as an invalid rational exponent.
cc=fmpq_mpoly_ctx.get(('hh','v4','v5'),ordering='lex')
for j,line in enumerate(lines):
 if line.startswith('ideal I='):
  lines[j]='ideal I=H,'+','.join(str(fmpq_mpoly(q,cc))for q in quads)+';'
 elif line.startswith('poly ')and'=reduce(('in line and line[5:line.index('=')] in D['auxiliary_coordinates']:
  name=line[5:line.index('=')];idx=D['auxiliary_coordinates'].index(name);expr=S.sympify(D['auxiliary_numerators'][idx]).subs(sub)*iv;lines[j]='poly '+name+'=reduce(('+str(fmpq_mpoly(str(S.expand(expr)).replace('**','^'),cc))+'),G);'
lines.insert(1,'short=0;')
Path('work/3632_linear_span.sing').write_text('\n'.join(lines)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q','work/3632_linear_span.sing'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env=env,timeout=60);Path('work/3632_linear_span_output.txt').write_text(r.stdout);assert r.returncode==0 and '?' not in r.stdout and 'error'not in r.stdout.lower(),r.stdout
ctx=fmpq_mpoly_ctx.get(('hh','v4','v5'),ordering='lex');polys=[]
for j in range(12):q=next(z.split('=',1)[1]for z in r.stdout.splitlines()if z.startswith('VV'+str(j)+'='));polys.append(fmpq_mpoly(q,ctx))
mons=sorted(set(m for q in polys for m in q.monoms()));M=fmpq_mat([[q.to_dict().get(m,0)for q in polys]for m in mons]);rep={'status':'QQ_SPECIAL_FIBER_DIAGNOSTIC_NOT_GENERIC_UPPER_BOUND','parameters':[2,3,7],'quotient_dimension':12,'linear_coordinate_rank':M.rank(),'monomial_count':len(mons),'seconds':time.monotonic()-st};print(rep,flush=True);Path('work/3632_linear_span_report.json').write_text(json.dumps(rep,indent=2)+'\n')
