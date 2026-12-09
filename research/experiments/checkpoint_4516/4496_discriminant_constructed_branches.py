from pathlib import Path
import json,sympy as S,time
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));rr,hh,y,t,x,sv,fv=S.symbols('rr hh y t x v4 v5');read=lambda z:S.sympify(z.replace('^','**'));out={}
for label,hval in [('double',rr),('simple',rr**-2)]:
 sub={hh:hval,x:rr**2+2/rr,y:2*rr+rr**-2,t:0};q=[S.factor(read(z).subs(sub,simultaneous=True))for z in D['quadrics']];den=S.factor(read(D['auxiliary_denominator']).subs(sub,simultaneous=True));aux=[S.factor(read(z).subs(sub,simultaneous=True)/den)for z in D['auxiliary_numerators']];print(label,'den=',den,flush=True);print('quadrics',*[str(z)for z in q],sep='\n',flush=True);G=S.groebner(q,sv,fv,domain=S.QQ.frac_field(rr));V=[S.Integer(0)]*12;V[4]=sv;V[5]=fv;V[7]=aux[1];V[9]=aux[2];V[1]=2*hval*((sub[y]-2*hval)*sv+aux[0]);V[3]=(sub[y]-2*hval)*sv-2*aux[0];V[6]=-aux[0];V[8]=hval*aux[0];V[11]=1
 for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
  cs=[read(c).subs(sub,simultaneous=True)for c in row];V[j]=S.cancel(-sum(cs[k]*V[k]for k in range(12)if k!=j)/cs[j])
 C={}
 for row,(i,j)in zip(D['global_kernel_numerator'],__import__('itertools').combinations(range(12),2)):
  if j<6:C[i,j]=S.expand(sum(read(c).subs(sub,simultaneous=True)*V[k]for k,c in enumerate(row)))
 def pf(ix):
  if not ix:return S.Integer(1)
  return sum((-1 if j%2==0 else 1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix)))
 P=S.factor(G.reduce(S.expand(pf(tuple(range(6)))))[1]);print('P_REMAINDER',P,flush=True);out[label]={'quadrics':list(map(str,q)),'aux_den':str(den),'groebner_basis':[str(z.as_expr())for z in G.polys],'P_remainder':str(P),'coords':list(map(str,V))}
Path('work/4496_discriminant_constructed_branches.json').write_text(json.dumps(out,indent=2)+'\n');print('DONE',time.monotonic()-st,flush=True)
