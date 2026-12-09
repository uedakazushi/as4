exec(open('work/5095_third_S_coordinate_and_even_Y_gcd.py').read().split('gcd=None')[0])
from first_I_resonant_third_all_finite_Punit_AS import separate_graphs
from first_I_resonant_third_degree40_open import leafpoly
from flint import nmod_poly,fmpq_mpoly_ctx,fmpq_mpoly
_,graphs=separate_graphs(P,E.square);pmod=65537;im=256;g=qqpoly('u^4-120*u^3+270*u^2-120*u+1')
def qm(co):return int(co.numerator)*pow(int(co.denominator),-1,pmod)%pmod
def polyvalue(p,at):return sum(qm(c)*pow(at,j,pmod)for j,c in enumerate(p.coeffs()))%pmod
roots=[(-int(q[0])*pow(int(q[1]),-1,pmod))%pmod for q,e in nmod_poly([qm(c)for c in g.coeffs()],pmod).factor()[1]if q.degree()==1];assert len(roots)==4
out=[]
for at in roots:
 rr=polyvalue(qqpoly(graphs['u^4-120*u^3+270*u^2-120*u+1']['critical_r_graph']),at);yy=polyvalue(qqpoly(graphs['u^4-120*u^3+270*u^2-120*u+1']['critical_Punit_Y_plus']),at)
 def leaf(v):return(polyvalue(leafpoly(v.real),at)+im*polyvalue(leafpoly(v.imag),at))*pow(polyvalue(leafpoly(v.den),at),-1,pmod)%pmod
 def kval(v):return(leaf(v.a)+rr*leaf(v.b))%pmod
 def evale(v):return(kval(v.a)+yy*kval(v.b))%pmod
 sq=evale(F.square);etas=S.sqrt_mod(sq,pmod,all_roots=True)
 if not etas:continue
 eta=int(etas[0])
 def val(v):return(evale(v.a)+eta*evale(v.b))%pmod
 hh=pow(at,pow(3,-1,pmod-1),pmod);alpha=(3+2*rr)%pmod;delta=(3-2*rr)%pmod;xx=(alpha*hh*hh+(1+delta)*pow(hh,-1,pmod))%pmod;y0=((1+alpha)*hh+delta*pow(hh,-2,pmod))%pmod
 fam=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pairs=list(__import__('itertools').combinations(range(12),2));cs=[2,1,3,3,2,4,2,2,1,4,3,3];V=[]
 for ix in fam['compact_free_rows']:
  a,b=pairs[ix];V.append(val(C[a][b])*pow(hh,cs[a]+cs[b],pmod)%pmod)
 assert V[4]==0 and V[11]==1 and xx*y0%pmod==33
 fields={'A':V[1],'B':V[3],'C':V[6],'D':V[8],'f':V[5],'j':V[9],'p':(V[0]+2*V[7])%pmod,'x':xx,'y':y0};known=json.load(open('work/5133_global_Szero_chart_polynomial_setup.json'));pp=S.Poly(S.sympify(Path('work/5135_Szero_Gamma_full_Q15_15Pf_satP.in').read_text().splitlines()[-1].replace('^','**')),*S.symbols('A B C D f j p x y'),domain=S.QQ);pv=sum(qm(co)*__import__('functools').reduce(lambda a,b:a*b%pmod,[pow(fields[str(v)],e,pmod)for v,e in zip(pp.gens,mon)],1)for mon,co in pp.terms())%pmod;assert pv;fields['z']=pow(pv,-1,pmod)
 lines=Path('work/5140_Szero_Gamma_aux_satP_elim_2GiB.in').read_text().splitlines();names=lines[0].split(',');ctx=fmpq_mpoly_ctx.get(tuple(names));values=[fields[n]for n in names];polys='\n'.join(lines[2:]).split(',')
 for j,text in enumerate(polys):
  v=fmpq_mpoly(text.strip(),ctx);value=sum(qm(co)*__import__('functools').reduce(lambda a,b:a*b%pmod,[pow(a,int(e),pmod)for a,e in zip(values,es)],1)for es,co in v.to_dict().items())%pmod;assert not value,('ORIGINAL_SOURCE_POSITIVE_CONTROL_FAIL',at,j,value)
 out.append({'u':at,'r':rr,'x':xx,'y':y0,'eta':eta,'saturated_polynomial_count':len(polys)});print('PASS_ORIGINAL_THIRD_SZERO_POSITIVE_CONTROL_ALL32_SOURCE_EQUATIONS',out[-1],flush=True)
assert out;Path('work/5145_Szero_original_source_modular_positive_control.json').write_text(json.dumps({'status':'PASS_ORIGINAL_THIRD_SZERO_MODULAR_SOURCE_POSITIVE_CONTROL','points':out,'only_modular_positive_control_not_QQ_proof':True},indent=2)+'\n')
