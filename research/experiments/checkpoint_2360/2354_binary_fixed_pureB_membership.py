from pathlib import Path
src=Path('work/2351_binary_polynomial_module_discovery.py').read_text();exec(compile(src[:src.index('base=list(raw.values())')],'work/2351_setup','exec'));prime=1000000007;tt=3;sources=[q for q,char,ix,j in raw.values()]
def evaluate(poly):
 out={}
 for mon,c in poly.to_dict().items():out[mon[:12]]=(out.get(mon[:12],0)+int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(tt,mon[12],prime))%prime
 return{m:c for m,c in out.items()if c}
ss=[evaluate(p)for p in sources];ts=[evaluate(p)for p in targets];mons=sorted({m for p in ss+ts for m in p});mi={m:j for j,m in enumerate(mons)}
def rw(p):
 out=[0]*len(mons)
 for m,c in p.items():out[mi[m]]=c
 return out
E,rank=nmod_mat([rw(p)for p in ss],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];rr=[rw(p)for p in ts];coef=nmod_mat([[r[j]for j in piv]+[0]*(E.nrows()-rank)for r in rr],prime);rem=nmod_mat(rr,prime)-coef*E;members=[not any(rem[k,j]for j in range(rem.ncols()))for k in range(4)];print('FIXED_T3_PURE_B_TARGET_MEMBERS',members,'RANK',rank,flush=True);Path('work/2354_binary_fixed_pureB_membership.json').write_text(json.dumps({'scope':'GFdiscoveryonly','t':3,'prime':prime,'rank':rank,'members':members},indent=2)+'\n')
