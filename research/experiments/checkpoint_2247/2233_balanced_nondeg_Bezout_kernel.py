import sys,inspect,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
import scalar_quarter_parametric_unit_kernel as mod
from scalar_quarter_fixed_projection_kernel import Y
src=inspect.getsource(mod.reconstruct_unit_kernel);needle='        if candidate is None:break';replacement='''        if candidate is None:
            # Two unimodular Bezout row steps: u*w-(u*w-1)=1.
            factor=field.from_sympy(u);fw=field.from_sympy(w);fuw=field.from_sympy(u*w-1)
            changed=False
            for col in [46,50]:
                ii=next((i for i in range(rank,256)if rows[i].get(col)==fw),None)
                jj=next((i for i in range(rank,256)if rows[i].get(col)==fuw),None)
                if ii is None or jj is None:continue
                old=rows[ii];other=rows[jj];combined={k:factor*old.get(k,field.zero)-other.get(k,field.zero)for k in set(old)|set(other)};combined={k:co for k,co in combined.items()if co};assert combined[col]==field.one
                rows[ii]=combined;rows[jj]=old;changed=True;print('UNIMODULAR_BEZOUT_STEP',rank,col,flush=True)
            if changed:
                for i in range(rank,256):
                    for j,co in rows[i].items():
                        if j not in pivots and unit(co):
                            score=len(rows[i])
                            if candidate is None or score<candidate[0]:candidate=(score,i,j,co)
            if candidate is None:break''';assert needle in src;src=src.replace(needle,replacement);a,b,c,d=Y;x,y,u,w=s.symbols('x y u w',real=True);ns=mod.__dict__.copy();ns.update({'u':u,'w':w});exec(src,ns);print('START_GLOBAL_VONE_UNIMODULAR_KERNEL',flush=True);data=ns['reconstruct_unit_kernel']([a*b,a*d,b*d-a*a,c*d,d*d-a*c,x*a*a+y*a*c+u*b*b+b*c+w*c*c],(x,y,u,w),());print('GLOBAL_VONE_KERNEL',data['kernel'].shape,flush=True);assert all(s.fraction(co)[1].is_number for co in data['kernel']);report={'scope':'ALLv1fourparams,NOparameterinverted. Two explicitunimodularBezoutrowsteps giveconstantunitpivots;bothoriginalcyclicmapschecked.','kernel':[[str(co)for co in row]for row in data['kernel'].tolist()],'free_rows':data['free_rows'],'parameters':['x','y','u','w']};Path('work/2233_balanced_nondeg_vone_global_kernel.json').write_text(json.dumps(report,indent=2)+'\n')
