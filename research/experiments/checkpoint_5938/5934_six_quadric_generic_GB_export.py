from pathlib import Path
import json
m=json.load(open('work/5906_conditional_six_free_model.json'))
for p in[0,1009]:
 text='ring R=('+str(p)+',k,tau),('+','.join('v'+str(i)for i in range(6))+'),dp;\noption(redSB);\nideal I='+',\n'.join(m['quadrics'])+';\nprint("SIX_QUAD_GENERIC_LOADED");\nideal G=std(I);\nprint("SIX_QUAD_GENERIC_GB_BEGIN");size(G);G;\nprint("SIX_QUAD_GENERIC_GB_END");\nquit;\n';Path('work/5934_six_quadric_generic_'+str(p)+'.sing').write_text(text)
