from pathlib import Path
p=Path('work/2982_point_iterated_cubic_saturation.py').read_text().replace('2982','2988').replace('[(7,11),(3,5)]','[(2,1),(4,4),(6,9),(3,2),(4,3),(1,2*pow(9,-1,1009)%1009),(4,35*pow(9,-1,1009)%1009),(1,1)]')
exec(compile(p,'boundary_point_diagnostics','exec'))
