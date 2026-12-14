from pathlib import Path
import numpy as np,pandas as pd,json
P=Path(__file__).resolve().parent; R=P/'results'
a=pd.read_csv(P/'data/A549_digitized.csv'); assert len(a)==45 and not a.duplicated(['TNF-alpha (ng/mL)','Time (h)']).any()
r=pd.read_csv(R/'singlet_oxygen_reference.csv'); assert np.isclose(r.Y_r.iloc[0],8.75e-7,rtol=1e-12)
o=pd.read_csv(R/'oxygen_sweep.csv'); assert np.all(np.diff(o.visible_per_triplet)<0) and np.all(np.diff(o.NIR_per_triplet)>0)
s=pd.read_csv(R/'lhs_samples.csv'); assert len(s)==8192 and (s[['Y_visible','Y_NIR','visible_cps','NIR_emitted_s']]>=0).all().all()
c=json.loads((R/'checks.json').read_text()); assert c['lipid_balance_max_M']<1e-12 and c['impulse_integral_max_relative_error']<2e-5 and c['intensity_log_sensitivity_rank']==1
assert len(pd.read_csv(R/'A549_conditional_inverse.csv'))==405
print('PASS: A549 uniqueness, radiative yield, monotonic scenario, LHS positivity, flux balance, impulse check, structural rank and inverse table.')
