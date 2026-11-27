# Adds corrected MNI coordinates to SampleAnnot_all.csv (columns corrected_mni_x, _y, _z), matched by well_id.
# Source: alleninf (Gorgolewski et al. 2014), alleninf/data/corrected_mni_coordinates.csv: each donor's samples
# re-registered to MNI152 with a nonlinear (ANTs) transform, which places them on the template better than
# Allen's own affine coordinates. The page draws the corrected positions and keeps Allen's (mni_x, _y, _z).
#   python corrmni.py <corrected_mni_coordinates.csv>     then re-run make_bundle.sh
import sys, csv, os
here = os.path.dirname(os.path.abspath(__file__)); path = os.path.join(here, '..', 'SampleAnnot_all.csv')
cor = {r['well_id']: r for r in csv.DictReader(open(sys.argv[1]))}
rows = list(csv.DictReader(open(path, newline='')))
fields = [f for f in rows[0].keys() if not f.startswith('corrected_mni_')] + ['corrected_mni_x', 'corrected_mni_y', 'corrected_mni_z']
miss = 0
for r in rows:
    c = cor.get(r['well_id'])
    if c is None: miss += 1
    for a in 'xyz': r[f'corrected_mni_{a}'] = f"{float(c[f'corrected_mni_{a}']):.2f}" if c else ''
with open(path, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields, lineterminator='\n'); w.writeheader(); w.writerows(rows)
print(len(rows), 'samples;', miss, 'without a corrected position')
