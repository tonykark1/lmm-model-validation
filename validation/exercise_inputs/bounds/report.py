import csv,json,statistics as s,math
from pathlib import Path
root=Path(__file__).resolve().parent
rows=[json.loads(p.read_text()) for p in sorted(root.glob('block-*.json'))]
assert len(set(r['seed'] for r in rows))==len(rows)
with (root/'summary.csv').open('w',newline='') as f:
 w=csv.writer(f)
 w.writerow('beta,policy,inner,outer,lower_bp,lower_se,gap_bp,gap_se,upper_bp,upper_se,paired_neural_minus_cubic_bp,paired_se'.split(','))
 for b in (1,.1,.02):
    data=[r for r in rows if r['beta']==b]
    if len(data)<2: continue
    for i,name in enumerate(['cubic','neural']):
        for j,h in enumerate([64,256,1024]):
            lo=[r['lower'][i] for r in data]
            gap=[r['gap'][j][i] for r in data]
            up=[x+y for x,y in zip(lo,gap)]
            diff=[r['lower'][1]-r['lower'][0] for r in data]
            w.writerow([b,name,h,sum(r['n'] for r in data)]+[round(y,6) for x in [lo,gap,up,diff] for y in (s.mean(x),s.stdev(x)/math.sqrt(len(x)))])
