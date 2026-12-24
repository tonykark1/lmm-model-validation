"""Tuned retest of the matched-input comparison. Settings are chosen on tuning batches, then scored on fresh ones.

    python validation/exercise_inputs/tuned.py tune 0     # one tuning batch, all settings
    python validation/exercise_inputs/tuned.py exam 0     # one exam batch, chosen settings
    python validation/exercise_inputs/tuned.py report     # tables from the saved batches

Run from the repository root. Rscript must be on the PATH, or set RSCRIPT to its full path.
"""
import csv,math,os,subprocess,sys,tempfile
from pathlib import Path
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np
from scipy.special import expit
from scipy.stats import t as student

here=Path(__file__).resolve().parent
CASES=[(b,s) for b in (1,.1,.02) for s in (0,-50,50)]          # correlation decay, strike shift in bp
COLUMNS=dict(ends=[0,1,2,-1],full=slice(None))
PENALTIES=[.5,5,50,500,5000,50000]
NETWORKS=[(r,e) for r in (.002,.005,.01) for e in (12,24)]     # learning rate, epochs
GENTLER=[(r,e) for r in (.00025,.0005,.001) for e in (12,24,48)]+[(.002,6)]
# exam columns: chosen settings, then the published ones, then the choice from the wider network grid
EXAM=dict(reg_ends=('ends','poly',.5),net_ends=('ends','deep',.002,24),reg_full=('full','poly',500),net_full=('full','deep',.002,12),
          published_reg_full=('full','poly',.5),published_net_full=('full','deep',.005,24),gentler_net_full=('full','deep',.001,24))

def train(X,D,Z,rng,rate,epochs):
    # Same network and objective as policy.py, with the learning rate and length as arguments.
    dims=[X.shape[1],32,16,1]
    q=[]
    for a,b in zip(dims,dims[1:]):
        q.extend([rng.normal(size=(a,b))/math.sqrt(a),np.zeros(b)])
    m=[np.zeros_like(p) for p in q]
    v=[np.zeros_like(p) for p in q]
    def forward(x):
        h=np.tanh(x@q[0]+q[1])
        g=np.tanh(h@q[2]+q[3])
        return h,g,g@q[4]+q[5]
    step=0
    for _ in range(epochs):
        order=rng.permutation(len(X))
        for s in range(0,len(order),256):
            i=order[s:s+256]
            x=X[i]
            h,g,z=forward(x)
            p=expit(z)
            dz=-D[i,None]*p*(1-p)/len(i)
            dg=(dz@q[4].T)*(1-g*g)
            dh=(dg@q[2].T)*(1-h*h)
            step+=1
            for j,r in enumerate([x.T@dh,dh.sum(0),h.T@dg,dg.sum(0),g.T@dz,dz.sum(0)]):
                m[j]=.9*m[j]+.1*r
                v[j]=.999*v[j]+.001*r*r
                q[j]-=rate*m[j]/(1-.9**step)/(np.sqrt(v[j]/(1-.999**step))+1e-8)
    return forward(Z)[2].ravel()>0

def decide(spec,A,B,rng):
    method,*setting=spec
    cash=[a[-1][:,0].copy() for a in (A,B)]
    for k in (2,1,0):
        tr,te=A[k],B[k]
        i,j=tr[:,0]>0,te[:,0]>0
        y=cash[0][i]
        now=tr[i,0]
        u=tr[i,1:]
        z=np.vstack((u,te[j,1:]))
        z=(z-u.mean(0))/np.maximum(u.std(0),1e-8)
        n=len(y)
        if method=='deep':
            go=train(z[:n],(now-y)/100,z,rng,*setting)
        else:
            t=z[:,0]
            d=np.column_stack([np.ones(len(t)),t,t*t,t**3])
            if method=='poly':
                a,b=np.triu_indices(z.shape[1])
                d=np.column_stack([d,z[:,1:],z[:,a[1:]]*z[:,b[1:]]])
            penalty=(setting[0] if method=='poly' else 0)*np.eye(d.shape[1])
            if method=='poly' and setting[0]!=.5:
                penalty[0,0]=0          # .5 keeps the published form. Larger penalties must not shrink the average
            x=d[:n]
            go=np.r_[now,te[j,0]]>d@np.linalg.solve(x.T@x+penalty,x.T@y)
        for c,mask,g,s in zip(cash,(i,j),np.split(go,[n]),(tr,te)):
            c[mask]=np.where(g,s[mask,0],c[mask])
    return cash[1]

def batch(case,seed,specs,n=12000):
    """Mean gain in bp over the cubic rule on the swap rate, for each named setting, on 2n fresh paths."""
    beta,shift=case
    path=Path(tempfile.gettempdir())/f'tuned_{os.getpid()}.bin'
    subprocess.run([os.environ.get('RSCRIPT','Rscript'),'--vanilla',str(here/'paths.R'),str(path),str(beta),'4',str(shift),str(n),str(seed)],
                   cwd=here.parents[1],check=True)
    with path.open('rb') as f:
        def read(m):
            return [np.fromfile(f,count=m*d).reshape(d,m).T.copy() for d in (18,14,10,6)],np.fromfile(f,count=1)[0]
        A,_=read(n)
        B,benchmark=read(2*n)
        assert not f.read(1)
    path.unlink()
    base=decide(('cubic',),A,B,None)
    assert abs(base.mean()-benchmark)<1e-6
    out=dict(cubic=base.mean())
    for name,(cols,*spec) in specs.items():
        c=COLUMNS[cols]
        out[name]=(decide(spec,[a[:,c] for a in A],[b[:,c] for b in B],np.random.default_rng(seed+3))-base).mean()
    return out

def report():
    with (here/'tuned_batches.csv').open() as f:
        rows=list(csv.DictReader(f))
    def interval(x,cases=9):
        # 95% for nine cases together (Bonferroni)
        return x.mean(),student.ppf(1-.025/cases,len(x)-1)*x.std(ddof=1)/math.sqrt(len(x))
    pairs=dict(tuned=('net_full','reg_full'),gentler=('gentler_net_full','reg_full'),published=('published_net_full','published_reg_full'),ends=('net_ends','reg_ends'))
    for beta,shift in sorted(CASES):
        s=[r for r in rows if (float(r['beta']),int(r['strike_shift_bp']))==(beta,shift)]
        print(f'decay {beta}, strike {shift:+d} bp, {len(s)} batches')
        for k in EXAM:
            x=np.array([float(r[k]) for r in s if r[k]])
            print(f'   {k:20s} {x.mean():7.3f}')
        for name,(a,b) in pairs.items():
            m,h=interval(np.array([float(r[a])-float(r[b]) for r in s if r[a]]))
            print(f'   network - regression, {name:10s} {m:+.3f} +- {h:.3f}  {"network" if m>h else "regression" if m<-h else "level"}')

if __name__=='__main__':
    if sys.argv[1]=='report':
        report()
    else:
        j=int(sys.argv[2])
        if sys.argv[1]=='tune':
            specs={f'{c}|poly|{p}':(c,'poly',p) for c in COLUMNS for p in PENALTIES}
            specs|={f'{c}|deep|{r}|{e}':(c,'deep',r,e) for c in COLUMNS for r,e in NETWORKS}
            specs|={f'full|deep|{r}|{e}':('full','deep',r,e) for r,e in GENTLER}
        else:
            specs=EXAM
        for name,value in batch(CASES[j%9],(810_000_000 if sys.argv[1]=='tune' else 820_000_000)+10*j,specs).items():
            print(f'{name:20s} {value:.5f}')
