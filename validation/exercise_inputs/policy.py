"""Matched-input test of Bermudan exercise rules: regression vs neural network.

One batch: Rscript simulates training paths and separate test paths, every rule is
fitted on the first and scored on the second. Run from the repository root:

    python validation/exercise_inputs/policy.py [beta] [strike_shift_bp] [n_train] [seed]

Rscript must be on the PATH, or set RSCRIPT to its full path.
"""
import os,sys,subprocess,math,tempfile
from pathlib import Path
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np
from scipy.special import expit

here=Path(__file__).resolve().parent
root=here.parents[1]

def direct(X,D,Z,rng):
    # Maximize realized reward difference times sigmoid exercise probability.
    # Hard decision at zero on unseen paths.
    dims=[X.shape[1],32,16,1]
    params=[]
    for a,b in zip(dims,dims[1:]):
        params.extend([rng.normal(size=(a,b))/math.sqrt(a),np.zeros(b)])
    m=[np.zeros_like(p) for p in params]
    v=[np.zeros_like(p) for p in params]
    def forward(x):
        w,b,u,c,t,d=params
        h=np.tanh(x@w+b)
        g=np.tanh(h@u+c)
        return h,g,g@t+d
    step=0
    for epoch in range(24):
        order=rng.permutation(len(X))
        for start in range(0,len(order),256):
            i=order[start:start+256]
            x=X[i]
            h,g,z=forward(x)
            p=expit(z)
            dz=-D[i,None]*p*(1-p)/len(i)
            dg=(dz@params[4].T)*(1-g*g)
            dh=(dg@params[2].T)*(1-h*h)
            grad=[x.T@dh,dh.sum(0),h.T@dg,dg.sum(0),g.T@dz,dz.sum(0)]
            step+=1
            for j,q in enumerate(grad):
                m[j]=.9*m[j]+.1*q
                v[j]=.999*v[j]+.001*q*q
                params[j]-=.005*m[j]/(1-.9**step)/(np.sqrt(v[j]/(1-.999**step))+1e-8)
    return forward(Z)[2].ravel()>0

def decide(method,A,B,rng):
    cash=[a[-1][:,0].copy() for a in (A,B)]
    for k in (2,1,0):
        tr,te=A[k],B[k]
        i,j=tr[:,0]>0,te[:,0]>0
        y=cash[0][i]
        now=tr[i,0]
        u=tr[i,1:]
        z=np.vstack((u,te[j,1:]))
        z=(z-u.mean(0))/np.maximum(u.std(0),1e-8)
        x=z[:len(y)]
        exercise=np.r_[now,te[j,0]]
        if method=='deep':
            choose=direct(x,(now-y)/100,z,rng)
        else:
            t=z[:,0]
            design=np.column_stack([np.ones(len(t)),t,t*t,t**3])
            if method=='poly':
                a,b=np.triu_indices(z.shape[1])
                design=np.column_stack([design,z[:,1:],z[:,a[1:]]*z[:,b[1:]]])
            d=design[:len(y)]
            penalty=0 if method=='cubic' else .5
            coef=np.linalg.solve(d.T@d+penalty*np.eye(d.shape[1]),d.T@y)
            choose=exercise>design@coef
        for c,mask,go,st in zip(cash,(i,j),np.split(choose,[len(y)]),(tr,te)):
            c[mask]=np.where(go,st[mask,0],c[mask])
    return cash[1]

def batch(beta,offset,n,seed,steps=4):
    path=Path(tempfile.gettempdir())/f'berm_paths_{os.getpid()}.bin'
    subprocess.run([os.environ.get('RSCRIPT','Rscript'),'--vanilla',str(here/'paths.R'),
        str(path),str(beta),str(steps),str(offset),str(n),str(seed)],cwd=root,check=True,timeout=600)
    with path.open('rb') as f:
        def read(m):
            states=[np.fromfile(f,count=m*d).reshape(d,m).T.copy() for d in (18,14,10,6)]
            return states,np.fromfile(f,count=1)[0]
        A,_=read(n)
        B,benchmark=read(2*n)
        assert not f.read(1)
    path.unlink()
    out=dict(seed=seed,beta=beta,steps=steps,strike_shift_bp=offset,train=n,test=2*n)
    baseline=decide('cubic',A,B,np.random.default_rng(seed+3))
    assert abs(baseline.mean()-benchmark)<1e-6
    out['cubic']=baseline.mean()
    for label,cols in [('swap',slice(None,2)),('ends',[0,1,2,-1]),('full',slice(None))]:
        for method in ['poly','deep']:
            name=method+'_'+label
            reward=decide(method,[a[:,cols] for a in A],[b[:,cols] for b in B],np.random.default_rng(seed+3))
            out[name]=reward.mean()
            out[name+'_gain']=(reward-baseline).mean()
        out['method_'+label]=out['deep_'+label]-out['poly_'+label]
    for method in ['poly','deep']:
        for label in ['swap','ends']:
            out[method+'_vs_'+label]=out[method+'_full']-out[method+'_'+label]
    assert all(math.isfinite(v) for v in out.values())
    return out

if __name__=='__main__':
    args=[float(x) for x in sys.argv[1:]]
    beta,offset,n,seed=args+[1,0,12000,701000000][len(args):]
    for name,value in batch(beta,int(offset),int(n),int(seed)).items():
        print(f'{name:18s} {value:.5f}' if isinstance(value,float) else f'{name:18s} {value}')
