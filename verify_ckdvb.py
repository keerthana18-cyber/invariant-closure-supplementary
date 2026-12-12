"""Independent re-derivation: un-normalised Q (all coefficients unknown, q_m != 0),
coefficient system rebuilt with search.system (chain rule on symbols, reduction of Y^2)."""
import sympy as sp, json, sys, os, time, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from search import system
import audit_ckdvb as A
c, aa = sp.symbols('c a')
Nf = lambda U0,U1,U2,U3,U4: U3-U2+aa*U0*U1+6*U0**2*U1-c*U1
def case(cs, out):
    k,m,dA,dB = cs; t=time.time()
    eqs,q,a,b,Q,U = system(Nf,k,m,dA,dB,[])
    lead = sp.prod(([a[-1]] if dA>=0 else [])+([b[-1]] if dB>=0 else []))*q[m]
    s=sp.Symbol('s_')
    G=sp.groebner(list(eqs)+[s*lead-1],*q,*a,*b,c,aa,s,order='grevlex')
    out.put(('INCONSISTENT' if list(G.exprs)==[1] else 'CONSISTENT', time.time()-t))
if __name__=='__main__':
    res={}
    for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'results_ckdvb.jsonl')):
        r=json.loads(l); res[tuple(r['case'])]=r['status']
    TL=int(sys.argv[1]) if len(sys.argv)>1 else 300
    todo=A.cases(); running=[]; agree=0; out=open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'verify_ckdvb.jsonl'),'w')
    while todo or running:
        while todo and len(running)<2:
            cs=todo.pop(0); q=mp.Queue(); p=mp.Process(target=case,args=(cs,q)); p.start(); running.append((cs,p,q,time.time()))
        time.sleep(0.2)
        for r in running[:]:
            cs,p,q,t0=r; msg=None
            if not q.empty(): msg=q.get()
            if msg or not p.is_alive() or time.time()-t0>TL:
                if not msg: p.terminate(); msg=('TIMEOUT',time.time()-t0)
                a1=res[tuple(cs)]; ok=(a1=='NO_SOLUTION_CERTIFIED')==(msg[0]=='INCONSISTENT') if msg[0]!='TIMEOUT' else None
                out.write(json.dumps({'case':list(cs),'audit':a1,'verify':msg[0],'agree':ok,'time':round(msg[1],2)})+'\n'); out.flush()
                print(cs,a1,msg[0],ok,round(msg[1],1),flush=True); running.remove(r)
