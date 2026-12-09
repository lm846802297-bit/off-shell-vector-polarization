"""Precision/stencil sweep of the pinned equal-mass 30-tree catalogue.
The rational/surd kinematics are constructed afresh at every precision.
Only the catalogue/labels are reused; no NumPy evaluation is used here.
"""
import json, sys
from pathlib import Path
from collections import Counter
from itertools import permutations
import mpmath as mp
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).parent/'su2_reference'))
import rxigauge_check as cat

cyc = ((0,1,2),(1,2,0),(2,0,1))
W, G, color = cat.W, cat.G, cat.color
def sc(a,x): return tuple(a*y for y in x)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def sub(x,y): return add(x,sc(-1,y))
def vsum(xs): return tuple(sum(c) for c in zip(*xs))
def dot(x,y): return x[0]*y[0]-sum(x[i]*y[i] for i in (1,2,3))

def one(dps, counts):
    with mp.workdps(dps):
        m=mp.mpf(1); M=mp.mpf("0.79"); a=mp.mpf("0.31"); v=m/a
        g=2*a; gh=g*m; xi=mp.mpf("1.7"); I=mp.j
        r3=mp.sqrt(3); sqrt7=mp.sqrt(7)
        k=((2,0,0,r3),(2,0,0,-r3),(-mp.mpf(5)/4,-mp.mpf(3)/4,0,0))
        e=((r3,0,0,2),(0,1,2,0),(mp.mpf(3)/4,mp.mpf(5)/4,0,1))
        H=sc(-1,vsum(k)); d=mp.sqrt(dot(H,H)/4-M*M)
        p=add(sc(mp.mpf(".5"),H),(0,0,d,0)); r=sub(H,p)
        n=(-3/(4*sqrt7),11/(4*sqrt7),0,I)
        checks=[dot(n,n),dot(n,p),dot(n,r),dot(p,p)-M*M,dot(r,r)-M*M,
                *[dot(k[i],k[i])-m*m for i in range(3)],*[dot(k[i],e[i]) for i in range(3)]]
        assert max(map(abs,checks)) < 100*mp.eps
        eye=[tuple(int(i==j) for i in range(4)) for j in range(4)]
        metric=[1,-1,-1,-1]
        def vertex(tag,f,p,e):
            wi=[i for i,t in enumerate(f) if t in W]
            if tag=='WWW':
                return g*sum(cat.eps(color[f[i]],color[f[j]],color[f[l]])*
                    dot(e[i],e[j])*dot(sub(p[i],p[j]),e[l]) for i,j,l in cyc)
            scal=mp.fprod(e[j] for j in range(len(f)) if j not in wi)
            if tag in ('WWh','WWhh','WWGG'):
                return I*(gh if tag=='WWh' else 2*a*a)*dot(*(e[i] for i in wi))*scal
            if tag=='WhG':
                j=f.index('h'); i=wi[0]; l=next(t for t in range(len(f)) if f[t] in G)
                return a*dot(sub(p[j],p[l]),e[i])*scal
            if tag=='WGG':
                i=wi[0]; j,l=[t for t in range(3) if t!=i]
                return a*cat.eps(color[f[i]],color[f[j]],color[f[l]])*dot(sub(p[l],p[j]),e[i])*scal
            if tag in ('hhh','hGG','hhhh','hhGG','GGGG'):
                z=3 if tag in ('hhh','hhhh') or (tag=='GGGG' and len(set(f))==1) else 1
                return -I*z*M*M/(v if len(f)==3 else v*v)*scal
            if tag=='WWWW':
                return -I*g*g/4*sum(sum(cat.eps(color[f[i]],color[f[j]],q)*
                    cat.eps(color[f[l]],color[f[t]],q) for q in range(3))*dot(e[i],e[l])*
                    dot(e[j],e[t]) for i,j,l,t in permutations(range(4)))
            raise ValueError(tag)
        def prop(f,p,x):
            p2=dot(p,p)
            if f in W: return sc(-I/(p2-m*m),sub(x,sc((1-xi)*dot(p,x)/(p2-xi*m*m),p)))
            return I*x/(p2-(M*M if f=='h' else xi*m*m))
        def parts(z):
            ps=(*k,add(p,sc(z,n)),sub(r,sc(z,n))); es=(*e,1,1)
            def go(tree, root=False):
                if isinstance(tree,int): return ps[tree],es[tree]
                typ,tag,ch=tree; kids=[go(T) for _,T in ch]; q=vsum(p for p,_ in kids)
                f=(typ,*(f for f,_ in ch)); pp=(sc(-1,q),*(p for p,_ in kids)); ee=tuple(x for _,x in kids)
                def val(u): return vertex(tag,f,pp,(u,*ee))
                if root: return val(es[2])/g
                x=tuple(metric[j]*val(u) for j,u in enumerate(eye)) if typ in W else val(1)
                return q,prop(typ,q,x)
            vals=[0,0,0]
            for c,t in zip(cat.CLASSES,cat.GRAPHS):
                vals[('vector','singleG','doubleG').index(c)]+=go(t,True)
            return tuple(vals)
        def U(q,x): return sc(1/(dot(q,q)-m*m),sub(x,sc(dot(q,x)/(m*m),q)))
        def V(p,e): return sum(dot(e[i],e[j])*dot(sub(p[i],p[j]),e[l]) for i,j,l in cyc)
        def unitary(z):
            pp=add(p,sc(z,n)); rr=sub(r,sc(z,n))
            c0=2*a*a*(1+3*M*M/(dot(H,H)-M*M)); vals=[]
            for i,j,l in cyc:
                Ki=add(k[i],H); w=add(sc(c0,e[i]),sc(gh**2,add(U(add(k[i],pp),e[i]),U(add(k[i],rr),e[i]))))
                vals.append(V((Ki,k[j],k[l]),(U(Ki,w),e[j],e[l])))
                for x,y in ((pp,rr),(rr,pp)):
                    L,Q=add(k[i],x),add(k[j],y)
                    vals.append(gh**2*V((L,Q,k[l]),(U(L,e[i]),U(Q,e[j]),e[l])))
            return sum(vals)
        roots=lambda msq: [-(dot(add(q,x),add(q,x))-msq)/(sg*2*dot(q,n)) for q in k for x,sg in ((p,1),(r,-1))]
        pu,un=roots(m*m),roots(xi*m*m); allp=pu+un
        index=6; pole=allp[index]
        radius=mp.mpf(".17")*min(1,*(abs(pole-x) for i,x in enumerate(allp) if i!=index))
        assert radius > 0
        z=mp.mpc(".13",".29"); vals=parts(z); ua=unitary(z)
        def f(x): return mp.nstr(x,dps)
        cx=lambda z: [f(mp.re(z)),f(mp.im(z))]
        output=[]
        for N in counts:
            acc=[mp.mpc(0)]*3
            for j in range(N):
                w=radius*mp.exp(2*I*mp.pi*j/N); values=parts(pole+w)
                for l in range(3): acc[l]+=values[l]*w/N
            output.append(dict(nodes=N,scaled_spurious=f(abs(sum(acc))/max(1,sum(map(abs,acc)))),
                               component_residues=list(map(cx,acc))))
        return dict(dps=dps,xi=f(xi),fixture=dict(k=list(map(lambda a:list(map(cx,a)),k)),
                  e=list(map(lambda a:list(map(cx,a)),e)),p=list(map(cx,p)),r=list(map(cx,r)),n=list(map(cx,n))),
                    max_kinematic_defect=f(max(map(abs,checks))), selected_candidate_pole=cx(pole),
                    radius=f(radius),scaled_finite_amplitude_difference=f(abs(sum(vals)-ua)/max(1,abs(ua),sum(map(abs,vals)))),
                    samples=output)
if __name__=='__main__':
    assert Counter(cat.CLASSES)=={'vector':18,'singleG':6,'doubleG':6}
    results=[one(d,N) for d,N in ((17,(12,24)),(40,(12,24)),(65,(12,24,48,96)))]
    print(json.dumps(dict(scope="Equal-mass SU(2): one fresh exact-kinematics checkpoint, not the 52-tree split-mass run",
                          mpmath=mp.__version__,python=sys.version,rows=results),indent=2,allow_nan=False))
