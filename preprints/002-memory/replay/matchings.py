"""Recheck the thermal witness on all 417 perfect matchings.
Run with NumPy, OPENBLAS_NUM_THREADS=1 python -B test.py.
The small quotient keeps the decagons projected from the infinite lattice.
Short winding cycles are not terms of this prescribed ring law.
"""
from itertools import product
import numpy as np
edges=[(0,1),(0,2),(0,3),(1,2),(2,3),(3,1)]
steps=[(0,0,0)]*3+[(1,0,0),(0,1,0),(0,0,1)]
def plus(x,d,m=1):return tuple(a+m*b for a,b in zip(x,d))
rings=set()
def search(v,w,seen,bits):
    for j,((a,b),d) in enumerate(zip(edges,steps)):
        if w==a:z,t,h=plus(v,d),b,v
        elif w==b:z,t,h=plus(v,d,-1),a,plus(v,d,-1)
        else:continue
        r=bits+[(h,j)]
        if (z,t)==((0,0,0),0) and len(r)==10:
            origin=min(x for x,j in r)
            rings.add(tuple(sorted((plus(x,origin,-1),j) for x,j in r)))
        if (z,t) not in seen and len(r)<10:search(z,t,seen|{(z,t)},r)
search((0,0,0),0,{((0,0,0),0)},[])
assert len(rings)==6
def mesh(box):
    cells=list(product(*map(range,box)))
    n=len(cells)
    def ix(x):return cells.index(tuple(v%k for v,k in zip(x,box)))
    nbr=[[] for _ in range(4*n)]
    for i,x in enumerate(cells):
        for j,((a,b),d) in enumerate(zip(edges,steps)):
            A,B=4*i+a,4*ix(plus(x,d))+b
            nbr[A].append((B, 1<<(6*i+j)))
            nbr[B].append((A, 1<<(6*i+j)))
    def enum(S,m):
        if not S:yield m;return
        a=min(S,key=lambda a:sum(b in S for b,e in nbr[a]))
        for b,e in nbr[a]:
            if b in S: yield from enum(S-{a,b},m|e)
    words=list(enum(set(range(4*n)),0))
    masks=[sum(1<<(6*ix(plus(x,y))+j) for y,j in r) for x in cells for r in sorted(rings)]
    assert len(set(masks))==6*n and all(m.bit_count()==10 for m in masks)
    return cells,words,masks

def replay():
    cells,words,masks=mesh((2,2,2))
    V,d=len(cells),len(words)
    assert (d,len(masks))==(417,48)
    ids={w:i for i,w in enumerate(words)}
    A=np.zeros((V,d,d))
    for i,w in enumerate(words):
        for e,m in enumerate(masks):
            if w^m in ids:A[e//6,i,ids[w^m]]+=1
    G=A.sum(0)
    assert np.all(G==G.T)
    print('2x2x2 periodic cover, projected contractible rings',len(masks),'matchings',len(words))
    E,U=np.linalg.eigh(G)
    # Collapse floating-point splitting of the degenerate ground multiplet.
    E[E-E[0]<1.e-12]=E[0]
    print('minimum',E[0],'first gap above ground multiplet',min(E[E>E[0]+1.e-8])-E[0])
    B=[np.array([(w>>(6*i))&1 for w in words]) for i in range(V)]
    b=U.T @ (np.array(B)[:,:,None]*U)
    axs=U.T @ A @ U
    omega=E[:,None]-E[None,:]
    tr=np.diag_indices(d)
    calibration=[]
    for y in (.4,2.,5.):
        alpha=1.
        fo=np.exp(y*omega-alpha*omega**2)

        z=np.exp(-y*(E-E[0]))
        p=z/z.sum()
        a=np.abs(omega)*y
        w=np.maximum(p[:,None],p[None,:])*(-np.expm1(-a))/np.where(a>0,a,1.)
        same=a==0
        w[same]=np.maximum(p[:,None],p[None,:])[same]
        thermal=np.exp(-alpha*omega**2)
        Y=(b*fo)@b-b@(b*thermal)
        X=.5*(Y+Y.transpose(0,2,1))
        assert abs(np.diagonal(X,axis1=1,axis2=2)@p).max()<2.e-12
        Q=np.sum(np.maximum(omega,0.)*thermal*(-np.expm1(-a))*p[None,:]*b[0]**2)
        centered=np.concatenate((axs,X))
        centered[:,tr[0],tr[1]]-=(np.diagonal(centered,axis1=1,axis2=2)@p)[:,None]
        flat=(centered*np.sqrt(w)).reshape(2*V,-1)
        joint=flat@flat.T
        H,C,M=joint[:V,:V],joint[V:,V:],joint[V:,:V]
        assert abs(M.sum(1)-Q).max()<2e-12
        assert np.linalg.eigvalsh(joint).min()>-1e-11
        Four=np.array([[(-1)**sum(i*j for i,j in zip(x,k)) for x in cells] for k in cells])/np.sqrt(V)
        diag=lambda R:np.diag(Four@R@Four.T)
        HH,CC,MM=map(diag,(H,C,M))
        assert np.all(HH*CC>=MM**2-1e-11)
        dk=(Four@centered[:V].reshape(V,-1)).reshape(V,d,d)
        gamma=dk**2*w
        second=np.sum(gamma*omega**2,axis=(1,2))
        assert abs(second[0])<1.e-12
        assert np.max(abs(gamma.sum((1,2))-HH))<1.e-11
        comm=dk@(omega*dk)-(omega*dk)@dk
        assert np.max(abs(np.diagonal(comm,axis1=1,axis2=2)@p/y-second))<1.e-11
        cutoff=np.sqrt(2*second[1:]/HH[1:])
        below=gamma[1:]*(np.abs(omega)<=cutoff[:,None,None])
        assert np.all(below.sum((1,2))>=HH[1:]*.5)
        print(f'energy second moment at (π,0,0) {second[4]:.8g}, retained inside rms × √2 {below[3].sum()/HH[4]:.7f}')
        h=-(p@E)/V
        e=E-E[0]
        var=p@((e-p@e)**2)/V
        assert abs(HH[0]-var)<2.e-11
        print(f'y={y:5g} h={h:.10g}  h′={var:.8g} M(0)={Q:.8g} χ(π,0,0)={HH[4]:.8g} witness={MM[4]**2/CC[4]:.8g}')
        calibration.append([1.,h,y*var])
        if y==2.:
            # Check the sign and size of the isothermal curvature for a mean-zero profile.
            profile=Four[4]
            pert=np.einsum('i,ijk->jk',profile,A)
            def free(t):
                ev=np.linalg.eigvalsh(G+t*pert)
                return ev[0]-np.log(np.exp(-y*(ev-ev[0])).sum())/y
            dt=0.001
            delta=(free(dt)+free(-dt)-2*free(0.))/dt**2
            print('free-energy curvature, direct and -yχ',delta,-y*HH[4])
            assert abs(delta+y*HH[4])<2e-7
            assert abs(profile@H@Four[0])<1e-12

    fit=np.linalg.solve(np.array(calibration)[:2,:2],np.array(calibration)[:2,2])
    pred=calibration[2][:2]@fit
    print('uniform-flatness control, y=5, predicted and actual y h′',pred,calibration[2][2])
    assert abs(pred-calibration[2][2])>0.05

if __name__=='__main__':
    replay()
