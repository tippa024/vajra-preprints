import numpy as np
N=13
k=np.arange(N)
L=np.diag(np.where(k%6==0,3.,2.)/5)
M=np.diag(np.full(N-1,np.sqrt(2.)/5),1)
L+=M+M.T
l,U=np.linalg.eigh(L)
c=np.cos(.25)
t=c-(1+c)/3+1j*(1-c)*np.sqrt(8)*l/3
f=np.ones(N)
g=c*f
h=c*c*f+(1-c*c)*(1+1j*np.sqrt(8)*l)/3
for n in range(3,385):
    f,g,h=g,h,t*h-t.conj()*g+f
R=((U*h)@U.T)[np.ix_([3,9],[0,6])]
H=R.conj().T@R
B=np.trace(H).real/2
z=H[0,1]
print('baseline, cos, sin',B,z.real,-z.imag)
print('phase maximum, Ps',-np.angle(z),B+abs(z),B-abs(z))
for a in np.pi*np.arange(4)/2:
    x=np.array([1.,np.exp(1j*a)])/np.sqrt(2.)
    print(a,np.linalg.norm(R@x)**2)
print(H)
