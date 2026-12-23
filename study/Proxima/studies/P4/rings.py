import numpy as np,math
from trajectory import prof
R=12.
def moment(n):
    return (3*math.log(1.4) if n==-1 else 3*((7/6)**(n+1)-(5/6)**(n+1))/(n+1))
h0=-2*3*((7/6)*math.log(7/6)-(5/6)*math.log(5/6)-1/3)
def matrices(N):
    i=np.arange(N+1)
    own=np.diag([h0]+[moment(-m)/m for m in range(1,N+1)])
    factors=np.array([[0 if l==m==0 else 2*(-1)**l/l if m==0 else moment(m)*(-1)**l*math.comb(m+l-1,l)/m for m in i] for l in i])
    return own,factors,i[:,None]+i[None,:]
def design(t,N=8,mode='match',rx=160):
    x,p,a=prof(t)
    own,f,powers=matrices(N)
    D=(rx-x)/R
    def ext(d):
        r=f*d**(-powers);r[0,0]=-2*math.log(abs(d));return r
    L=np.block([[own,ext(-D)],[ext(D),own]])
    # constrain local harmonic coefficients and mean source weight
    M=L.copy();k=N+1
    M[0]=0;M[0,[0,k]]=.5
    M[k]=L[k]-L[0]
    if mode=='balance':
        M[k]=0;M[k,[0,k]]=[1,-1]
    rhs=np.zeros((2*k,2));rhs[0,1]=1;rhs[1,0]=2*a*R
    rhs[k,0]=p*p if mode=='match' else 0
    z=np.linalg.solve(M,rhs)
    def margin(C):
        b=(z[:,0]+C*z[:,1]).reshape(2,k)
        return np.min(b[:,0]-np.sum(abs(b[:,1:]),axis=1))
    if margin(1)-margin(0)<=0 and min(z[::k,1]-np.sum(abs(z[:,1].reshape(2,k)[:,1:]),axis=1))<=0:raise ValueError(('no bound',t))
    lo=0.;hi=1.
    while margin(hi)<0:
        hi*=2
        if hi>1e6:raise ValueError(t)
    for _ in range(40):
        mid=(hi+lo)/2
        if margin(mid)>=0:hi=mid
        else:lo=mid
    C=hi*1.05+.1*min(1,p/.5)
    if t<=0 or t>=80:C=0.
    b=z[:,0]+C*z[:,1]
    assert margin(C)>=-1e-10
    return b.reshape(2,k),(L@b).reshape(2,k)
if __name__=='__main__':
    for t in [0,5,10,20,40,60,65,70,75,80]:
        b,h=design(t);print(t,b[:,0],h[:,:2])
