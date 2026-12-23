"""Parallel null dust. Lengths in metres. u=ct-z; p=dx/du. No rigidity or material support."""
import numpy as np, csv, math
from scipy.integrate import solve_ivp,quad
import matplotlib.pyplot as plt
A,B=10.,14.
D=B-A
M=math.log(B/A)/D
c,G=299792458.,6.67430e-11
def prof(t):
    # X, dX/dt and d^2X/dt^2 for reference track. t is scaled u.
    if t>40:
        x,p,a=prof(80-t)
        return 120-x,p,-a
    if t>=20:return 2*t-20,2.,0.
    w=max(0.,t/20)
    return 40*w**4*(2.5-3*w+w*w),2*w**3*(10-15*w+6*w*w),3*w*w*(1-w)**2
def field(q,K,J):
    # H centre gauge = 0. K monopole, J signed first harmonic.
    r=abs(q);sg=1 if q>=0 else -1
    if r<=A:return J*M*q,J*M/2
    m=min(B,r)
    inside=(m*m-A*A)/2/D
    outside=math.log(B/m)/D
    mono=((m-A)*(1+math.log(r))-m*math.log(m)+A*math.log(A))/D
    H=-2*K*mono+J*sg*(inside/r+r*outside)
    force=-K*sg*(m-A)/(D*r)+J*(outside-inside/r**2)/2
    return H,force
def source(t,gain=1.,floor=.1):
    x,v,a=prof(t)
    J=2*a/M
    K=abs(J)+floor*min(1.,v/.5)
    return x,K,gain*J
def integrate(gain=1.,floor=.1,step=.08,offset=0.,dv=0.):
    def rhs(t,y):
        x,K,J=source(t,gain,floor)
        out=[]
        for i in (0,3):
            p=y[i+1]
            H,F=field(y[i]-x,K,J)
            out.extend([p,F,(p*p+H)/2])
        return out
    sol=solve_ivp(rhs,[0,80],[offset,dv,0.,160.,0.,0.],method='DOP853',t_eval=np.linspace(0,80,1601),max_step=step,atol=1e-12,rtol=1e-11)
    assert sol.success
    return sol.t,sol.y
def write(name,head,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(head.split());w.writerows(rows)
def diagnostics(y):
    x,p,z,X,P,Z=y[:,-1]
    # Simultaneous distance in outgoing flat coordinates at later of the two u=80 events.
    dt=Z-z
    def vel(p):return np.array([p,p*p/2])/(1+p*p/2)
    delta=np.array([X-x,dt])+max(-dt,0)*vel(P)-max(dt,0)*vel(p)
    return [x,p,z,X,P,Z,np.linalg.norm(delta),1+(p-P)**2/2]
