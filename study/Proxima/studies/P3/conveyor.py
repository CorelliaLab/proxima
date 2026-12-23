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
    sol=solve_ivp(rhs,[0,80],[offset,dv,0.,120.,0.,0.],method='DOP853',t_eval=np.linspace(0,80,1601),max_step=step,atol=1e-12,rtol=1e-11)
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
t,y=integrate()
target,k,j=np.array([source(s) for s in t]).T
assert all(k>=abs(j))
assert max(abs(y[0]-target))<1e-7
assert abs(y[1,-1])<1e-8
assert abs(y[2,-1]-quad(lambda s:prof(s)[1]**2/2,0,80)[0])<1e-7
coarse=integrate(step=.16)[1];fine=integrate(step=.02)[1]
print('max errors coarse and baseline vs fine',np.max(abs(coarse-fine),axis=1),np.max(abs(y-fine),axis=1))
assert np.max(abs(y-fine))<1e-5
symmetric=integrate(0)[1]
write('track','u X K J x p z receiver_x receiver_p receiver_z symmetric_x',zip(t,target,k,j,*y,symmetric[0]))
rows=[]
for gain in [0,.25,.5,.75,.9,.95,.98,.99,.995,1]:
    yy=integrate(gain)[1]
    rows.append([gain,max(abs(yy[0]-target)),*diagnostics(yy)])
    print('gain',*np.round(rows[-1],6))
write('gain','fraction max_offset x p z rx rp rz final_gap relative_gamma',rows)
rows=[]
for base in [0,.01,.1,.25,.5,1,2,4]:
    yy=integrate(floor=base)[1]
    scale=quad(lambda s:source(s,1,base)[1],0,80,points=[20,60])[0]*c**4/(4*G)
    rows.append([base,scale,*diagnostics(yy)])
    print('floor',base,scale,diagnostics(yy))
write('floor','floor normalization_J x p z rx rp rz final_gap relative_gamma',rows)
print('M,peak K, peak power, minimum energy scale',M,max(k),max(k)*c**5/(4*G),8/M*c**4/(4*G))
# Independent kernel quadrature at representative interior and exterior points
for q in [-30.,-8.,0.,5.,22.]:
    K,J=3.,-2.
    def ring(a):
        return quad(lambda th:-(K+J*math.cos(th))*(q-a*math.cos(th))/(q*q+a*a-2*a*q*math.cos(th)),0,2*np.pi,epsabs=1e-12)[0]/(2*np.pi)
    assert abs(quad(ring,A,B)[0]/D-field(q,K,J)[1])<1e-10
# Laplacian at points on the positive axis using angular harmonic
for q in (5.,11.,13.,23.):
    def H(x,y):
        r=math.hypot(x,y)
        return field(r,3.,-2.*x/r)[0]
    h=.001
    lap=(H(q-h,0)+H(q+h,0)+2*H(q,h)-4*H(q,0))/h**2
    assert abs(lap-(-2/(D*q) if A<q<B else 0))<1e-6
print('checks passed')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def plot(name,lines,ylabel):
    fig,ax=plt.subplots(figsize=(7,3.15))
    ax.axvspan(20,60,color='#edf3f6')
    for yy,col,lab,ls in lines:ax.plot(t,yy,color=col,label=lab,ls=ls,lw=2)
    ax.set(xlim=(0,80),xlabel='Null coordinate u  (m)',ylabel=ylabel)
    ax.legend(frameon=False,fontsize=9);fig.tight_layout();fig.savefig(name+'.png',dpi=190);plt.close(fig)
plot('paths',[(y[3],'#b45229','Free receiver','-'),(y[0],'#00776a','Steered capsule','-'),(symmetric[0],'#223956','Symmetric control','--')],'Transverse x  (m)')
plot('feed',[(k+j,'#00776a','Forward side','-'),(k-j,'#b45229','Rear side','--')],'Source weight  K ± J')
