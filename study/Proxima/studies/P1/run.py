"""Python 3. Run from the extracted directory. SI except s=ct in metres."""
import numpy as np, csv
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
import matplotlib.pyplot as plt
c,G=299792458.,6.67430e-11
def S(u):
    u=np.clip(u,0,1)
    return u**3*(10+u*(-15+6*u))
def grad(u):
    return 30*u**2*(1-u)**2 if 0<u<1 else 0.
def energy(b,R,D):
    I=quad(lambda u:(R+D*u)**2*grad(u)**2/D,0,1)[0]
    assert np.isclose(I,10/7*((R+D/2)**2+D**2/44)/D,rtol=1e-12)
    return -c**4*b*b*I/(12*G)
def root(b,R,D):
    if b<1:return np.nan
    return R+D*brentq(lambda u:S(u)-1/b,0,1)
def trace(b,brake=False,direction=1,R=10,D=4,h=.1):
    # Integrate unimpeded, even after first crossing.
    def rhs(s,x):
        v=b*(1-S((s-40)/20)) if brake else b
        return [direction-v*S((abs(x[0])-R)/D)]
    def edge(s,x):return direction*x[0]-R-D
    sol=solve_ivp(rhs,[0,80],[0.],rtol=1e-11,atol=1e-13,max_step=h,events=edge,dense_output=True)
    assert sol.success
    return sol.sol, next(iter(sol.t_events[0]),np.nan)
if __name__=='__main__':
    with open('sweep.csv','w') as f:
        w=csv.writer(f);w.writerow(['beta','inner_m','wall_m','signed_J','forward_fixed_point_m','forward_exit_ct_m','rear_exit_ct_m'])
        for b in [0,.02,.1,.5,.9,.99,1,1.1,1.5,2,4]:
            for D in [1,4,10,20]:
                fwd=quad(lambda u:D/(1-b*S(u)),0,1)[0]+10 if b<1 else np.nan
                rear=quad(lambda u:D/(1+b*S(u)),0,1)[0]+10
                w.writerow([b,10,D,energy(b,10,D),root(b,10,D),fwd,rear])
    t=np.linspace(0,80,801)
    cases=[(0,False,1),(.5,False,1),(1,False,1),(2,False,1),(2,True,1),(2,False,-1)]
    ys=[]
    for b,stop,d in cases:
        sol,exit_s=trace(b,stop,d)
        fine,ex=trace(b,stop,d,h=.025)
        y=sol(t)[0];ys.append(y)
        err=max(abs(y-fine(t)[0]))
        print(b,stop,d,exit_s,ex,y[-1],err)
        assert err<1e-7
        if not stop and (d<0 or b<1):
            assert abs(ex-10-quad(lambda u:4/(1-d*b*S(u)),0,1)[0])<1e-7
    assert abs(ys[3][-1]-12)<1e-9 and abs(root(2,10,4)-12)<1e-12
    np.savetxt('signals.csv',np.column_stack([t,*ys]),delimiter=',',header='ct_m,b0,b05,b1,b2,b2_stop,b2_rear',comments='')
    print('E, kg, peak J/m3',energy(2,10,4),energy(2,10,4)/c**2,-c**4*4/(32*np.pi*G)*(1.875/4)**2)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(figsize=(7,3.2))
    ax.axhspan(10,14,color='#e2ebef'); ax.axvspan(40,60,color='#faecdd',alpha=.65)
    for j,label,col in [(0,'Flat','#99acba'),(1,'0.5 c','#087e82'),(2,'1 c','#735898'),(4,'2 c, braking','#da6024'),(3,'2 c, steady','#102948')]:
        ax.plot(t,ys[j],label=label,color=col,lw=2,ls='--' if j==4 else '-')
    ax.set(xlim=(0,80),ylim=(0,18),xlabel='Elapsed time × c  (m)',ylabel='Forward distance from centre  (m)',yticks=[0,5,10,12,14,18])
    ax.legend(ncol=3,loc='lower right',frameon=False);fig.tight_layout();fig.savefig('rays.png',dpi=200)
    fig,ax=plt.subplots(figsize=(7,3.3))
    X,Y=np.meshgrid(np.linspace(-16,16,701),np.linspace(-16,16,701));r=np.hypot(X,Y);u=np.clip((r-10)/4,0,1)
    val=(16*u**2*(1-u)**2*Y/np.maximum(r,.01))**2
    im=ax.imshow(val,extent=(-16,16,-16,16),origin='lower',cmap='magma',vmin=0,vmax=1)
    ax.text(0,0,'cabin  →',ha='center',color='white');ax.set(xlabel='Axial position (m)',ylabel='Transverse position (m)')
    fig.colorbar(im,ax=ax,label='Magnitude / peak');fig.tight_layout();fig.savefig('density.png',dpi=200)
