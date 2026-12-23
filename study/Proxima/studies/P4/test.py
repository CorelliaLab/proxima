from rings import *
import csv
from scipy.integrate import simpson,solve_ivp,cumulative_trapezoid
from scipy.interpolate import CubicSpline
import matplotlib.pyplot as plt
def write(name,head,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(head.split());w.writerows(rows)
def kernel(b,z,inside):
    # complex coordinate z measured in R. derivatives wrt physical x
    z=np.asarray(z,complex)
    if inside:H=h0*b[0]+z*0;g=0*z;h=0*z
    else:H=-2*b[0]*np.log(abs(z))+0j;g=-2*b[0]/z;h=2*b[0]/z**2
    for m,j in enumerate(b[1:],1):
        l=m if inside else -m;coef=j*moment(-l)/m
        H+=coef*z**l;g+=l*coef*z**(l-1)
        if l!=1:h+=l*(l-1)*coef*z**(l-2)
    return H.real,g/2/R,h/2/R**2
def local(b,x,w,site):
    a=kernel(b[site],w/R,True);d=(160-x)*(2*site-1)
    e=kernel(b[1-site],(w+d)/R,False)
    return tuple(v+r for v,r in zip(a,e))
def integrate(times,b,gain=1,offset=0,site=1):
    # interpolate emissivity; use exact programmed centre
    spline=CubicSpline(times,b,axis=0)
    def rhs(t,y):
        x,p,a=prof(t)
        c=spline(t);c[1]*=gain
        w=y[0]-(160 if site else x)
        assert abs(w)<10
        H,g,h=local(c,x,w,site)
        ref=local(c,x,0.,1)[0]
        return [y[1],g.real,(y[1]**2+H-ref)/2]
    sol=solve_ivp(rhs,[0,80],[(160 if site else 0)+offset,0,0],method='DOP853',max_step=.2,atol=1e-10,rtol=1e-10)
    assert sol.success
    return sol.y[:,-1]
def ringcheck(b,x,w,site):
    # independent angular and radial integration
    phi=np.arange(256)*2*np.pi/256
    r,q=np.polynomial.legendre.leggauss(18)
    a=(12+2*r[:,None])*np.exp(1j*phi)
    res=np.zeros(3)
    for j in [0,1]:
        v=w+(site-j)*(160-x)-a
        weight=np.cos(phi[:,None]*np.arange(len(b[j])))@b[j]
        for i,k in enumerate([-2*np.log(abs(v)/12),-1/v,1/v**2]):
            res[i]+=np.dot(q/2,(k.real*weight).mean(axis=1))
    assert max(abs(res-np.real(local(b,x,w,site))))<2e-9
def summary(t,mode,N=8):
    bs,hs=map(np.array,zip(*(design(u,N,mode) for u in t)))
    x,p,a=np.array([prof(u) for u in t]).T
    lag=simpson((p*p+hs[:,0,0]-hs[:,1,0])/2,x=t)
    delay=80+lag+np.hypot(lag,40)
    power=bs[:,:,0].sum(axis=1)
    scale=299792458.**4/(4*6.67430e-11)
    print(mode,N,'lag, readout, E*, peak K',lag,delay,simpson(power,x=t)*scale,max(power),flush=True)
    assert max(abs(hs[:,0,1]/24-a))<1e-12 and np.max(abs(hs[:,1,1:]))<1e-12
    if mode=='match':assert abs(lag)<1e-10
    return bs,hs
if __name__=='__main__':
    t=np.linspace(0,80,801)
    for mode in ['balance','equal','match']:b,h=summary(t,mode)
    tr=np.linspace(0,80,1601)
    br,hr=summary(tr,'match')
    x,p,a=np.array([prof(u) for u in tr]).T
    write('program','u X slope acceleration '+' '.join(f'{j}{i}' for j in ['C','R'] for i in range(9)),np.column_stack([tr,x,p,a,br.reshape(len(tr),-1)]))
    for i in [200,780,1360,1450]:
        for s in [0,1]:
            for w in [0.,5.,4+3j]:ringcheck(br[i],x[i],w,s)
    rows=[]
    for n in [1,2,4,6,8]:
        phi=5*np.exp(1j*np.arange(96)*np.pi/48)
        data=[]
        for u in np.linspace(0,80,161):
            bi,hi=design(u,n)
            xi,pi,ai=prof(u)
            H,g,tid=local(bi,xi,phi,1)
            external=kernel(bi[0],(phi+160-xi)/R,False)
            data.append([max(abs(g)),max(abs(tid)),max(abs(external[2])),max(abs(local(bi,xi,phi,0)[1]-ai))])
        peak=np.max(data,axis=0)
        rows.append([n,*peak,peak[2]/peak[1]])
        print('order',rows[-1],flush=True)
    write('order','order rx_gradient_half rx_tidal incident_tidal capsule_gradient_half_error peak_ratio',rows)
    results=[]
    for gain,offset in [(1.,0.),(1.,5.),(1.,-5.),(.999,0.),(1.001,0.),(.99,0.)]:
        for site in [1,0]:
            if site==0 and offset:continue
            val=integrate(tr,br,gain,offset,site)
            print('test',gain,offset,site,val,flush=True)
            results.append([gain,offset,site,*val])
    write('sensitivity','rx_gain offset site x slope z',results)
    print('coarser',integrate(t,b),integrate(t,b,site=0))
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(figsize=(7,3.25))
    for i,col,lab in [(0,'#00776a','Conveyor ring'),(1,'#b4512c','Receiver ring')]:
        ax.plot(tr,br[:,i,0],color=col,lw=2,label=lab)
    ax.set(xlim=(0,80),xlabel='Null coordinate u  (m)',ylabel='Total weight per ring');ax.legend(frameon=False);fig.tight_layout();fig.savefig('power.png',dpi=200)
    fig,ax=plt.subplots(figsize=(7,3.2));r=np.array(rows)
    ax.semilogy(r[:,0],r[:,2],'o-',color='#00776a',label='After compensation')
    ax.semilogy(r[:,0],r[:,3],'o--',color='#b4512c',label='Incident field alone')
    ax.set(xlabel='Highest angular harmonic',ylabel='Peak tidal coefficient  (1/m²)',xticks=r[:,0]);ax.legend(frameon=False);fig.tight_layout();fig.savefig('order.png',dpi=200)
