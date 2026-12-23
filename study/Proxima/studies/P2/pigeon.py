"""P2. Run with Python 3, NumPy, SciPy and Matplotlib. s=ct in metres."""
import numpy as np, csv
from scipy.integrate import solve_ivp,quad
import matplotlib.pyplot as plt
def save(name,header,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(header.split());w.writerows(rows)
code=2*np.unpackbits(np.frombuffer(b'P2',dtype=np.uint8)).astype(int)-1
def pulse(t,bits=code):
    n=np.floor(t).astype(int)
    return np.where((n>=0)&(n<len(bits)),bits[n.clip(0,len(bits)-1)]*np.sin(np.pi*(t-n))**4,0)
L=160
def evolve(bits,m):
    t=np.arange(177*m+1)/m
    u=np.zeros(L*m+1); old=u.copy(); result=np.zeros_like(t)
    for j,val in enumerate(pulse(t,bits)[1:],1):
        new=np.empty_like(u);new[0]=val
        new[1:-1]=u[:-2]+u[2:]-old[1:-1]
        new[-1]=u[-2]
        old,u=u,new;result[j]=u[-1]
    return t,result
for m in [8,16,32]:
    t,a=evolve(code,m);_,b=evolve(-code,m)
    assert np.array_equal(a[t<=L],b[t<=L])
    err=max(abs(a-pulse(t-L)))
    assert np.array_equal(np.sign(a[L*m+m//2:(L+16)*m:m]),code) and err<1e-9
    print(m,err,t[np.flatnonzero(a!=b)[0]])
forced=pulse(t-L/2)
save('receiver','ct_m free_P2 free_complement imposed_P2 imposed_complement locked_for_P2 locked_for_complement',zip(t,a,b,forced,-forced,forced,forced))
rows=[]
for v in (1,1.25,1.5,2,4):
    for m0 in [16,32,64,128,256]:
        h=1/m0;u=np.arange(1,m0)*h
        f=lambda z:np.sin(np.pi*z)**4
        dt=(f(u+h)+f(u-h)-2*f(u))/h**2
        dx=(f(u+h/v)+f(u-h/v)-2*f(u))/h**2
        exact=2*np.pi**2*(np.cos(2*np.pi*u)-np.cos(4*np.pi*u))
        gain=np.dot(dt-dx,exact)/np.dot(exact,exact)
        rows.append((v,m0,gain,1-v**-2,abs(gain-(1-v**-2))))
    assert rows[-1][-1]<.001
save('forcing','speed_over_c points_per_m fitted_fraction analytic_fraction abs_error',rows)
print(rows[15:20])
# Prescribed P1 shortcut. State = axial offset and log ray separation.
def ramp(u):
    u=min(1.,max(0.,u))
    return u**3*(10+u*(-15+6*u))
def speed(s,T):return 2*(ramp(s/20)-ramp((s-20-T)/20))
def geodesic(T,x0,step=.1):
    def rhs(s,y):
        x=y[0];v=speed(s,T);u=(abs(x)-10)/4
        du=30*u*u*(1-u)**2/4 if 0<u<1 else 0
        return 1-v*ramp(u),-v*du*np.sign(x)
    sol=solve_ivp(rhs,[0,40+T],[x0,0.],max_step=step,rtol=2e-12,atol=2e-14,method='DOP853')
    assert sol.success
    x,g=sol.y[:,-1]
    return (L-T-x,g/np.log(10))
def duration(T,n):
    z,w=np.polynomial.legendre.leggauss(n)
    return 2*sum(wi*10**geodesic(T,2*zi-2,.4)[1] for zi,wi in zip(z,w))
rr=[]
for T in [0,2,5,10,15,20,25,30,35,40]:
    front,g=geodesic(T,0);fine,g2=geodesic(T,0,.04)
    assert abs(front-fine)<1e-7 and abs(g-g2)<1e-7
    assert abs(quad(lambda s:speed(s,T),0,40+T)[0]-40-2*T)<1e-6
    width=duration(T,16);coarse=duration(T,8)
    assert abs(coarse/width-1)<.0001
    if T<=10:assert abs(geodesic(T,-4)[0]-front-width)<1e-7
    rr.append((T,40+2*T,40+T,front,width,g,L-T,L-front))
    print(rr[-1],flush=True)
save('shortcut','cruise_ct_m final_center_m stop_ct_m first_ray_arrival_ct_m packet_duration_ct_m log10_front_jacobian stored_bit_arrival_ct_m first_ray_advance_m',rr)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(2,1,figsize=(7,3.4),sharex=True)
for j,(data,lab,col) in enumerate([(forced,'Prescribed at 2c','#b4512c'),(a,'Free wave','#00776a')]):
    ax[j].plot(t,data,color=col,lw=1.2);ax[j].set(xlim=(70,181),ylim=(-1.25,1.25),yticks=[-1,0,1]);ax[j].text(.48,.78,lab,transform=ax[j].transAxes,ha='center',color=col)
    ax[j].axvline(160,ls=':',color='#334456')
ax[1].set_xlabel('Receiver time × c  (m)');fig.tight_layout();fig.savefig('signal.png',dpi=200)
r=np.array(rr)
fig,ax=plt.subplots(figsize=(7,3.15))
ax.plot(r[:,0],np.log10(4/r[:,4]),'o-',color='#00776a');ax.set(xlabel='Duration of 2c cruise × c  (m)',ylabel='Compression  (powers of ten)');ax.grid(alpha=.2)
fig.tight_layout();fig.savefig('squeeze.png',dpi=200)
# Autonomous attenuation along outgoing characteristics. Phenomenological only.
decay=[]
for half in [10,20,40,80,160]:
    for m in (8,16,32):
        s=np.arange(177*m+1)/m
        v=np.zeros(L*m+1);samples=[]
        loss=2**(-1/(half*m))
        for boundary in pulse(s):
            v[1:]=loss*v[:-1]
            v[0]=boundary
            samples.append(v[-1])
        samples=np.array(samples)
        peaks=samples[L*m+m//2:(L+16)*m:m]
        assert np.max(abs(samples-pulse(s-L)*2**(-L/half)))<1e-11
        assert not np.any(samples[s<=L])
        assert np.all(np.sign(peaks)==code)
        decay.append((half,m,max(abs(samples)),sum(abs(peaks)>=.01),np.count_nonzero(samples[s>=176])))
save('fading','half_distance_m grid_per_m peak_amplitude slots_above_threshold nonzero_samples_after_packet',decay)
print(decay[2::3])
# Point memory. Instantaneous readout launches the signed train only after release.
for T,xend,send,_,_,_,arrival,_ in rr:
    t=np.arange(177*32+1)/32
    traces=np.array([pulse(t-send-(L-xend),sign*code) for sign in (1,-1)])
    assert np.all(traces[:,t<=arrival]==0)
    assert np.all(np.sign(traces[:,int(arrival)*32+16:int(arrival+16)*32:32])==[code,-code])
print('All ten post-release readout pairs passed.')
