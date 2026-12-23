"""P8 unoptimized baseline. SI. Integrate a passive point in the moving ring frame.
Python 3, NumPy and SciPy. Writes baseline.csv and summary.csv to current folder.
"""
import numpy as np
from scipy.integrate import solve_ivp
import csv
G=6.67430e-11
d=.12*np.sqrt(1.5)
th=np.arange(2048)*np.pi/1024
r=.285-.165*np.cos(th)
a=-G/r**3
b=G*(2*d*d-r*r)/(d*d+r*r)**2.5
m=50*b.mean()/(b.mean()-a.mean())
w=np.sqrt(8*abs(((m*a+(50-m)*np.roll(b,1024))*np.cos(th)).mean()))
D=.6
def track(t,mode):
    if mode=='P7':return .5e-10*t*t,1e-10*t,1e-10
    T=60*3600
    u=min(t/T,1.)
    return D*u**3*(10-15*u+6*u*u),D*30*u*u*(1-u)**2/T,D*60*u*(1-u)*(1-2*u)/T**2
def trial(mode,n,step):
    cs=np.cos(np.arange(n)*2*np.pi/n)
    def rhs(t,z):
        x,y,v,u=z
        amp=.165*np.cos(w*t)
        ax,ay=-track(t,mode)[2],0.
        for h,R,M in [(0,.285-amp,m),(-d,.285+amp,(50-m)/2),(d,.285+amp,(50-m)/2)]:
            gm=G*M*((h-x)**2+y*y+R*R-2*R*y*cs)**-1.5
            ax+=gm.mean()*(h-x)
            ay+=np.mean(gm*(R*cs-y))
        return v,u,ax,ay
    def spill(t,y):return .05-np.hypot(*y[:2])
    spill.terminal=True
    end=(24 if mode=='P7' else 84)*3600
    sol=solve_ivp(rhs,[0,end],[0,.002*np.sqrt(2),0,0],method='DOP853',rtol=1e-10,atol=1e-14,max_step=step,events=spill,dense_output=True)
    assert sol.success and sol.status==0
    t=np.arange(0,end+1,60)
    x,y,v,u=sol.sol(t)
    X,V,A=np.array([track(s,mode) for s in t]).T
    data=np.column_stack((t,X,V,A,x+X,y,v+V,u,np.hypot(x,y),np.hypot(v,u)))
    if mode=='P7':assert abs(data[-1,4]-.36982654)<1e-7
    return data
if __name__=='__main__':
    print('central mass, drive angular frequency',m,w)
    with open('summary.csv','w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow('mode hours carriage_m particle_x_m offset_mm particle_speed_um_s max_offset_so_far_mm'.split())
        for mode in ['P7','P8']:
            c=trial(mode,32,240);z=trial(mode,64,120)
            print(mode,'max difference m',np.max(abs(c[:,4:6]-z[:,4:6])))
            if mode=='P8':np.savetxt('baseline.csv',z[::5],delimiter=',',header='t_s,X_m,V_m_s,A_m_s2,x_lab_m,y_lab_m,vx_lab_m_s,vy_lab_m_s,offset_m,relative_speed_m_s',comments='')
            for h in ([24] if mode=='P7' else [60,84]):
                q=z[h*60]
                wr.writerow([mode,h,q[1],q[4],q[8]*1000,np.hypot(*q[6:8])*1e6,z[:h*60+1,8].max()*1000])
