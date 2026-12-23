"""Run with Python 3, NumPy 2 and SciPy in the extracted Proxima-P5-P6 folder.
Uses Gemini's field functions and station optimizer. Reintegrates path, clock and particle.
No proof of superluminality. Clock comparisons are relative to vacuum at fixed coordinates.
"""
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
for sub in ['p5','p6']:sys.path.insert(0,str(Path.cwd()/sub))
import p5_finite_pulse_gr as gr
import p6b_moving_tide_railway as rail
f=.44630531160111714
k=12.e-6
print('metres, panels per leg, quadrature order, path/k, pinned clock contribution/k, sum/k')
for d in [1000,2000,5000]:
    a=gr.ConservedRingArray(k*f,k*(1-f),Z_e=d,Z_a=d)
    for n,m in [(400,24),(1600,48),(3200,64)]:
        gr.GL_X,gr.GL_W=np.polynomial.legendre.leggauss(m)
        s=(np.arange(2*n)+.5)*160/n  # avoid sampling point beam axis
        z=np.zeros_like(s)
        h=a.metric(s,160-abs(s-160),z,z)
        path=160*np.mean(h[0]+h[2])/k
        clock=-160*np.mean(a.metric(s,z,z,z)[0])/k
        print(d,n,m,path,clock,path+clock)
stations=np.linspace(-.1,1.1,25)
masses=np.array([rail.optimize_phased_array_station(stations,x,.02,T_bar_target=1e-7)['masses'] for x in np.linspace(.2,.8,25)])
print('Maximum total positive change in mass per schedule step (kg)',np.max(np.maximum(0,np.diff(masses,axis=0)).sum(axis=1)))
def rhs(t,y):
    u=t*2.4
    j=min(int(u),23)
    m=masses[j]+(u-j)*(masses[j+1]-masses[j])
    dx=stations-y[0]
    return y[1],rail.G*m@(dx/(dx**2+.12**2)**1.5)
for v in [0,.06]:
    for step in [.02,.005]:
        sol=solve_ivp(rhs,[0,10],[.2,v],rtol=1e-12,atol=1e-15,max_step=step)
        assert sol.success
        x,w=sol.y[:,-1]
        print('initial m/s, step, final x (m), excess over coast (nm)',v,step,x,(x-.2-10*v)*1e9)
