from test import *
import single
def arrival(d,h,P):
    a=h-P*d
    return 80+math.hypot(a,d)-a
s,y=single.integrate()
x,p,z,X,P,Z=y[:,-1]
print('single at 160',y[:,-1],arrival(X-x,Z-z,P))
b=np.loadtxt('program.csv',delimiter=',',skiprows=1)
t=b[:,0];program=b[:,4:].reshape(len(b),2,9)
# The null leg uses the SAME transverse equation but z_null = z_massive - u/2.
print('null centre + relay',80-40+math.hypot(40,40))
print('positive margins',np.min(program[1:-1,:,0]-np.sum(abs(program[1:-1,:,1:]),axis=2)))
print('far',max(program[:,:,0].sum(axis=1))/200)
# Test elsewhere in a disk at peak receiver interaction and show exterior curvature
def tidal(u,X,Y):
    xp=prof(u)[0];coeff=design(u)[0]
    result=np.zeros_like(X,complex);hide=np.zeros_like(X,bool)
    for j,origin in enumerate([xp,160]):
        z=(X-origin+1j*Y)/12
        inside=abs(z)<10/12;outside=abs(z)>14/12
        hide |= ~(inside|outside)
        for sel,interior in [(inside,True),(outside,False)]:
            result[sel]+=kernel(coeff[j],z[sel],interior)[2]
    return np.where(hide,np.nan,abs(result))
X,Y=np.meshgrid(np.linspace(80,200,721),np.linspace(-34,34,409))
fig,ax=plt.subplots(figsize=(7,3.55))
im=ax.imshow(np.log10(np.maximum(tidal(70,X,Y),1e-13)),extent=[80,200,-34,34],vmin=-12,vmax=0,origin='lower',cmap='magma')
ax.set(xlabel='Transverse x (m)',ylabel='Transverse y (m)');ax.set_facecolor('#c2d5da')
fig.colorbar(im,ax=ax,label='log₁₀ tidal coefficient (1/m²)');fig.tight_layout();fig.savefig('map.png',dpi=190)
print('tidal 200',tidal(70,np.array([200.]),np.zeros(1)))
for radius in [1.,2.,5.,8.]:
    arr=[]
    for u,x0,bc in zip(t,b[:,1],program):
        phi=radius*np.exp(1j*np.arange(96)*np.pi/48)
        arr.append([max(abs(local(bc,x0,phi,1)[2])),max(abs(kernel(bc[0],(phi+160-x0)/R,False)[2]))])
    m,n=np.max(arr,axis=0)
    print('radius,peak tide,incident,ratio,rate',radius,m,n,n/m,299792458.**2*m)
