def prof(t):
    # X, dX/dt and d^2X/dt^2 for reference track. t is scaled u.
    if t>40:
        x,p,a=prof(80-t)
        return 120-x,p,-a
    if t>=20:return 2*t-20,2.,0.
    w=max(0.,t/20)
    return 40*w**4*(2.5-3*w+w*w),2*w**3*(10-15*w+6*w*w),3*w*w*(1-w)**2
