"""horizon-illumination-holographic-bulk-reconstruction-ads-cft. Recompute all model data, TeX numbers and figures in memory."""
from pathlib import Path
import os, sys, csv, io, json, math, hashlib, importlib.util
root = Path(__file__).resolve().parents[1]
os.chdir(root)
# The local interpreter lacks the scientific stack on some hosts.
if any(importlib.util.find_spec(m) is None for m in ('numpy','scipy','matplotlib')):
    py=root/'.build/env/bin/python3'
    if py.exists() and Path(sys.prefix)!=py.parents[1]:
        os.execv(py,[str(py),'-I','-B',*(['-O']*sys.flags.optimize),str(root/'scripts/verify.py'),*sys.argv[1:]])
os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                  MKL_NUM_THREADS='1', MPLCONFIGDIR=str(root/'.build/mpl'),
                  FONTCONFIG_FILE=str(root/'fonts.conf'), SOURCE_DATE_EPOCH='1798243200')
import numpy as np
from scipy import special as sp
from scipy.integrate import quad
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
from math import pi, sqrt, log
plt.rcParams.update({'font.size':9, 'axes.spines.top':False,'axes.spines.right':False,
                     'axes.labelcolor':'#19354b','axes.edgecolor':'#8495a0',
                     'text.color':'#19354b','axes.titlecolor':'#19354b',
                     'axes.titleweight':'bold','axes.titlesize':10,
                     'pdf.fonttype':42, 'lines.linewidth':1.9})
navy, teal, gold, grey = '#163555','#007c78','#c25a15','#687e91'
files, stats, index, tex = {}, [], {}, []
def check(cond, msg):
    if not cond:
        raise ArithmeticError(msg)
def same(a,b,tol=2e-12):
    np.testing.assert_allclose(a,b,rtol=tol,atol=tol)
def record(s):
    stats.append(s)
def number(key,val):
    tex.append(chr(92)+'newcommand{'+chr(92)+key+'}{'+str(val)+'}')
def sci(x,n=3):
    mant, power=('%.*e'%(n-1,x)).split('e')
    return mant+r'\!\times\!10^{'+str(int(power))+'}'
def dataset(name,desc,header,rows):
    buf=io.StringIO()
    wr=csv.writer(buf,lineterminator='\n')
    wr.writerow(header.split())
    for row in rows:
        check(len(row)==len(header.split()),name)
        wr.writerow([format(x,'.15g') if isinstance(x,(float,np.floating)) else x for x in row])
    path='extracted_datasets/'+name+'.csv'
    files[path]=buf.getvalue().encode()
    index[name+'.csv']=dict(description=desc,columns=header.split(),rows=len(rows),
                              sha256=hashlib.sha256(files[path]).hexdigest())
def figout(fig,name):
    buf=io.BytesIO()
    fig.savefig(buf,format='pdf',bbox_inches='tight',pad_inches=.06,
                metadata={'CreationDate':None,'ModDate':None,'Creator':'Avon Labs'})
    files['figures/'+name+'.pdf']=buf.getvalue()
    plt.close(fig)
def style(ax,title,x,y):
    ax.set(title=None,xlabel=x,ylabel=y)
    ax.set_title(title,loc='left',pad=8)
    ax.grid(alpha=.19)
    ax.set_axisbelow(True)
def architecture():
    f,axes=plt.subplots(1,2,figsize=(8.1,3.2),layout='constrained')
    for ax,t in zip(axes,['A   Coherent replay','B   Vacuum AdS, time slice']):
        ax.set(xlim=(-2,2),ylim=(-.6,2.75),aspect='equal')
        ax.axis('off')
        ax.set_title(t,loc='left')
    a,b=axes
    for y in np.linspace(.25,2,6):
        a.annotate('',(-.65,y),(-1.88,y),arrowprops=dict(arrowstyle='->',color=gold,lw=1.3))
    a.text(-1.28,2.35,'reference',ha='center',color=gold)
    a.add_patch(Polygon([(-.72,-.17),(-.42,.16),(-.42,2.46),(-.72,2.13)],color=navy))
    for i in range(20):
        y=.115*i
        a.plot([-.69,-.45],[y-.09,y+.16],color=('#80d5c8','white',teal)[i*i//3%3],lw=1.2)
    for y in np.linspace(.2,2.2,7):
        a.plot([-.42,1.25,1.83],[y,1.1,1.1+(1.1-y)*.58/1.67],lw=1,color=teal)
    a.scatter([1.25],[1.1],s=41,c=gold,zorder=5)
    a.text(.95,2.35,'diffracted field',ha='center',color=teal)
    a.text(-.6,-.46,'complex mask',ha='center')
    a.text(1.2,.09,'focus',ha='center')
    x=np.linspace(-1.38,1.38,401)
    y=2.15-np.sqrt(np.maximum(0,1.38**2-x*x))
    b.fill_between(x,y,2.15,color='#d5eee9')
    b.plot(x,y,color=teal)
    b.plot([-1.9,1.9],[2.15]*2,color=navy)
    b.plot([-1.38,1.38],[2.15]*2,lw=4,color=gold)
    b.text(0,2.36,'disk diameter  2R',ha='center',color=gold)
    b.annotate('',(0,.77),(0,2.15),arrowprops={'arrowstyle':'<->','color':navy})
    b.text(.1,1.46,'R',va='center')
    b.text(-.69,1.61,'wedge',ha='center',color=teal)
    b.text(0,.46,'RT hemisphere',ha='center',color=teal)
    b.annotate('',(-1.75,.18),(-1.75,2.05),arrowprops={'arrowstyle':'->','color':navy})
    b.text(-1.6,.33,'z')
    b.text(.0,-.33,'central section through the disk',ha='center')
    # Check cap area and null reach over the central section.
    same(x*x+(2.15-y)**2,1.38**2)
    for eps in [.1,.2,.4,.8]:
        area=quad(lambda r: r/(1-r*r)**1.5,0,sqrt(1-eps**2),epsrel=1e-12)[0]
        same(area,1/eps-1)
    figout(f,'fig1_holographic_architecture')
def kernels():
    def ads(s):
        return (1+s)*np.exp(-s)
    def helm(k,z):
        return np.exp(1j*z*np.sqrt(1.-k*k+0j))
    q=np.arange(501)/100
    depths=[.5,1.,2.,4.]
    rows=[]
    for z in depths:
        s=q*z
        a=ads(s)
        same(a[1:],np.sqrt(2/pi)*s[1:]**1.5*sp.kv(1.5,s[1:]))
        same(abs(helm(q[q<=1],z)),1)
        check(np.all(np.diff(a)<0),'monotonicity')
        for k in [0,.5,1.,2.]:
            # Static radial Fourier transform by independent Hankel quadrature.
            est=quad(lambda r:3*r*sp.j0(k*z*r)/(1+r*r)**2.5,0,np.inf,
                     epsabs=1e-10,limit=2000)[0]
            same(est,ads(k*z),2e-8)
        rows.extend(zip([z]*len(q),q,abs(helm(q,z)),a,np.ones_like(q)))
    same(ads(2*q)*ads(3*q)-ads(5*q),6*q*q*np.exp(-5*q))
    same(helm(q,2)*helm(q,3),helm(q,5))
    dataset('transfer','Dimensionless, k0=1. Moduli for radial wave number q.',
            'z q helmholtz ads_static fresnel',rows)
    zs=np.arange(1,161)/20
    co,ca=np.exp(zs*sqrt(15)),1/ads(4*zs)
    dataset('conditioning','Band 0 to 4 inclusive, k0=1, includes DC.',
            'z helm_min ads_min helm_kappa ads_kappa fresnel_kappa',
            list(zip(zs,1/co,1/ca,co,ca,np.ones_like(zs))))
    rng=np.random.default_rng(1175)
    u=rng.normal(size=(64,64))+1j*rng.normal(size=(64,64))
    U=np.fft.fft2(u,norm='ortho')
    freq=np.fft.fftfreq(64)*6
    Q=np.hypot(freq[:,None],freq)
    errors=[]
    for z in depths:
        for mult in [helm(Q,z),ads(z*Q),np.exp(-.5j*z*Q**2),helm(Q,z)*(Q<=1)]:
            v=np.fft.ifft2(U*mult,norm='ortho')
            power=np.sum(abs(U*mult)**2)
            errors.append(abs(np.sum(abs(v)**2)/power-1))
            if np.allclose(abs(mult),1):
                same(power,np.sum(abs(u)**2),1e-13)
            if np.any(mult==0):
                same(power,np.sum(abs(U[Q<=1])**2),1e-13)
        # Direct singular values of independent small 2D circular convolutions.
        t=np.fft.fftfreq(6)*4
        k=np.hypot(t[:,None],t).ravel()
        D=np.fft.fft(np.eye(6),norm='ortho')
        F=np.kron(D,D)
        for m in [helm(k,z),ads(k*z)]:
            sv=np.linalg.svd((F.conj().T*m)@F,compute_uv=False)
            same(sv,np.sort(abs(m))[::-1])
    check(max(errors)<2e-14,'Parseval')
    half=brentq(lambda x:ads(x)-.5,0,4)
    number('Half',f'{half:.6f}')
    number('Parseval',sci(max(errors)))
    record(f'half amplitude qz={half:.9f}, max Parseval relative error={max(errors):.3e}')
    j=79
    number('OptCond',sci(co[j]))
    number('AdsCond',sci(ca[j]))
    record(f'z=4 Q=4 kappa Helmholtz={co[j]:.8g} AdS={ca[j]:.8g}')
    f,(a,b)=plt.subplots(1,2,figsize=(8.4,3.25),layout='constrained')
    for z,ls in [(1,'-'),(4,'--')]:
        a.semilogy(q,abs(helm(q,z)),ls,color=gold,label=f'Helmholtz, z={z}')
        a.semilogy(q,ads(q*z),ls,color=teal,label=f'AdS, z={z}')
    a.axvline(1,lw=.9,color=grey,ls=':')
    a.set(ylim=(1e-9,2),xlim=(0,5))
    style(a,'A   Fourier singular values',r'$q/k_0$',r'$|H|$')
    a.legend(frameon=False,fontsize=8,loc='lower left')
    for y,c,l in [(co,gold,'Helmholtz'),(ca,teal,'AdS'),(np.ones_like(zs),navy,'Fresnel')]:
        b.semilogy(zs,y,color=c,label=l)
    b.set(xlim=(0,8),ylim=(.2,1e15))
    style(b,'B   Inverting a finite band',r'$k_0 z$',r'$\kappa_2$')
    b.legend(frameon=False,fontsize=8)
    figout(f,'fig2_kernel_uv_ir_comparison')
def code():
    V=np.zeros((3,3,3,3))
    for j in range(3):
        for r in range(3):
            V[j,r,(r+j)%3,(r+2*j)%3]=1/sqrt(3)
    flat=V.reshape(3,-1)
    same(flat@flat.T,np.eye(3))
    rows=[]
    for c in range(3):
        a,b=(c+1)%3,(c+2)%3
        X=V.transpose(0,a+1,b+1,c+1).reshape(3,9,3)
        # Permute the surviving pair into logical and syndrome registers.
        D=np.zeros((9,9))
        for u in range(3):
            for v in range(3):
                D[3*((v-u)%3)+(2*v-u)%3,3*u+v]=1
        same(D@D.T,np.eye(9))
        for j in range(3):
            for k in range(3):
                unit=np.zeros((3,3))
                unit[j,k]=1
                single=X[j].T@X[k]
                recovered=(D@X[j]@X[k].T@D.T).reshape(3,3,3,3).trace(axis1=1,axis2=3)
                same(single,np.eye(3)*(j==k)/3)
                same(recovered,unit)
                rows.append([c,a,b,j,k,np.linalg.norm(single-np.eye(3)*(j==k)/3),
                             np.linalg.norm(recovered-unit),*single.ravel(),*recovered.ravel()])
    dataset('qutrit','Channels on matrix units E_jk, real entries in row-major order. Indices start at zero.',
            'lost first second j k privacy_F_error recovery_F_error '+' '.join(
                 f'{p}{i}{j}' for p in ['single','decoded'] for i in range(3) for j in range(3)),rows)
    worst=np.max(np.array(rows)[:,5:7],axis=0)
    number('Qpriv',sci(worst[0]))
    number('Qrec',sci(worst[1]))
    record(f'channel tests={len(rows)} max privacy, recovery Frobenius residuals={worst[0]:.3e}, {worst[1]:.3e}')
    return worst
def aperture(worst):
    z=np.arange(5,161)/20
    lam=np.r_[0.,10.**np.linspace(-5,-.5,46)]
    rows,summary=[],[]
    def gram(kind,n):
        u,h=sp.roots_legendre(n)
        r=(u+1)/2
        d=z[:,None]
        if kind=='Fresnel':
            v=1-1j*d/(100*.05**2)
            B=np.exp(-r*r/(2*.05**2*v))/(sqrt(pi)*.05*v)
        else:
            B=2/(sqrt(pi)*d)*(1+(r/d)**2)**(-2.5)
        return (B.conj()*(pi*r*h))@B.T
    f,ax=plt.subplots(2,2,figsize=(8.6,4.7),layout='constrained',
                      gridspec_kw={'height_ratios':[1,1.1]})
    for ix,(kind,col) in enumerate([('Fresnel',gold),('AdS',teal)]):
        G=gram(kind,256)
        same(G,gram(kind,384),1e-11)
        F=G.diagonal().real
        exact=1-np.exp(-1/(.05**2+(z/5)**2)) if ix==0 else 1-(1+1/z**2)**(-4)
        same(F,exact)
        errors=[]
        for ridge in lam:
            score=abs(G)**2/(F[:,None]+ridge)
            j=score.argmax(axis=0)
            amp=G[j,np.arange(z.size)]/(F[j]+ridge)
            peak=abs(z[j]-z)
            # Unit Gaussians in (x,y,log z), width .12 in log z.
            overlap=np.exp(-np.log(z[j]/z)**2/(4*.12**2))
            err=np.sqrt(abs(amp-1)**2+2*amp.real*(1-overlap))
            if ridge==0:
                same(peak,0)
                same(err,0)
            if abs(ridge-.01)<1e-10:
                for i in [5,15,35,75,155]:
                    summary.append([kind,z[i],F[i],z[j[i]],err[i],peak[i]])
                ax[1,0].plot(z,peak,color=col,label=kind)
            errors.append(err)
            rows.extend(zip([kind]*len(z),z,[ridge]*len(z),F,z[j],amp.real,amp.imag,err,peak))
        a=ax[0,ix]
        img=a.pcolormesh(z,np.log10(lam[1:]),np.array(errors[1:]),cmap='magma',
                         vmin=0,vmax=1.4,shading='nearest',rasterized=True)
        a.axvline(1,color='white',ls='--',lw=1.1)
        a.axhline(-2,color='white',ls=':',lw=1)
        a.set(xlim=(.25,8),ylim=(-5,-.5),ylabel=r'$\log_{10}\eta$',xlabel=r'$z_0/R$')
        a.set_title(('A   ' if ix==0 else 'B   ')+kind+'   /   relative field error',loc='left')
    f.colorbar(img,ax=ax[0,:],shrink=.86)
    a=ax[1,0]
    style(a,'C   Peak error at fixed penalty',r'$z_0/R$',r'$|\hat z-z_0|/R$')
    a.axvline(1,color=grey,ls='--',lw=1)
    a.legend(frameon=False)
    a.set_xlim(.25,8)
    b=ax[1,1]
    b.set(xlim=(.25,8),ylim=(-.5,2.55),xlabel=r'$z_0/R$',
          yticks=[2,1,0],yticklabels=['disk wedge','one share','two shares'])
    b.set_title('D   Distinct access criteria',loc='left')
    for y,x1,x2,c in [(2,.25,1,teal),(2,1,8,'#ebd5be'),(1,.25,8,'#ebd5be'),(0,.25,8,teal)]:
        b.barh(y,x2-x1,left=x1,height=.7,color=c)
    for y,l,c in [(2,'outside for z > R',navy),(1,'private',navy),(0,'recoverable','white')]:
        b.text(4.5,y,l,color=c,ha='center',va='center')
    b.axvline(1,color=grey,ls='--',lw=1)
    check(max(worst)<1e-12,'channel failure')
    figout(f,'fig3_partial_illumination_wedge')
    dataset('aperture','Disk experiment, unit radius. Peak is on axis, error in units of R.',
            'model z0_R eta captured_L2_squared zhat_R amplitude_re amplitude_im relative_L2 peak_error_R',rows)
    number('DiskRows','\n'.join(k+' & '+' & '.join(f'{x:.4f}' for x in row)+r'\\'
                               for k,*row in summary))
    for k,d,F,p,e,pe in summary:
        record(f'{k} z/R={d:g} F={F:.6f} peak={p:g} L2={e:.6f} dz/R={pe:.6f}')
    # Separation of neighboring normalized AdS templates, depths z and 2z.
    sep=[]
    for d in 2.**np.arange(0,10):
        u,h=sp.roots_legendre(128)
        def vec(t):
            v=np.sqrt(h)*(1+(u+1)/(2*t*t))**(-2.5)
            return v/np.linalg.norm(v)
        dist=np.linalg.norm(vec(d)-vec(2*d))
        sep.append([d,dist,d*d*dist])
    same(sep[-1][-1],15/(8*sqrt(12)),2e-5)
    number('Dist',f'{sep[-1][-1]:.6f}')
    number('Deep',str(int(sep[-1][0])))
    # Differentiate the aperture-aware ridge optimum at fixed input depth.
    u,h=sp.roots_legendre(256)
    radii=(u+1)/2
    weights=pi*radii*h
    def scaled_response(t):
        b=np.sqrt(weights)*2/(sqrt(pi)*t)*(1+(radii/t)**2)**(-2.5)
        db=b*(-1+5*radii**2/(t*t+radii**2))/t
        F=b@b
        dF=2*(b@db)
        return b,db,F,dF
    bias=[]
    for d in [1.,2.,4.,8.,16.,32.]:
        b,db,F,dF=scaled_response(d)
        speed2=np.linalg.norm(db-b*dF/(2*F))**2/F
        slope=dF/(2*F**2*speed2)
        # Check using score stationarity at a small, depth-scaled penalty.
        eta=1e-5/d**6
        def stationarity(t):
            g,dg,H,dH=scaled_response(t)
            return 2*(dg@b)*(H+eta)-(g@b)*dH
        opt=brentq(stationarity,.99*d,1.01*d,xtol=1e-14)
        numeric=(opt-d)/eta
        same(numeric,slope,3e-3)
        bias.append([d,speed2,slope,slope/d**7,eta,numeric])
    same(bias[-1][3],-3/25,1e-3)
    record(f'continuous bias slope / d^7 at d={bias[-1][0]:g}: {bias[-1][3]:.9g}')
    number('BiasLimit',f'{bias[-1][3]:.5f}')
    number('BiasDepth',str(int(bias[-1][0])))
    dataset('ridge_bias','Continuous AdS stationary point. Last column is a one-sided numerical derivative.',
            'd speed_squared slope slope_over_d7 eta finite_difference',bias)
    dataset('separation','Unit disk normalized AdS signatures at d and 2d.',
            'd L2_distance d_squared_times_distance',sep)
    record(f'normalized separation d={sep[-1][0]:g} d^2*dist={sep[-1][-1]:.8f}')
def physics():
    c,G,h,k=299792458.,6.67430e-11,6.62607015e-34,1.380649e-23
    hb=h/(2*pi)
    GM,L,T,AU=1.3271244e20,3.828e26,5772.,149597870700.
    H=67.4e3/(1e6*648000*AU/pi)
    lp=sqrt(hb*G/c**3)
    tp=lp/c
    mp=sqrt(hb*c/G)
    Tp=mp*c*c/k
    sigma=pi*pi*k**4/(60*hb**3*c**2)
    photon=pi**4*k*T/(30*sp.zeta(3))
    same(photon/(k*T),quad(lambda t:t**3/np.expm1(t),0,100)[0]/
                       quad(lambda t:t**2/np.expm1(t),0,100)[0])
    const=[('c',c,'m/s'),('G',G,'m3/kg/s2'),('h',h,'J s'),('kB',k,'J/K'),
           ('GM_sun',GM,'m3/s2'),('L_sun',L,'W'),('T_sun',T,'K'),('AU',AU,'m'),
           ('H0',H,'1/s'),('lp',lp,'m'),('tp',tp,'s'),('mp',mp,'kg'),('Tp',Tp,'K'),
           ('mean_photon',photon,'J'),('CMB',2.7255,'K')]
    for tag,bath in [('Cmb',2.7255),('Sun',T)]:
        m=hb*c**3/(8*pi*G*k*bath)
        same(bath,Tp/(8*pi*m/mp))
        number('Mass'+tag,sci(m,5))
        const.append(('Meq_'+tag,m,'kg'))
        record(f'M_eq {tag}={m:.9g} kg')
    dataset('constants','Adopted constants, reference scales and thermal crossings.',
            'symbol value unit',const)
    def scalings(mu):
        r=2*GM*mu/c**2
        A=4*pi*r*r
        S=A/(4*lp**2)
        B=S/log(2)
        th=hb*c/(4*pi*r*k)
        ts=2*r/c*np.log(S)
        lh=hb*c*c/(3840*pi*r*r)
        m=mu*GM/G/mp
        same(S,4*pi*m*m)
        same(th*(8*pi*m)/Tp,1)
        same(ts,4*m*tp*np.log(S))
        same(lh/(A*sigma*th**4),1)
        return r,A,S,B,th,ts,lh
    def capture(r,d):
        f=1-r/d
        x=27/4*(r/d)**2*f
        frac=x/(2*(1+np.sqrt(1-x)))
        same(4*frac*(1-frac)/x,1)
        pin=L*f*frac
        rate=L*frac*np.sqrt(f)/photon
        same(rate*photon*np.sqrt(f),pin)
        return L/(4*pi*d*d),frac,pin,rate
    masses=[1.,10.,4.3e6,6.5e9]
    labels=[r'$M_\odot$',r'$10M_\odot$',r'Sgr A*',r'M87*']
    holes,light,texh,texl,texp=[],[],[],[],[]
    def row(name,*values):
        return name+' & '+' & '.join('$'+sci(x)+'$' for x in values)+r'\\'
    for label,mu in zip(labels,masses):
        r,A,S,B,th,ts,lh=scalings(mu)
        # x=sqrt(r_stretch/r_s-1). Invert proper distance in scaled variable.
        e=lp/(2*r)
        y=brentq(lambda y:(y*sqrt(1+(e*y)**2)+math.asinh(e*y)/e)/2-1,.5,2)
        gamma=math.hypot(1,e*y)/(e*y)
        same(gamma,2*r/lp)
        holes.append([{1.:'solar',10.:'ten_solar'}.get(mu,label),mu,mu*GM/G,r,A,S,B,th,ts,lh,gamma,
                      r/lp,A/lp**2,th/Tp,ts/tp,mu*GM/G/mp,lh*G/c**5])
        texh.append(row(label,r,A,S,B,th,ts))
        texp.append(row(label,r/lp,A/lp**2,th/Tp,ts/tp,gamma))
        record(f'M/Msun={mu:g} r={r:.7g} m B={B:.7g} T={th:.7g} K t*={ts:.7g} s gamma={gamma:.7g}')
        for tag,d in [('au',AU),('near',10*r)]:
            if d<=1.5*r:
                light.append([mu,tag,d,'invalid']+['']*7)
                texl.append(label+r' & AU & \multicolumn{5}{c}{inside horizon, excluded}\\')
                check(d<r and mu==masses[-1],'unexpected exclusion')
                continue
            flux,frac,pin,rate=capture(r,d)
            light.append([mu,tag,d,'ray_model',flux,frac,pin,rate,lh,pin/lh,pin*ts/(mu*GM/G*c*c)])
            texl.append(row(label+(' & AU' if tag=='au' else r' & $10r_s$'),flux,rate,pin,lh,pin/lh))
            record(f'  {tag}: N={rate:.7g}/s Pin/LH={pin/lh:.7g}')
    r=c/H
    A=4*pi*r*r
    S=A/(4*lp**2)
    th=hb*H/(2*pi*k)
    holes.append(['Hubble_dS','','',r,A,S,S/log(2),th,'','','',r/lp,A/lp**2,th/Tp,'','',''])
    texh.append(row(r'$R_H$',r,A,S,S/log(2),th)[:-2]+r' & ---\\')
    texp.append(row(r'$R_H$',r/lp,A/lp**2,th/Tp)[:-2]+r' & --- & ---\\')
    number('HorizonRows','\n'.join(texh))
    number('PlanckRows','\n'.join(texp))
    number('LightRows','\n'.join(texl))
    number('MaxLoad',sci(max(x[-1] for x in light if x[3]=='ray_model')))
    number('NearP',sci(light[1][6],4))
    number('MeanE',sci(photon,4))
    number('SolarMass',sci(GM/G,6))
    dataset('horizons','Schwarzschild models and pure de Sitter benchmark at H0. Blank means inapplicable.',
            'name mass_solar mass_kg radius_m area_m2 nats bits temp_K scramble_s luminosity_W gamma radius_lp area_lp2 temp_Tp scramble_tp mass_mp luminosity_Pp',holes)
    dataset('illumination','Static emitter. Euclidean flux proxy. Count per asymptotic second. Blank when excluded.',
            'mass_solar case distance_m status proxy_W_m2 fraction Pin_W photons_s LH_W ratio load_per_scramble',light)
    grid=np.unique(np.r_[np.geomspace(1,masses[-1],301),masses])
    rs,_,_,bits,_,ts,lh=scalings(grid)
    near=capture(rs,10*rs)[2]/lh
    ok=1.5*rs<AU
    far=capture(rs[ok],AU)[2]/lh[ok]
    dataset('mass_sweep','Curves for Figure 4. AU branch stops outside photon sphere.',
            'mass_solar bits scramble_s near_ratio au_ratio',
            [[m,b,t,n,far[i] if ok[i] else ''] for i,(m,b,t,n) in enumerate(zip(grid,bits,ts,near))])
    f,axes=plt.subplots(1,3,figsize=(8.65,2.95),layout='constrained')
    for ax,Y,title,unit,col in zip(axes,[bits,ts,near],
             ['A   Area entropy','B   Scrambling','C   Power ratio'],
             ['bits','seconds',r'$P_{\rm in}/L_H$'],[teal,navy,gold]):
        ax.loglog(grid,Y,color=col,label=r'$10r_s$')
        mask=np.isin(grid,masses)
        ax.scatter(grid[mask],Y[mask],s=20,color=col,zorder=3)
        ax.set_xticks([1,1e3,1e6,1e9])
        style(ax,title,r'$M/M_\odot$',unit)
    axes[2].loglog(grid[ok],far,'--',color=teal,label='1 AU')
    axes[2].legend(frameon=False,fontsize=8,loc='lower right')
    figout(f,'fig4_bh_horizon_scales')
def main():
    write=sys.argv[1:]==['--write']
    check(write or len(sys.argv)==1,'use --write to regenerate')
    architecture()
    kernels()
    aperture(code())
    physics()
    files['generated.tex']=('\n'.join(tex)+'\n').encode()
    files['extracted_datasets/DATASET_INDEX.json']=(json.dumps({
        'project':'horizon-illumination-holographic-bulk-reconstruction-ads-cft','generator':'scripts/verify.py','seed':1175,
        'format':'UTF-8 CSV with header, 15 significant digits, LF, missing = empty',
        'data':index},indent=2,sort_keys=True)+'\n').encode()
    for name,data in sorted(files.items()):
        path=Path(name)
        if write:
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(data)
        check(path.read_bytes()==data,'byte mismatch: '+name)
        record(hashlib.sha256(data).hexdigest()+'  '+name)
    record(f'PASS {len(files)} artifacts, byte-exact')
    result=('\n'.join(stats)+'\n').encode()
    if write:
        Path('expected.txt').write_bytes(result)
    check(result==Path('expected.txt').read_bytes(),'expected.txt mismatch')
    sys.stdout.buffer.write(result)
if __name__=='__main__':
    main()
