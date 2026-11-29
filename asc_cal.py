
import numpy as np
import astropy.units as u
from astropy import wcs,coordinates
from astropy.time import Time
from astropy.io import fits,ascii
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder
from scipy.optimize import curve_fit


def GetInitialbu(x,y,x0,y0,F,R,E,a0):
    b1 = np.arctan2((y0-y),(x-x0))
    b = a0-E+b1 # eq 7
    u = F*np.arcsin(np.sqrt((y-y0)**2+(x-x0)**2)/R) # eq 7
    return b,u
def FitInitial(X,E,e):
    x,y,x0,y0,a,z,F,R,a0 = X
    b,u = GetInitialbu(x,y,x0,y0,F,R,E,a0)
    return np.cos(u)*np.cos(e)-np.sin(u)*np.cos(b)*np.sin(e)
def FitInitialParam(x,y,x0,y0,a,z,F,R,a0):
    n = len(x)
    X = [x,y,[x0]*n,[y0]*n,a,z,[F]*n,[R]*n,[a0]*n]
    E,e = curve_fit(FitInitial,X,np.cos(z),bounds=(0,[2*np.pi,np.pi]))[0] # Fitting eq 10.b
    return E,e
def FitK(x,y,x0,y0,a,z,E,e,a0):
    SinU = lambda a,z,b,E: np.sin(a-E)*np.sin(z)/np.sin(b)
    r = R(x,y,x0,y0)
    b = B(x,y,x0,y0,E,a0)
    K = curve_fit(U,r,np.asin(SinU(a,z,b,E)))[0] # Fitting eq 10.d
    return K

def R(x,y,x0,y0):
    return np.sqrt((x-x0)**2+(y-y0)**2)
def B(x,y,x0,y0,E,a0):
    return (a0-E+np.atan2(y0-y,x-x0))%(2*np.pi)
def U(r,k1,k2,k3,k4):
    return k1*r+k2*r**3+k3*r**5+k4*r**7

def SmoothParam(x,y,x0,y0,a,z,E,e,a0,K):
    posParam = [x,y,x0,y0]
    r = R(*posParam)
    u = U(r,*K)
    null = [0]*len(x)

    # Fit eq 10.c
    SinbFit = lambda null,a0 : np.sin(a0-E+np.atan2(y0-y,x-x0))
    a0,pcov = curve_fit(SinbFit,null,np.sin(z)*np.sin(a-E)/np.sin(u),p0=a0)
    a0=a0[0]

    #fit eq 4.a
    SinzFit = lambda null,E : np.sin(B(*posParam,E,a0))*np.sin(U(r,*K))/np.sin(a-E)
    E,pcov = curve_fit(SinzFit,null,np.sin(z),bounds=(0,np.pi*2),p0=E)
    E=E[0]

    # Fit eq 10.b
    b,u = B(x,y,x0,y0,E,a0),U(r,*K)
    CoszFit = lambda null,e : np.cos(u)*np.cos(e)-np.sin(u)*np.cos(b)*np.sin(e)
    e,pcov = curve_fit(CoszFit,null,np.cos(z),bounds=(0,np.pi),p0=e)
    e=e[0]

    # Fit eq 10.d
    b = B(x,y,x0,y0,E,a0)
    SinU = lambda a,z,b,E: np.sin(a-E)*np.sin(z)/np.sin(b)
    SinUFit = lambda r,k1,k2,k3,k4 : np.sin(U(r,k1,k2,k3,k4))
    popt,pcov = curve_fit(SinUFit,r,SinU(a,z,b,E),p0=K)
    k1,k2,k3,k4 = popt
    K = popt
    return E,e,a0,K

def bu2az(b,u,E,e):
    az = E+np.atan2(np.sin(b)*np.sin(u),
                   np.cos(b)*np.sin(u)*np.cos(e)+np.cos(u)*np.sin(e))
    ze = np.acos(np.cos(u)*np.cos(e)-np.sin(u)*np.cos(b)*np.sin(e))
    return az,ze
def xy2radec(x,y,x0,y0,E,e,a0,k1,k2,k3,k4,loc,time,skycoord=True):
    b = B(x,y,x0,y0,E,a0)
    u = U(R(x,y,x0,y0),k1,k2,k3,k4)
    a,z = bu2az(b,u,E,e)
    sk = SkyCoord(a,np.pi/2-z,unit='rad',frame='altaz',location=loc,obstime=time)
    skicrs = sk.icrs
    if skycoord:
        return skicrs
    return skicrs.ra.rad,skicrs.dec.rad
def xy2az(x,y,x0,y0,E,e,a0,k1,k2,k3,k4,skycoord=True):
    b = B(x,y,x0,y0,E,a0)
    u = U(R(x,y,x0,y0),k1,k2,k3,k4)
    
    a,z = bu2az(b,u,E,e)
    if skycoord:
        return SkyCoord(a,np.pi/2-z,unit='rad',frame='altaz')
    return a%(2*np.pi),z%(2*np.pi)

def CheckResult(x,y,x0,y0,a,z,E,e,a0,k1,k2,k3,k4):
    az,ze = xy2az(x,y,x0,y0,E,e,a0,k1,k2,k3,k4,False)
    return np.degrees(a-az)%360,np.degrees(z-ze)%360

def Cos(x,a,b,c):
    return a*np.cos(x*c+b)
def FindOpticalCenter(x,y,x0,y0,a,z,E,e,a0,K,dist,n,outparam=False,debug=False):
    xRange = np.linspace(x0-dist,x0+dist,n)
    yRange = np.linspace(y0-dist,y0+dist,n)
    aMin = 2*np.pi
    E0,e0,a00,K0 = E,e,a0,K
    # Test all nearby optical center for posibly the better one
    for xpos in xRange:
        for ypos in yRange:
            E,e,a0,K = E0,e0,a00,K0
            for i in range(10): # Smooth the parameter before fit new optical center
                try:
                    E,e,a0,K = SmoothParam(x,y,xpos,ypos,a,z,E,e,a0,K)
                except:
                    break
            aCalc,zCalc = xy2az(x,y,xpos,ypos,E,e,a0,*K,False)
            try:
                popt,pcov = curve_fit(Cos,aCalc,a-aCalc,bounds=(0,[2*np.pi,2*np.pi,1.5])) # not the best fitting method
            except:
                break
            if np.linalg.det(pcov)>0.01:
                break
            A = np.abs(popt[0])
            if A<aMin and debug:
                aMin = A
                xMid,yMid = [xpos,ypos]
                Ebest,ebest,a0best,Kbest = E,e,a0,K
                print(aMin,xpos,ypos)
                # This method only try to find either theshold reached or the lowest value of a (need better method)
    if outparam:
        return xMid,yMid,Ebest,ebest,a0best,Kbest
    return xMid,yMid