import numpy as np
from scipy.integrate import odeint
from scipy import interpolate
from scipy.special import hyp2f1
from scipy.integrate import quad
from scipy.interpolate import splrep, splev, UnivariateSpline
#from scipy.differentiate import derivative
from scipy.misc import derivative
from scipy.optimize import fsolve

c_kms = 2997.98

class LCDM(object):
    def __init__(self, obh2=0.02236, om=0.315, h=0.6736, sigma8=0.812, onuh2=0.06/93.14):
        self.obh2 = float(obh2)
        self.om = float(om)
        self.h = float(h)
        self.onuh2 = float(onuh2)
        self.sigma8 = float(sigma8)

    def omh2(self):
        return self.om * self.h**2

    def och2(self):
        return self.omh2() - self.obh2

    def Ob0(self):
        return self.obh2 / self.h**2

    def Ocdm0(self):
        return self.och2() / self.h**2

    def Om0(self):
        return self.omh2() / self.h**2

    def Og0(self):
        Tcmb = 2.7255
        zeq = 2.5 * 10**(4) * self.Om0() * self.h**2 * (Tcmb/2.7)**(-4)
        return self.Om0() / (1+zeq)

    def ogh2(self):
        return self.Og0() * self.h**2
            
    def Og_z(self, z):
        return self.Og0() * (1+z)**4

    def fnu_FD(self, y):
        C = 0.3173
        p = 1.83
        return (1. + (C*y)**p)**(1./p)
    
    def Onu_z(self, z):
        Neff = 3.044
        Tnu = 1.945
        mnu = 0.06
        y = mnu / ((1+z) * Tnu)
        return 0.2271 * self.Og_z(z) * Neff * (1./3) * (2. + self.fnu_FD(y))

    def Or_z(self, z):
        return self.Og_z(z) + self.Onu_z(z)

    def Or0(self):
        return self.Or_z(0.)
    
    def hubble_normalized_z(self, z):
        return np.sqrt(self.Om0()*(1.+z)**3. + self.Or_z(z) + (1.-self.Om0()-self.Or0()))

    def inverse_hubble_normalized_z(self, z):
        return 1./self.hubble_normalized_z(z)

    def hubble_normalized_a(self, a):
        return self.hubble_normalized_z(1./a-1)

    def hubble_prime_normalized_a(self, a):
        return derivative(self.hubble_normalized_a, a, dx=1e-6)

    def comoving_distance_z(self, z1):
        return quad(self.inverse_hubble_normalized_z, 0, z1)[0]

    def angular_diameter_distance_z(self, z):
        return self.comoving_distance_z(z) / (1. + z)

    def luminosity_distance_z(self, z):
        return self.comoving_distance_z(z) * (1. + z)

    def D_H(self):
        return c_kms / self.h

    def D_L_z(self, z):
        return self.luminosity_distance_z(z) * self.D_H()

    def rdrag(self):
        t1 = (self.obh2/0.02236)**(-0.13) 
        t2 = (self.omh2()/0.1432)**(-0.23)
        t3 = (3.044 / 3.04)**(-0.1)
        return 147.05 * t1 * t2 * t3 
            
    def hrd(self):
        return self.h * self.rdrag()
        
    def dmrd(self, z):
        return self.comoving_distance_z(z) / self.hrd() * c_kms

    def dhrd(self, z):
        return self.inverse_hubble_normalized_z(z) / self.hrd() * c_kms

    def dvrd(self, z):
        return (z * self.comoving_distance_z(z)**2. / self.hubble_normalized_z(z))**(1./3.) * c_kms / self.hrd()

    def dArd(self, z):
        return self.angular_diameter_distance_z(z) / self.hrd() * c_kms
        
    def theta_star(self):
        z_star = 1090.
        r_star = self.rdrag() / 1.018
        DM_star = self.angular_diameter_distance_z(z_star) * (1+z_star) * self.D_H()
        return r_star/DM_star
        
    def Omega_m_a(self, a):
        return self.Om0()*a**(-3)/self.hubble_normalized_a(a)**2.

    def Omega_m_z(self, z):
        return self.Omega_m_a(1./(1.+z))
    
    def acoustic_length(self):
        z_star = 1090.
        r_star = self.rdrag() / 1.018
        DM_star = self.angular_diameter_distance_z(z_star) * (1+z_star) * self.D_H()
        return np.pi * DM_star/ r_star

    def cmb_shift(self):
        z_star = 1090.
        DM_star = self.angular_diameter_distance_z(z_star) * (1+z_star) * self.D_H()
        return np.sqrt(self.obh2 + self.och2() + self.onuh2) * DM_star / c_kms


    a11 = np.linspace(1./101, 1, 1000)

    def deriv(self, y, a):
        return [
            y[1], 
            -(3./a + self.hubble_prime_normalized_a(a) / self.hubble_normalized_a(a)) * y[1] 
            + 1.5 * self.Omega_m_a(a) * y[0] / (a**2.)
        ]
        
    def sol1(self):
        yinit = (1./101, 1.)
        return odeint(self.deriv, yinit, self.a11)

    def D_p(self, a):
        yn11 = self.sol1()[:, 0]
        ynn11 = UnivariateSpline(self.a11, yn11, k=3, s=0)
        return ynn11(a)

    def D_p_z(self, z):
        return self.D_p(1 / (1 + z))
    
    def D_p_prime(self, a):
        yn12 = self.sol1()[:, 1]
        ynn12 = UnivariateSpline(self.a11, yn12, k=3, s=0)
        return ynn12(a)

    def D_p_z_prime(self, z):
        return self.D_p_prime(1 / (1 + z))

    def D_plus_a(self, a):
        return self.D_p(a) / self.D_p(1.0)

    def D_plus_z(self, z):
        return self.D_plus_a(1. / (1. + z))

    def growth_rate_a(self, a):
        d = self.sol1()
        d1 = d[:, 0]
        dp = d[:, 1]
        gr1 = UnivariateSpline(self.a11, self.a11 * dp / d1, k=3, s=0)
        return gr1(a)

    def growth_rate_z(self, z):
        return self.growth_rate_a(1. / (1. + z))

    def fsigma8z(self, z):
        return self.growth_rate_z(z) * self.D_plus_z(z) * self.sigma8


################################################################################


class CPL(LCDM):
    def __init__(self, obh2=0.02236, w0=-1., wa=0., om=0.315, h=0.6736, sigma8=0.812, onuh2=0.06/93.14):
        self.obh2 = float(obh2)
        self.om = float(om)
        self.w0 = float(w0)
        self.wa = float(wa)
        self.h = float(h)
        self.onuh2 = float(onuh2)
        self.sigma8 = float(sigma8)

    def wdez(self, z):
        return self.w0 + self.wa * z /(1+z)

    def fdez(self, z1):
        def integrand(z):
            return (1 + self.wdez(z)) / (1 + z)
        return np.exp(3 * quad(integrand, 0, z1)[0])

    def hubble_normalized_z(self, z):
        return np.sqrt(self.Om0()*(1+z)**3 + self.Or_z(z) + (1.-self.Om0()-self.Or0())*(1+z)**(3.*(1+self.w0+self.wa))*np.exp(-3.*self.wa*z/(1+z)))


################################################################################


class JBP(LCDM):
    def __init__(self, obh2=0.02236, w0=-1., wa=0., om=0.315, h=0.6736, sigma8=0.812, onuh2=0.06/93.14):
        self.obh2 = float(obh2)
        self.om = float(om)
        self.w0 = float(w0)
        self.wa = float(wa)
        self.h = float(h)
        self.onuh2 = float(onuh2)
        self.sigma8 = float(sigma8)
         
    def wdez(self, z):
        return self.w0 + self.wa * z /(1+z)**2

    def fdez(self, z1):
        def integrand(z):
            return (1 + self.wdez(z)) / (1 + z)
        return np.exp(3 * quad(integrand, 0, z1)[0])

    def hubble_normalized_z(self, z):
        return np.sqrt(self.Om0()*(1+z)**3 + self.Or_z(z) + (1.-self.Om0()-self.Or0())*(1+z)**(3*(1+self.w0))*np.exp(3./2.*self.wa*z**2/(1+z)**2))


################################################################################


class EXP(LCDM):
    def __init__(self, obh2=0.02236, w0=-1., wa=0., om=0.315, h=0.6736, sigma8=0.812, onuh2=0.06/93.14):
        self.obh2 = float(obh2)
        self.om = float(om)
        self.w0 = float(w0)
        self.wa = float(wa)
        self.h = float(h)
        self.onuh2 = float(onuh2)
        self.sigma8 = float(sigma8)
         
    def wdez(self, z):
        return self.w0 + self.wa * z /(1+z)**2

    def fdez(self, z1):
        def integrand(z):
            return (1 + self.wdez(z)) / (1 + z)
        return np.exp(3 * quad(integrand, 0, z1)[0])

    def hubble_normalized_z(self, z):
        return np.sqrt(self.Om0()*(1+z)**3 + self.Or_z(z) + (1.-self.Om0()-self.Or0())*(1+z)**(3*(1+self.w0-self.wa))*np.exp(3.*self.wa *(np.exp(z/(1+z)) -1.)) )


################################################################################


class LOG(LCDM):
    def __init__(self, obh2=0.02236, w0=-1., wa=0., om=0.315, h=0.6736, sigma8=0.812, onuh2=0.06/93.14):
        self.obh2 = float(obh2)
        self.om = float(om)
        self.w0 = float(w0)
        self.wa = float(wa)
        self.h = float(h)
        self.onuh2 = float(onuh2)
        self.sigma8 = float(sigma8)
         
    def wdez(self, z):
        return self.w0 + self.wa * z /(1+z)**2

    def fdez(self, z1):
        def integrand(z):
            return (1 + self.wdez(z)) / (1 + z)
        return np.exp(3 * quad(integrand, 0, z1)[0])

    def hubble_normalized_z(self, z):
        return np.sqrt(self.Om0()*(1+z)**3 + self.Or_z(z) + (1.-self.Om0()-self.Or0())*(1+z)**(3*(1+self.w0))*np.exp(3./2 * self.wa*np.log(1+z)**2))


################################################################################


class GM(LCDM):
    def __init__(self, obh2=0.02236, A=0.315, B=2./3, om=0.315, h=0.6736, sigma8=0.812, onuh2=0.06/93.14):
        self.obh2 = float(obh2)
        self.om = float(om)
        self.A = float(A)
        self.B = float(B)
        self.h = float(h)
        self.onuh2 = float(onuh2)
        self.sigma8 = float(sigma8)

    def hubble_normalized_z(self, z):
        return np.sqrt(self.A*(1.+z)**3. + self.Or_z(z) + (1.-self.A-self.Or0()))

    def w0_fld(self):
        return (2.* self.A - 3.*self.B) / (3* self.B - 3* self.B * self.om)

    def wa_fld(self):
        return (-4 * self.A**2 - 9 * self.B**2 * self.om + 4 * self.A * (1 + (-1 + 3 * self.B) * self.om)) / (3 * self.B**2 * (1 - self.om)**2)     


################################################################################

