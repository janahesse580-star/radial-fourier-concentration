"""Independent checks for radial Fourier asymptotics. No numerical test is a proof.

Run with Python 3.12, mpmath 1.4.1, NumPy 2.5.5 and SciPy 1.18.1.
The one-dimensional Fourier transform for radial mass uses the angular frequency.
"""
from math import fsum
import mpmath as mp
import numpy as np
from scipy import special, integrate

mp.mp.dps = 55
M = mp.mpf
pi = mp.pi
tau = 2/pi


def radial_mean(v):
    if not v:
        return tau
    return tau*mp.atanh(v)/v


def curvature(v):
    if v < M('0.005'):
        return tau*sum(2*j*v**(2*j-1)/(2*j+1) for j in range(1, 18))
    return tau*(v/(1-v*v)-mp.atanh(v))/v**2


def expectation(a, fn):
    # The harmonic measure in angle coordinates is uniform.
    length = mp.atan(1/a)
    def test(t):
        v = a*mp.tan(t*length)
        if v <= 0 or v >= 1:
            return M(0)
        return fn(v)
    return mp.quad(test, [0, M('0.12'), M('0.8'), 1])


def log_factor(a):
    angle = mp.atan(1/a)
    return tau*angle*expectation(a, lambda v: mp.log(
        angle*(a+v*v/a)*mp.sqrt(curvature(v))))


def constants():
    kappa = tau*mp.quad(lambda x: mp.atan(x)/x, [0,1])-mp.log(2)/2
    assert abs(kappa-tau*mp.catalan+mp.log(2)/2) < M('1e-50')
    print('kappa', mp.nstr(kappa, 26))
    for a in map(M, ['0.2','0.5','1','2','5']):
        m = tau*mp.atan(1/a)
        u = expectation(a, radial_mean)
        assert abs(u-(1-m*m)/(2*a*m)) < M('1e-43')
        c = mp.sqrt(2*pi)*pi/4*mp.exp(-log_factor(a)-log_factor(1/a))
        print('parameter', mp.nstr(a, 4), 'Gaussian', mp.nstr(c, 17),
              'mean', mp.nstr(u, 18))
        if a == 1:
            x = c*c/mp.sqrt(tau*(1-tau))
            print('radial', mp.nstr(x, 24), 'two positive', mp.nstr(x*tau**2, 24))
            assert abs(x-M('36.873521636')) < M('1e-9')
            assert abs(x*tau**2-M('14.944275429')) < M('1e-9')
        # Choose a likelihood ratio proportional to 1/(1+T).
        mass = expectation(a, lambda v: 1/(1+radial_mean(v)))
        U = 1/mass-1
        t = mass
        assert tau < U < u and 0 < t < 1/(U-tau)
        def density(v):
            return 1/(1+t*(radial_mean(v)-U))
        assert abs(expectation(a,density)-1) < M('1e-43')
        assert abs(expectation(a,lambda v: density(v)*radial_mean(v))-U) < M('1e-43')
        assert expectation(a,lambda v: -mp.log(density(v))) > 0


def airy():
    # Check the node weights on the square of a difference of shifted
    # reproducing kernels. The full integral is 2 by Airy orthogonality.
    z, _, _, dz = special.ai_zeros(65536)
    high = [mp.airyaizero(i+1) for i in range(36)]
    hd = [mp.airyai(t,1) for t in high]
    for shift in (0.125, 0.7, 1.5, 3.0):
        x = z+shift
        V = special.airy(x)[0]*(z[0]-z[1])/((x-z[0])*(x-z[1]))
        terms = (V/dz)**2
        before = fsum(terms)
        # Roundoff in the first few zero positions and derivative values
        # can exceed the whole remaining tail. Refine the leading terms.
        for k, node in enumerate(high):
            t = node+M(str(shift))
            q = mp.airyai(t)*(high[0]-high[1])/((t-high[0])*(t-high[1]))
            terms[k] = float((q/hd[k])**2)
        errors = [2-fsum(terms[:n]) for n in (64,1024,4096,65536)]
        assert 1e-7 < errors[0] < 1e-6 and errors[0] > 100*errors[1]
        assert 0 < errors[2] < errors[1]/10 and abs(errors[-1]) < 1e-12
        print('Airy shift', shift, 'raw discrepancy', f'{2-before:.3g}',
              'refined discrepancies', *(f'{v:.3g}' for v in errors))
    ell = (8/(3*pi))**(M(1)/3)
    root = mp.airyaizero(1)
    print('radius squared over two coefficient', mp.nstr(-ell*root/(2*pi),20))
    for j in range(1, 13):
        x = mp.airyaizero(j)
        assert abs(pi*mp.airybi(x)*mp.airyai(x,1)+1) < M('1e-45')
        z = 31*mp.exp(1j*pi*j/13)
        a, b = mp.sqrt(z).real, mp.sqrt(z).imag
        for y in [M('-1.2'), 0, 2*b, 16]:
            w = 2*a+1j*y
            lhs = (w**3/12-z*w+4*z**M('1.5')/3).real
            assert abs(lhs+a*(y-2*b)**2/2) < M('1e-46')


def laplace(z):
    # Laplace transform of 5(1+s)^(-5/2). On large arguments use the
    # asymptotic expansion with the remainder given by integration by parts.
    z = np.asarray(z,dtype=np.complex128)
    out = np.empty_like(z)
    low = np.abs(z) < 100
    s = z[low]
    out[low] = 10/3*(1-2*s+2*np.sqrt(np.pi)*s*np.sqrt(s)*special.erfcx(np.sqrt(s)))
    s = z[~low]
    term = 5/s
    total = term.copy()
    for i in range(14):
        term = -term*(2.5+i)/s
        total += term
    out[~low] = total
    return out


def amplitude(z, lam):
    v = (z-1)/(z+1)
    q = ((1-v**4)/2)**6
    y = ((1+z**2)/(1+z)**2)**6
    return q+np.sqrt(lam)*y*(laplace(lam*z)+laplace(lam/z))


def potential(z):
    return (special.spence(1-1j*z)-special.spence(1+1j*z))/(np.pi*1j)


def inversion():
    # Relative error in the interior after shifting the contour through
    # the real saddle. All exponents are centered at that saddle.
    for x in (0.32, 1., 6., 64.):
        u = 2*np.arctan(x)/(np.pi*x)
        d = (u-2/(np.pi*(1+x*x)))/x
        err = []
        for lam in (512, 4096, 32768):
            def integrand(s):
                z = x+1j*s/np.sqrt(lam*d)
                phase = (z-x)*u-potential(z)+potential(x+0j)
                return (amplitude(z,lam)/amplitude(x,lam)*np.exp(lam*phase)).real
            val = np.sqrt(2/np.pi)*integrate.quad(integrand, 0, 18, epsabs=5e-10)[0]
            err.append(abs(val-1))
        assert err[-1] < 0.01 and err[-1] < err[0]
        print('saddle', x, 'relative errors', *(f'{z:.3g}' for z in err))
    for lam in (128, 512, 2048):
        N = lam*512
        y = np.fft.fftfreq(N,1/24)
        dt = 2*np.pi/24
        u = np.arange(N//2)*dt/lam
        plus = y[1:N//2]
        v = np.minimum(plus, 1/plus)
        phase = (special.spence(1-v)-special.spence(1+v))/np.pi
        phase[plus>1] = np.pi/2-phase[plus>1]
        f = np.zeros(N, dtype=np.complex128)
        f[1:N//2] = np.exp(-lam*(np.log(np.maximum(1,plus))+1j*phase))*amplitude(1j*plus,lam)
        f[0] = np.sqrt(lam)*10/3
        f[N//2+1:] = np.conj(f[1:N//2][::-1])
        density = np.fft.ifft(f).real/dt*np.sqrt(lam)
        assert abs(sum(density)*dt/lam-10/3)<1e-10
        take = (u>=2/np.pi-1.25*lam**(-2/3))&(u<=12)
        assert np.all(density[:N//2][take] > 0)
        print('positive samples in transition and tail',lam,np.count_nonzero(take))


if __name__ == '__main__':
    constants()
    airy()
    inversion()
    print('Checks passed')
