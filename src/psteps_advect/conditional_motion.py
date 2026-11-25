"""Periodic Gaussian apparent-motion priors and sparse conditional simulation.

Variance is an ensemble parameter: individual fields are never renormalised.
Integer observation locations are required in this controlled Stage C pilot.
"""
import numpy as np
from scipy.linalg import cho_factor, cho_solve, cholesky
from .response_filters import frequencies


def prior_power(shape,beta,sd):
    """Power multiplier of unit white noise, giving ensemble variance sd**2."""
    radius=frequencies(shape);power=np.zeros(shape)
    nonzero=radius>0;power[nonzero]=radius[nonzero]**(-beta)
    return power*(sd**2*np.prod(shape)/power.sum())


def noise_power(shape,sd,fraction,length):
    """White plus periodic Gaussian-correlated noise; includes a random DC."""
    response=np.exp(-2*np.pi**2*length**2*frequencies(shape)**2)
    correlated=response/np.fft.ifft2(response).real[0,0]
    return sd**2*((1-fraction)+fraction*correlated)


def draw_field(power,rng,count=None):
    shape=power.shape if count is None else (count,)+power.shape
    return np.fft.ifft2(np.fft.fft2(rng.normal(size=shape))*np.sqrt(power)).real


def integer_points(xy,shape):
    points=np.rint(xy).astype(int)
    if not np.allclose(points,xy,rtol=0,atol=1e-10):raise ValueError('Stage C requires integer locations')
    if np.any(points<0) or np.any(points[:,0]>=shape[1]) or np.any(points[:,1]>=shape[0]):raise ValueError('Locations outside domain')
    return points


def covariance_at(kernel,a,b):
    """Covariance between projected grid indices (x,y), with periodic lags."""
    ny,nx=kernel.shape
    return kernel[(a[:,None,1]-b[None,:,1])%ny,(a[:,None,0]-b[None,:,0])%nx]


def factor_covariance(matrix):
    """Symmetrise numerical roundoff; report any required diagonal repair."""
    matrix=(matrix+matrix.T)/2
    scale=max(float(np.diag(matrix).max(initial=0)),1.)
    for fraction in (0.,1e-12,1e-10,1e-8):
        try:return cho_factor(matrix+np.eye(len(matrix))*scale*fraction,lower=True),scale*fraction
        except np.linalg.LinAlgError:pass
    raise ValueError('Covariance is not numerically positive definite')


class GaussianConditioner:
    """Known linear response and Gaussian noise, with a fixed prior mean."""
    def __init__(self,power,response,noise_covariance,xy,probes,mean=0.):
        self.power=power;self.response=response;self.mean=mean
        self.xy=integer_points(xy,power.shape);self.probes=integer_points(probes,power.shape)
        self.noise=np.asarray(noise_covariance,float)
        self.cross_kernel=np.fft.ifft2(power*response).real
        signal=np.fft.ifft2(power*response**2).real
        self.covariance=covariance_at(signal,self.xy,self.xy)+self.noise
        self.factor,self.jitter=factor_covariance(self.covariance)
        self.cross=covariance_at(self.cross_kernel,self.probes,self.xy)
        self.solution=cho_solve(self.factor,self.cross.T)
        prior=covariance_at(np.fft.ifft2(power).real,self.probes,self.probes)
        self.posterior_covariance=(prior-self.cross@self.solution)
        self.posterior_covariance=(self.posterior_covariance+self.posterior_covariance.T)/2
        self.posterior_factor,self.posterior_jitter=factor_covariance(self.posterior_covariance)

    def posterior_mean(self,observed):
        return self.mean+self.cross@cho_solve(self.factor,observed-self.mean)

    def loo_scores(self,observed):
        """Standardised leave-one-out innovations; target excluded by identity."""
        alpha=cho_solve(self.factor,observed-self.mean)
        diagonal=np.diag(cho_solve(self.factor,np.eye(len(observed))))
        return alpha/np.sqrt(diagonal)

    def probe_draws(self,observed,rng,count=32):
        lower=np.tril(self.posterior_factor[0])
        return self.posterior_mean(observed)+rng.normal(size=(count,len(self.probes)))@lower.T

    def dense_draws(self,observed,rng,count=32):
        """Matheron conditional draws, using FFTs for dense covariance updates."""
        latent=draw_field(self.power,rng,count)
        filtered=np.fft.ifft2(np.fft.fft2(latent)*self.response).real
        simulated=filtered[:,self.xy[:,1],self.xy[:,0]]
        noise_factor,jitter=factor_covariance(self.noise)
        if jitter>1e-8:raise ValueError('Large noise covariance repair')
        simulated+=rng.normal(size=(count,len(self.xy)))@np.tril(noise_factor[0]).T
        alpha=cho_solve(self.factor,(observed-self.mean-simulated).T).T
        impulse=np.zeros_like(latent)
        for member in range(count):np.add.at(impulse[member],(self.xy[:,1],self.xy[:,0]),alpha[member])
        correction=np.fft.ifft2(np.fft.fft2(impulse)*(self.power*self.response)).real
        return self.mean+latent+correction

    def dense_mean(self,observed):
        alpha=cho_solve(self.factor,observed-self.mean);impulse=np.zeros_like(self.power)
        np.add.at(impulse,(self.xy[:,1],self.xy[:,0]),alpha)
        return self.mean+np.fft.ifft2(np.fft.fft2(impulse)*self.power*self.response).real
