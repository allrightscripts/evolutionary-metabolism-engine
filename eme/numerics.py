import numpy as np
from scipy.integrate import solve_ivp


def mode_tuple(mode,d):
    """A scalar denotes a harmonic along x; vectors specify every axis."""
    values = (mode,)+(0,)*(d-1) if np.isscalar(mode) else tuple(mode)
    if len(values)!=d or any(not isinstance(k,(int,float,np.integer,np.floating)) or not np.isfinite(k) or k<0 or k!=int(k) for k in values):
        raise ValueError(f"Expected {d} nonnegative integer mode indices, got {mode}")
    return tuple(int(k) for k in values)


def transform(values, shape, matrices):
    """Tensor product of rectangular 1D maps, with flattened C-order storage."""
    leading=values.shape[:-1]
    out=values.reshape((*leading,*shape))
    for axis,matrix in enumerate(matrices,len(leading)):
        out=np.moveaxis(np.moveaxis(out,axis,-1) @ matrix,-1,axis)
    return out.reshape((*leading,-1))


class Basis:
    def __init__(self,cfg):
        self.d=cfg["DIMENSIONS"]
        self.lengths=np.asarray(cfg["DOMAIN_LENGTHS"],dtype=float)
        if self.d not in (1,2,3) or self.lengths.shape!=(self.d,) or not np.all(self.lengths>0):
            raise ValueError("Provide one positive domain length per axis, d=1,2,3")
        low,self.K=cfg["MODE_RANGE"]
        g=cfg["GRID_POINTS"]
        self.grid=(g,)*self.d if np.isscalar(g) else tuple(g)
        degree=max([2]+[len(e["factors"]) for p in cfg["POPULATIONS"] for e in p.get("pathways",[])])
        if low!=0 or self.K<0 or len(self.grid)!=self.d or any(2*n<=(degree+1)*self.K for n in self.grid):
            raise ValueError("Need modes 0..K and 2*G_axis>(degree+1)*K on each axis")
        self.shape=(self.K+1,)*self.d
        self.modes=np.indices(self.shape).reshape(self.d,-1).T
        self.volume=float(np.prod(self.lengths))
        self.axes=[L*(np.arange(n)+.5)/n for L,n in zip(self.lengths,self.grid)]
        self.forward=[np.cos(np.outer(np.arange(self.K+1),np.pi*x/L)) for x,L in zip(self.axes,self.lengths)]
        self.inverse=[m.T.copy()/n for m,n in zip(self.forward,self.grid)]
        for m in self.inverse:
            m[:,1:]*=2
        self.nu=np.sum((self.modes*np.pi/self.lengths)**2,axis=1)
        if self.d==1:
            self.x,self.phi,self.dual,self.L=self.axes[0],self.forward[0],self.inverse[0],self.lengths[0]

    def coordinates(self,indices):
        return np.column_stack([x[i] for x,i in zip(self.axes,np.unravel_index(indices,self.grid))])

    def index(self,mode):
        return np.ravel_multi_index(mode_tuple(mode,self.d),self.shape)

    def evaluate_at(self,x):
        if self.d!=1:
            raise ValueError("Use the axis cosine matrices for multidimensional fields")
        return np.cos(np.outer(np.arange(self.K+1),x*np.pi/self.L))

    def project(self,u):
        return transform(u,self.grid,self.inverse)

    def fields(self,a):
        return transform(a,self.shape,self.forward)

    def l2(self,u):
        return float(np.sqrt(self.volume*np.mean(np.sum(np.atleast_2d(u)**2,axis=0))))


def advance(net,basis,a,start,end,times,cfg):
    # Extra scalar integrates external mass exchange with the same solver.
    shape = a.shape
    def rhs(t,y):
        coeff = y[:-1].reshape(shape)
        rates = net.flux(basis.fields(coeff))
        derivative = basis.project(net.S @ rates) - net.D[:,None]*basis.nu*coeff
        return np.r_[derivative.ravel(), basis.volume*(net.external @ rates.mean(axis=1))]
    sol = solve_ivp(rhs,(start,end),np.r_[a.ravel(),0.],t_eval=times,
                    method=cfg["METHOD"],rtol=cfg["RTOL"],atol=cfg["ATOL"],max_step=cfg["MAX_STEP"])
    if not sol.success or not np.isfinite(sol.y).all():
        raise ArithmeticError(sol.message)
    states = sol.y[:-1].T.reshape((-1,)+shape)
    minimum = min(basis.fields(state).min() for state in states)
    if minimum < -cfg["NEGATIVE_TOL"]:
        raise ArithmeticError(f"Minimum {minimum:g} on saved/check grid in ({start}, {end}]; increase K")
    return states, sol.y[-1]

