from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.optimize import root
from scipy.linalg import expm
from eme.model import Network
from eme.numerics import Basis,advance,mode_tuple
from eme.storage import table


def equilibria(net,guesses,tol):
    accepted=[]
    attempts=[]
    for i,guess in enumerate(guesses):
        if len(guess)!=len(net.names):
            continue
        sol=root(net.reaction,np.array(guess,dtype=float),tol=min(tol,1e-10))
        u=sol.x
        residual=float(np.linalg.norm(net.reaction(u),np.inf))
        ok=bool(sol.success and np.isfinite(u).all() and residual<=tol and u.min()>=-tol)
        index=-1
        if ok:
            index=next((j for j,v in enumerate(accepted) if np.linalg.norm(v-u,np.inf)<10*tol),len(accepted))
            if index==len(accepted):
                accepted.append(u)
        attempts.append(dict(guess=i,accepted=ok,root=index,residual=residual,
                             **dict(zip(net.names,u))))
    return accepted,attempts


def jacobian(net,u):
    return np.column_stack([net.reaction(u+1e-20j*v).imag/1e-20 for v in np.eye(len(u))])


def describe(pops,net,t):
    import json
    rows=[f"Fixed traits at t={t}. Field order: {net.names}",json.dumps(pops,indent=2),
          "Reaction graph: S columns in the order below; v is local density/time."]
    for j,r in enumerate(net.rows):
        factors="".join("*"+net.names[i] for i in r.factors)
        rows.append(f"v[{j}] = {r.coefficient!r}{factors}   {r.name}  {r.group}   {r.change}")
    rows+=["S = "+np.array2string(net.S,threshold=net.S.size)]
    for i,n in enumerate(net.names):
        terms=" ".join(f"{v:+.12g} v[{j}]" for j,v in enumerate(net.S[i]) if v)
        rows += [f"R_{n} = {terms or '0'}",f"d_t {n} = {net.D[i]:.12g} Laplacian({n}) + R_{n}",
                 f"d {n}/dt = R_{n}  (homogeneous)"]
    rows+=["a'[i,k] = -D[i]*nu[k]*a[i,k] + Project_k(R_i(sum_l a[:,l]*product_j cos(pi*l_j*x_j/L_j)))",
           "nu[k]=sum_j (pi*k_j/L_j)^2; zero normal derivative on every face."]
    return rows


def stage_analysis(cfg,path,idx,t,pops,net,b,epoch=0):
    export=cfg["EXPORT_EQUATIONS"]
    if not (export or cfg["RUN_SPECTRUM"]):
        return
    folder=path/"spectral"/f"stage_{idx:03}"
    lines=describe(pops,net,t) if export else []
    lines.append(f"Lengths={b.lengths.tolist()}, K={b.K} per axis; modes in C order.")
    lines.insert(0,f"Structural stage {idx}, entry time {t}, epoch {epoch}. Traits are frozen at stage entry.")
    if cfg["RUN_SPECTRUM"]:
        from eme.storage import write_json
        write_json(folder/"reference.json",dict(stage=idx,time=t,epoch=epoch,
                   reference="fixed homogeneous kinetics at structural stage entry",populations=pops,fields=net.names))
        selected={mode_tuple(v,b.d) for v in cfg["SPECTRAL_MODES"]}
        guesses=list(cfg["ROOT_GUESSES"])+[np.zeros(len(net.names)),np.full(len(net.names),.5)]
        roots,attempts=equilibria(net,guesses,cfg["ROOT_TOL"])
        table(folder/"equilibria.csv",attempts)
        lines.append("Confirmed homogeneous equilibria at stage entry:")
        values=[]
        comparisons=[]
        matrices=[]
        vectors=[]
        for h,u in enumerate(roots):
            J=jacobian(net,u)
            lines.extend([f"U*[{h}]={u}; residual_inf={np.linalg.norm(net.reaction(u),np.inf):.4g}",f"J =\n{J}"])
            mode_matrices=[]
            mode_vectors=[]
            for k,nu in enumerate(b.nu):
                A=J-nu*np.diag(net.D)
                eig,V=np.linalg.eig(A)
                mode_matrices.append(A)
                mode_vectors.append(V)
                growth=eig.real.max()
                tol=cfg["ROOT_TOL"]
                status="decay" if growth < -tol else ("growth" if growth>tol else "inconclusive")
                for j,z in enumerate(eig):
                    residual=np.linalg.norm(A@V[:,j]-z*V[:,j])
                    values.append(dict(root=h,mode=k,multi_index=str(b.modes[k].tolist()),index=j,real=z.real,imag=z.imag,
                                       complex_pair=abs(z.imag)>tol,max_real=growth,status=status,residual=residual))
                if export and tuple(b.modes[k]) in selected:
                    lines+= [f"k={b.modes[k].tolist()}, nu={nu:.12g}, A=J-nu D=\n{A}", "det(A-lambda I)=0",
                             "d delta_a/dt = A delta_a; delta_a(t)=expm(A*(t-t0)) delta_a(t0)",
                             f"lambda = {eig}",f"Right eigenvectors (columns):\n{V}",f"mode: {status}"]
                    if len(u)<=cfg["CHARPOLY_MAX_FIELDS"]:
                        import sympy as sp
                        symbolic=sp.Matrix([[sp.Rational(str(x)) for x in row] for row in A])
                        poly=symbolic.charpoly().all_coeffs()
                        lines.append("det(A-lambda I), descending coefficients (rounded): "+
                                     str([float((-1)**len(u)*v) for v in poly]))
            matrices.append(mode_matrices)
            vectors.append(mode_vectors)
            mode=mode_tuple(cfg["LINEAR_MODE"],b.d)
            if max(mode)<=b.K:
                k=b.index(mode)
                # Perturb the most abundant field so boundary equilibria stay admissible.
                delta=np.zeros(len(u))
                delta[np.argmax(u)]=cfg["LINEAR_AMPLITUDE"]
                if u.max()>abs(delta).max():
                    a=np.zeros((len(u),len(b.modes)))
                    a[:,0]=u
                    a[:,k]+=delta
                    times=np.linspace(0,cfg["LINEAR_DURATION"],9)[1:]
                    traj,_=advance(net,b,a,0.,times[-1],times,cfg)
                    for dt,state in zip(times,traj):
                        pred=expm(mode_matrices[k]*dt)@delta
                        actual=state[:,k]-(u if k==0 else 0.)
                        for n,v,w in zip(net.names,pred,actual):
                            comparisons.append(dict(root=h,mode=k,multi_index=str(list(mode)),elapsed=dt,field=n,predicted=v,nonlinear=w,error=w-v))
        table(folder/"eigenvalues.csv",values)
        table(folder/"linear_comparison.csv",comparisons)
        if roots:
            np.savez_compressed(folder/"eigenvectors.npz",roots=roots,A=matrices,right=vectors,fields=net.names,
                                modes=(b.modes[:,0] if b.d==1 else b.modes),multi_indices=b.modes)
        lines.append("Local linear predictions assume a homogeneous equilibrium and fixed stage-entry traits.")
    else:
        lines.append("Spectral analysis disabled.")
    if export:
        dest=path/"equations"/("Punk_shit.txt" if idx==0 else f"stage_{idx:03}/Punk_shit.txt")
        dest.parent.mkdir(exist_ok=True,parents=True)
        dest.write_text("\n".join(lines)+"\n",encoding="utf-8")


def convergence(cfg,path):
    """Fixed topology; same trait schedule and species RNG streams at every resolution."""
    from eme.engine import simulate
    base=deepcopy(cfg)
    base.update(ENABLE_SPECIATION=False,RUN_SPECTRUM=False,EXPORT_EQUATIONS=False,RUN_CONVERGENCE=False)
    ks=tuple(cfg["CONVERGENCE_MODES"])
    if len(ks)<2 or tuple(sorted(set(ks)))!=ks:
        raise ValueError("CONVERGENCE_MODES must be strictly increasing")
    h=cfg["MAX_STEP"]
    degree=max([2]+[len(edge["factors"]) for p in base["POPULATIONS"] for edge in p.get("pathways",[])])
    required=(degree+1)*max(*ks,cfg["MODE_RANGE"][1])//2+1
    grid=np.maximum(cfg["GRID_POINTS"],required).tolist()
    ref_shape=(max(*ks,cfg["MODE_RANGE"][1])+1,)*cfg["DIMENSIONS"]
    all_modes=np.indices(ref_shape).reshape(cfg["DIMENSIONS"],-1).T
    weights=np.prod(cfg["DOMAIN_LENGTHS"])*0.5**np.count_nonzero(all_modes,axis=1)
    rows=[]
    with TemporaryDirectory() as tmp:
        cache={}
        def trajectory(k,step):
            if (k,step) not in cache:
                c=dict(base,MODE_RANGE=(0,k),MAX_STEP=step,GRID_POINTS=grid)
                run=simulate(c,Path(tmp)/"run")
                with np.load(run/"segments/segment_000.npz") as f:
                    coeff=f["coeff"]
                    padded=np.zeros((*coeff.shape[:-1],len(weights)))
                    padded[...,np.ravel_multi_index(f["modes"].T,ref_shape)]=coeff
                    cache[k,step]=f["time"],padded
            return cache[k,step]
        K=cfg["MODE_RANGE"][1]
        for kind,k,step,refk,refstep in (
            [("temporal",K,s,K,h/4) for s in (h,h/2)]+
            [("spectral",k,h/4,ks[-1],h/4) for k in ks[:-1]]):
            t,u=trajectory(k,step)
            times,v=trajectory(refk,refstep)
            np.testing.assert_array_equal(t,times)
            error=np.sqrt(np.sum((u-v)**2*weights,axis=(1,2)))
            for s,e in zip(t,error):
                rows.append(dict(test=kind,time=s,K=k,max_step=step,reference_K=refk,
                                 reference_step=refstep,L2=e))
    table(path/"diagnostics/convergence.csv",rows)

