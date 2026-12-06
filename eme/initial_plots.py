"""Static initial-state diagnostics. All spatial panels use physical coordinates."""
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def limits(low,high):
    if low == high:
        margin = max(abs(low)*0.01,1e-12)
        return low-margin,high+margin
    return low,high


def panel(ax,b,values,title,clim,signed=False):
    field = values.reshape(b.grid)
    ax.set_title(title,fontsize=9)
    ax.set_xlabel("x [a.u.]")
    if b.d == 1:
        ax.plot(b.axes[0],field)
        ax.set(xlim=(0,b.lengths[0]),ylim=clim,ylabel="Density [a.u.]")
    else:
        if b.d == 3:
            index = b.grid[2]//2
            field = field[:,:,index]
            ax.set_title(f"{title}\nz = {b.axes[2][index]:.4g}",fontsize=9)
        image = ax.imshow(field.T,origin="lower",extent=[0,b.lengths[0],0,b.lengths[1]],
                          cmap="RdBu_r" if signed else "viridis",vmin=clim[0],vmax=clim[1])
        ax.set_ylabel("y [a.u.]")
        ax.figure.colorbar(image,ax=ax,shrink=.8,label="Density [a.u.]")


def save(fig,path):
    fig.savefig(path,dpi=120)
    plt.close(fig)


def plot_field(dest,name,b,source,projected,a,fraction,best,gallery):
    def output(suffix):
        return dest/f"{name}_{suffix}.png"
    domain = limits(min(source.min(),projected.min()),max(source.max(),projected.max()))
    error = source-projected
    bound = max(np.max(np.abs(error)),1e-15)
    for key,title,values,scale in [
            ("original","Original",source,domain),("projected",f"Projection K = {b.K}",projected,domain),
            ("projection_error","Original minus projection",error,(-bound,bound))]:
        fig,ax=plt.subplots(layout="constrained")
        panel(ax,b,values,f"{name} · {title}",scale,key=="projection_error")
        save(fig,output(key))
    if b.d==2:
        fig,ax=plt.subplots(layout="constrained")
        bound=max(np.max(np.abs(a)),1e-15)
        image=ax.imshow(a.reshape(b.shape).T,origin="lower",cmap="RdBu_r",vmin=-bound,vmax=bound)
        ax.set(xlabel="kx",ylabel="ky",title=f"{name} · signed coefficients")
        fig.colorbar(image,ax=ax,label="Coefficient")
        save(fig,output("mode_heatmap"))
    fig,ax=plt.subplots(layout="constrained")
    ax.plot(np.arange(1,len(a)+1),np.sort(fraction)[::-1])
    ax.set(xlabel="Rank",ylabel="Fraction of squared L² norm",title=f"{name} · modal contributions")
    save(fig,output("modal_energy"))
    fig,ax=plt.subplots(figsize=(8,max(3,0.32*len(best)+1.2)),layout="constrained")
    y=np.arange(len(best))
    ax.barh(y,fraction[best])
    labels=[f"{tuple(b.modes[i].tolist())}    a={a[i]:+.4g}    {fraction[i]:.2%}" for i in best]
    ax.set_yticks(y,labels,fontsize=8)
    ax.invert_yaxis()
    ax.set(xlabel="Fraction of squared L² norm",title=f"{name} · highest-energy modes")
    save(fig,output("top_modes"))
    if not gallery or not np.any(a):
        return
    def panels(suffix,items,shared):
        cols=min(4,len(items))
        rows=math.ceil(len(items)/cols)
        fig,axes=plt.subplots(rows,cols,figsize=(4*cols,3.4*rows),squeeze=False,layout="constrained")
        for ax,(title,indices) in zip(axes.flat,items):
            c=np.zeros_like(a)
            c[indices]=a[indices]
            u=b.fields(c)
            scale=max(np.max(np.abs(u)),1e-15)
            panel(ax,b,u,title,limits(min(shared[0],u.min()),max(shared[1],u.max())) if shared else (-scale,scale),shared is None)
        for ax in list(axes.flat)[len(items):]:
            ax.remove()
        save(fig,output(suffix))
    panels("mode_gallery",[(f"{name} · {tuple(b.modes[i].tolist())}   a={a[i]:+.3g}",[i])
                           for i in best if fraction[i]>1e-15],None)
    ranked=np.argsort(-fraction,kind="stable")
    counts=sorted({min(n,len(a)) for n in (1,5,10,20,len(a))})
    panels("partial_sums",[(f"{name} · top {n}/{len(a)}",ranked[:n]) for n in counts],domain)


def plot_convergence(folder,rows):
    fig,axes=plt.subplots(1,2,figsize=(9,4),layout="constrained")
    for ax,key,title in zip(axes,("relative_l2","max_abs_error"),("Relative L² error","Maximum absolute error")):
        for field in dict.fromkeys(row["field"] for row in rows):
            subset=[row for row in rows if row["field"]==field and row[key] is not None]
            if subset:
                ax.plot([r["K"] for r in subset],[r[key] for r in subset],"o-",label=field)
        ax.set(xlabel="Cosine cutoff K",ylabel=title)
        if ax.lines:
            ax.legend()
    fig.suptitle("Initial-condition projection on the control grid")
    save(fig,folder/"projection_convergence.png")
