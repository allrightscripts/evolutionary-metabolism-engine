"""Offline trajectory export and rendering settings."""
from pathlib import Path
EXPORT_HTML = True
EXPORT_PNG_FRAMES = True
EXPORT_SUMMARY_PNG = True
FRAME_STRIDE = 1
PNG_WIDTH = 1600
PNG_HEIGHT = 1000
PNG_DPI = 150
COLORMAP = "viridis"
SHOW_INACTIVE_FIELDS = False
SHOW_COLORBARS = True
SHOW_FRAME_STATISTICS = True
SLICE_AXIS = "z"       # XY cross-sections in 3D
SLICE_POSITION = 0.25  # fraction of the z length

import base64
import io
import json
import math
import warnings
import numpy as np
from matplotlib import colormaps
from matplotlib.figure import Figure
from mpl_toolkits.axes_grid1 import make_axes_locatable
from matplotlib.colors import Normalize
from PIL import Image,ImageOps
from eme.spatial_view import frame_data,plane
from eme.storage import destination,table

OPTION_KEYS=("EXPORT_HTML","EXPORT_PNG_FRAMES","EXPORT_SUMMARY_PNG","FRAME_STRIDE","PNG_WIDTH",
             "PNG_HEIGHT","PNG_DPI","COLORMAP","SHOW_INACTIVE_FIELDS","SHOW_COLORBARS",
             "SHOW_FRAME_STATISTICS","SLICE_AXIS","SLICE_POSITION")


def options(overrides):
    cfg={k:globals()[k] for k in OPTION_KEYS}
    if set(overrides)-set(cfg):
        raise ValueError(f"Unknown visualization options: {set(overrides)-set(cfg)}")
    cfg.update(overrides)
    for k in ("FRAME_STRIDE","PNG_WIDTH","PNG_HEIGHT","PNG_DPI"):
        if type(cfg[k]) is not int or cfg[k]<1:
            raise ValueError(f"{k} must be a positive integer")
    if cfg["SLICE_AXIS"]!="z" or not 0<=cfg["SLICE_POSITION"]<=1:
        raise ValueError("Use SLICE_AXIS='z' and a position from 0 to 1")
    if cfg["COLORMAP"] not in colormaps:
        raise ValueError("Unknown Matplotlib colormap")
    return cfg


def quantity(kind):
    return {"population":"Biomass density","chemical":"Concentration","unknown":"Field value"}[kind]+" [a.u.]"


def bounds(pair):
    lo,hi=pair
    if hi==lo:
        pad=max(abs(lo)*.01,1e-12)
        return lo-pad,hi+pad
    return lo,hi


def figure(data,phi,frame,cfg):
    s=data["stages"][frame["si"]]
    names=s["names"]
    lengths=data["lengths"]
    d=len(lengths)
    dpi=cfg["PNG_DPI"]
    fig=Figure(figsize=(cfg["PNG_WIDTH"]/dpi,cfg["PNG_HEIGHT"]/dpi),dpi=dpi,layout="constrained")
    cols=min(len(names),max(1,math.ceil(math.sqrt(len(names)))))
    grid=fig.add_gridspec(math.ceil(len(names)/cols),cols)
    z=round(cfg["SLICE_POSITION"]*(data["points"]-1))
    title=f"Time = {frame['time']:g}  |  Stage = {frame['stage']}"
    if frame["update"] and not frame["side"]:
        title+="  |  Event = Trait update after sample"
    if frame["side"]:
        title+=f"  |  {frame['side']}: {frame['event'] or 'Not available'}"
    if d==3:
        title+=f"  |  XY section at z = {lengths[2]*z/(data['points']-1):.5g}"
    fig.suptitle("Evolutionary Metabolism Engine\n"+title)
    for j,(n,a) in enumerate(zip(names,s["a"][frame["i"]])):
        ax=fig.add_subplot(grid[j//cols,j%cols])
        field=plane(a.reshape((data["order"],)*d),phi,z)
        norm=Normalize(*bounds(data["limits"][n]))
        unit=quantity(data["kinds"][n])
        ax.set_title(n)
        ax.set_xlabel("x [a.u.]")
        if d==1:
            ax.plot(np.linspace(0,lengths[0],len(field)),field,color=colormaps[cfg["COLORMAP"]](.52))
            ax.set(xlim=(0,lengths[0]),ylim=(norm.vmin,norm.vmax),ylabel=unit)
        else:
            image=ax.imshow(field.T,origin="lower",extent=(0,lengths[0],0,lengths[1]),aspect="equal",
                            norm=norm,cmap=cfg["COLORMAP"],interpolation="nearest")
            ax.set_ylabel("y [a.u.]")
            if cfg["SHOW_COLORBARS"]:
                bar_axis=make_axes_locatable(ax).append_axes("right",size="4.5%",pad=.10)
                fig.colorbar(image,cax=bar_axis,label=unit,ticks=np.linspace(norm.vmin,norm.vmax,3))
        if frame["stats"][n]["min"]<0:
            ax.set_title(f"{n}  (negative minimum {frame['stats'][n]['min']:.2g})")
    return fig


def time_space_summary(data,phi,cfg,path):
    """Original 1D time-space view, with separate left/right stage cells."""
    names=data["fields"]
    fig=Figure(figsize=(8.5,1.9*len(names)+1),layout="constrained")
    axes=fig.subplots(len(names),1,squeeze=False,sharex=True)[:,0]
    x=np.linspace(0,data["lengths"][0],data["points"])
    xe=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]]
    from matplotlib.cm import ScalarMappable
    for n,ax in zip(names,axes):
        norm=Normalize(*bounds(data["limits"][n]))
        ax.set_facecolor(".9")
        for s in data["stages"]:
            times=np.asarray(s["time"])
            if n in s["names"] and len(times)>1:
                te=np.r_[times[0],(times[:-1]+times[1:])/2,times[-1]]
                u=s["a"][:,s["names"].index(n)]@phi
                ax.pcolormesh(te,xe,u.T,norm=norm,cmap=cfg["COLORMAP"],shading="flat")
        for s in data["stages"][1:]:
            ax.axvline(s["time"][0],color="black",ls=":",lw=.8)
        ax.set_ylabel(f"{n} · x [a.u.]")
        if cfg["SHOW_COLORBARS"]:
            fig.colorbar(ScalarMappable(norm=norm,cmap=cfg["COLORMAP"]),ax=ax,label=quantity(data["kinds"][n]))
    axes[-1].set_xlabel("Time")
    fig.suptitle("Evolutionary Metabolism Engine · grey = inactive field")
    fig.savefig(path,dpi=120)


def render(folder,points,fps,output,**overrides):
    if fps<=0:
        raise ValueError("Playback FPS must be positive")
    cfg=options(overrides)
    folder=Path(folder)
    data,phi=frame_data(folder,points)
    for n,(lo,hi) in data["limits"].items():
        if lo<0:
            warnings.warn(f"{n}: negative display-grid minimum {lo:.5g}; values retained",RuntimeWarning)
    out=destination(folder/output)
    frames=data["frames"]
    if cfg["EXPORT_HTML"]:
        stages=[dict(stage=s["stage"],names=s["names"],values=base64.b64encode(s["a"].astype("<f8").tobytes()).decode())
                for s in data["stages"]]
        lut=colormaps[cfg["COLORMAP"]](np.arange(256)/255,bytes=True)[:,:3].tolist()
        payload=dict(data,stages=stages,palette=lut,fps=fps,options=cfg)
        template=(Path(__file__).parent/"resources/trajectory_view.html").read_text(encoding="utf-8")
        (out/"U_xt.html").write_text(template.replace("__TRAJECTORY__",json.dumps(payload,ensure_ascii=False,
                allow_nan=False,separators=(",",":")).replace("<","\\u003c")),encoding="utf-8")
    selected=[i for i,f in enumerate(frames) if i%cfg["FRAME_STRIDE"]==0 or f["side"] or i==len(frames)-1]
    if cfg["EXPORT_SUMMARY_PNG"] and len(data["lengths"])==1:
        time_space_summary(data,phi,cfg,out/"U_xt.png")
    summary=sorted({0,len(frames)-1,*[i for i,f in enumerate(frames) if f["side"]][:2]}) if cfg["EXPORT_SUMMARY_PNG"] and len(data["lengths"])>1 else []
    rows=[]
    thumbs=[]
    if cfg["EXPORT_PNG_FRAMES"]:
        (out/"frames").mkdir()
    for i in sorted(set(summary)|set(selected if cfg["EXPORT_PNG_FRAMES"] else [])):
        f=frames[i]
        fig=figure(data,phi,f,cfg)
        target=io.BytesIO()
        fig.savefig(target,format="png",dpi=cfg["PNG_DPI"])
        fig.clear()
        if i in selected and cfg["EXPORT_PNG_FRAMES"]:
            name=f"frames/frame_{i:06}.png"
            (out/name).write_bytes(target.getvalue())
            rows.append(dict(filename=name,frame=i,time=f["time"],stage=f["stage"],epoch=f["epoch"],
                      active_fields=json.dumps(list(f["stats"])),event=f["side"] or ("Trait update after sample" if f["update"] else ""),event_detail=f["event"]))
        if i in summary:
            target.seek(0)
            with Image.open(target) as img:
                thumbs.append(ImageOps.contain(img.convert("RGB"),(800,600)))
        target.close()
    table(out/"frames_manifest.csv",rows)
    if thumbs:
        w,h=thumbs[0].size
        cols=min(2,len(thumbs))
        sheet=Image.new("RGB",(w*cols,h*math.ceil(len(thumbs)/cols)),"white")
        for i,img in enumerate(thumbs):
            sheet.paste(img,(i%cols*w,i//cols*h))
        sheet.save(out/"U_xt.png")
    return out


