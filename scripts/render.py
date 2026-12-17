"""Render illustrative surfaces from SEM contrast. No height metrology."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest() if path else None


def field(a, parser):
    if a.demo:
        if a.mask or a.roi or a.scale:
            parser.error("Demo has a fixed synthetic field")
        y, x = np.mgrid[0:1:321j, 0:1:321j]
        d = x - .54 + .10*np.sin(4*y)
        z = np.exp(-(d/.075)**2 - ((y-.42)/.47)**6)
        return z, 80., [0, 1], z>.02, z
    if not a.scale or min(a.scale) <= 0 or not np.isfinite(a.scale).all():
        parser.error("--scale PIXELS NM required with positive finite values")
    with Image.open(a.input) as im:
        x, y, n = a.roi or (0, 0, im.width)
        if min(x,y)<0 or n<16 or x+n>im.width or y+n>im.height or (
                not a.roi and im.width != im.height):
            parser.error("Specify a valid square --roi X Y SIDE inside the SEM")
        region = im.crop((x,y,x+n,y+n))
        if region.mode not in ('I','F','L','I;16','I;16B'):
            region = region.convert('L')
        raw = np.asarray(region, dtype=float)
    mask = np.ones_like(raw, dtype=bool)
    if a.mask:
        with Image.open(a.mask) as im:
            mask = np.asarray(im.convert('L')) >= 128
        if mask.shape != raw.shape or not mask.any():
            parser.error("Mask must match cropped ROI and contain white foreground")
    lo, hi = np.percentile(raw[mask], [2, 99.5])
    if not np.isfinite([lo,hi]).all() or hi <= lo:
        parser.error("Insufficient contrast or invalid pixels")
    z = np.where(mask, np.clip((raw-lo)/(hi-lo),0,1),0)
    return z, n*a.scale[1]/a.scale[0], [float(lo),float(hi)], mask, raw


def limit(h):
    for threshold,r in [(20,20),(100,100),(500,500),(3000,3000)]:
        if h<=threshold: return r
    power=10**np.floor(np.log10(h))
    return float(next(v*power for v in (1,2,5,10) if v*power>=h))


def blur(a,sigma):
    r=int(np.ceil(3*sigma))
    k=np.exp(-.5*(np.arange(-r,r+1)/sigma)**2)
    for axis in (0,1):
        a=np.apply_along_axis(lambda row: np.convolve(np.pad(row,r,mode='edge'),k/k.sum(),'valid'),axis,a)
    return a


def relief(z,raw,mask,n,height):
    def grid(a):
        return np.asarray(Image.fromarray(a.astype('f')).resize((n,n),Image.Resampling.BILINEAR),float)
    if not np.isfinite(raw).all(): raise ValueError('Nonfinite SEM pixels')
    fg=grid(mask)>.5
    if min(fg.sum(),(~fg).sum())<20: raise ValueError('Need foreground and background')
    signal=blur(grid(z),2.6)
    a=grid(raw)
    edge=np.vstack([np.argwhere(np.diff(fg,axis=k)) + np.eye(2)[k]*.5 for k in [0,1]])
    dist=np.full(fg.shape,16.)
    for y,x in edge:
        i,j=int(y),int(x)
        sy,sx=slice(max(i-15,0),i+16),slice(max(j-15,0),j+16)
        dy,dx=np.ogrid[sy.start:min(sy.stop,n),sx.start:min(sx.stop,n)]
        dist[sy,sx]=np.minimum(dist[sy,sx],np.hypot(dy-y,dx-x))
    signed=blur(np.where(fg,dist,-dist),1.15)
    t=np.clip((signed+5)/12,0,1)
    w=t**3*(10-15*t+6*t*t)
    bg=(signed<=-4).astype(float)
    def mean(arr,r):
        return blur(arr*bg,r)/np.maximum(blur(bg,r),1e-12)
    detail=a-mean(a,5)
    detail=mean(detail,1.25)*(1-w)+mean(detail,4)*w
    # taper short-range estimator towards the boundary
    f=np.clip((signed+9)/6,0,1)
    f=f**3*(10-15*f+6*f*f)
    detail=(1-f)*detail+f*mean(a-mean(a,5),4)
    core=signed<=-5
    detail-=np.median(detail[core])
    scale=np.percentile(abs(detail[core]),90)
    base=.03*height*np.tanh(detail/(2*max(scale,1e-12)))
    base-=np.median(base[core])
    return signal*w,base*(1-w),~core


def sample(a,points):
    x,y=(points*(len(a)-1)).T
    def cubic(t):
        u=t-np.floor(t)
        return np.array([-.5*u*(1-u)**2,1-2.5*u**2+1.5*u**3,.5*u+2*u**2-1.5*u**3,-.5*u**2*(1-u)])
    cx,cy=cubic(x),cubic(y)
    return sum(cx[i]*cy[j]*a[np.clip(y.astype(int)+j-1,0,len(a)-1),np.clip(x.astype(int)+i-1,0,len(a)-1)] for i in range(4) for j in range(4))


def centered(fg, seed, half):
    if not np.all((seed>=0)&(seed<=1)):
        raise ValueError("Line outside field")
    v=seed[1]-seed[0]
    q=np.linspace(*seed,4097)
    mask=fg.astype(float)
    hit=np.flatnonzero(sample(mask,q)>.5)
    if not len(hit) or hit[0]==0 or hit[-1]==len(q)-1 or np.any(np.diff(hit)>1):
        raise ValueError("Select a single branch with background on both sides")
    mid=q[hit[[0,-1]]].mean(axis=0)
    line=mid+np.array([[-1],[1]])*v/np.linalg.norm(v)*half
    if not np.all((line>=0)&(line<=1)):
        raise ValueError("Centered window exceeds field. Select a wider ROI")
    inside=sample(mask,np.linspace(*line,801))>.5
    if inside[0] or inside[-1] or np.count_nonzero(np.diff(inside))!=2:
        raise ValueError("Window must cross one branch and end on background")
    return line


def auto_line(fg,z,half):
    xy=np.argwhere(fg)[:,::-1]/(len(z)-1)
    center=xy.mean(axis=0)
    normal=np.linalg.eigh(np.cov(xy.T))[1][:,0]
    if normal[0]<0: normal=-normal
    candidates=[]
    for off in np.linspace(-.32,.32,65):
        pts=center+off*normal[::-1]*[1,-1]+np.linspace(-1,1,801)[:,None]*normal
        pts=pts[((pts>=0)&(pts<=1)).all(axis=1)]
        if len(pts)<30: continue
        hit=np.where(sample(fg.astype(float),pts)>.5)[0]
        if len(hit)<5: continue
        a,b=hit[0],hit[-1]
        margin=min(a,len(pts)-1-b,max(14,b-a))
        if margin<6 or np.diff(hit).max()>3: continue
        candidates.append((max(sample(z,pts))*(1-.15*abs(off)),pts[[a-margin,b+margin]]))
    if not candidates: raise ValueError('Specify --line manually across one branch')
    for _,seed in sorted(candidates,key=lambda v:-v[0]):
        try:
            return centered(fg,seed,half)
        except ValueError:
            continue
    raise ValueError("No valid centered window. Choose another branch or ROI")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument('--demo', action='store_true')
    src.add_argument('--input', type=Path)
    p.add_argument('--scale', nargs=2, type=float, metavar=('PIXELS','NM'))
    p.add_argument('--roi', nargs=3, type=int, metavar=('X','Y','SIDE'))
    p.add_argument('--mask', type=Path)
    p.add_argument('--bar', type=float, default=20)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--height',type=float,required=True,help='Simulated line peak in nm')
    p.add_argument('--line',nargs=4,type=float,help='x1 y1 x2 y2, top-left origin, fractions')
    a = p.parse_args()
    if not 0<a.height<np.inf: p.error('Need positive finite simulated height')
    if not a.demo and not a.mask: p.error('Supply ROI foreground mask for background estimation')
    z, L, bounds, mask, raw = field(a,p)
    if not 0 < a.bar <= L*.55:
        p.error("Choose a positive --bar no longer than 55% of field width")
    out = a.out
    if out.exists() and any(out.iterdir()):
        p.error("Use a fresh output folder")
    out.mkdir(parents=True,exist_ok=True)
    n = 321
    z,base,fg = relief(z,raw,mask,n,a.height)
    try:
        line = (centered(fg,np.asarray(a.line).reshape(2,2),a.height/L)
                if a.line else auto_line(fg,z,a.height/L))
    except ValueError as exc:
        p.error(str(exc))
    pts=np.linspace(*line,801)
    samples=sample(z,pts)
    if max(samples)<=0 or max(sample(fg.astype(float),line))>.1:
        p.error('Cross the target with both ends on background')
    z=z*(a.height/max(samples))+base
    # The selected cross-section is calibrated after filtering.
    profile=sample(z,pts)
    if abs(profile.max()-a.height)>1e-6: p.error('Choose line across target interior')
    R=limit(a.height)
    factor=1000 if R>=3000 else 1
    unit='μm' if factor==1000 else 'nm'
    dist=np.linspace(0,2*a.height,801)
    np.savetxt(out/'simulation-profile.csv',np.c_[dist,profile],delimiter=',',
               header='distance_nm,simulated_relative_height_nm',comments='')
    np.save(out/'simulation-height-nm.npy',z)
    Image.fromarray(mask.astype('uint8')*255).save(out/'mask.png')
    meta = dict(model='SEM contrast simulation v2.1, not measured AFM',demo=a.demo,
                source_sha256=digest(a.input), mask_sha256=digest(a.mask),
                roi=a.roi, scale_px_nm=a.scale, bar_nm=a.bar, width_nm=L,
                window_nm=2*a.height, blend_cells=[-5,7], contrast_bounds=bounds, grid=n, sigma_grid=2.6, baseline_nm=float(np.median(z[~fg])), background_std_nm=float(z[~fg].std()), line_xy_fraction=line.tolist(), target_nm=a.height, profile_peak_nm=float(profile.max()), clipped_pixels=int((abs(z)>R).sum()),
                color_limits_nm=[-R,R], height_range_nm=[float(z.min()),float(z.max())])
    (out/'model.json').write_text(json.dumps(meta,indent=2),encoding='utf8')
    h = (f'Gwyddion Simple Field 1.0\nXRes = {n}\nYRes = {n}\n'
         f'XReal = {L*1e-9}\nYReal = {L*1e-9}\nXYUnits = m\nZUnits = m\n'
         'Title = Simulated relief - not measured AFM\n').encode()
    (out/'simulation.gsf').write_bytes(h+b'\0'*(4-len(h)%4)+(z*1e-9).astype('<f4').tobytes())
    c = mpl.colors.LinearSegmentedColormap.from_list('amber',
        [(0,'black'),(.25,'#600303'),(.4,'#792f01'),(.65,'#cd751c'),
         (.85,'#f7b956'),(1,'#ffefce')],1024)
    plt.rcParams.update({'font.family':['Arial','DejaVu Sans'] if
        any(f.name=='Arial' for f in mpl.font_manager.fontManager.ttflist) else 'DejaVu Sans',
        'font.size':19,'axes.labelpad':24})
    for dim in (2,3):
        fig = plt.figure(figsize=(9.6,2080/300) if dim==2 else (11.6,7.6))
        if dim==2:
            ax = fig.add_axes([56/2880,79/2080,1920/2880,1920/2080])
            ax.imshow(z,cmap=c,vmin=-R,vmax=R,extent=(0,L,0,L),origin='upper')
            ax.set(xticks=[],yticks=[])
            ax.plot([.95*L-a.bar,.95*L],[.0675*L]*2,color='white',lw=8,solid_capstyle='butt')
            ax.text(.95*L-a.bar/2,.104*L,f'{a.bar:g} nm',ha='center',color='white',fontsize=45)
            rect = [2058/2880,79/2080,136/2880,1920/2080]
        else:
            ax = fig.add_axes([-.035,.02,.85,1.01],projection='3d')
            x,y = np.meshgrid(np.linspace(0,L,n),np.linspace(L,0,n))
            dy,dx = np.gradient(z,L/(n-1))
            light = 1+.24*(dx-dy)/np.sqrt(2+2*dx**2+2*dy**2)
            rgb = (c(.5+z/(2*R))[:,:,:3]*light[:,:,None]).clip(0,1)
            ax.plot_surface(x,y,z/factor,facecolors=rgb,rstride=1,cstride=1,
                            shade=False,linewidth=0,antialiased=False)
            t = mpl.ticker.MaxNLocator(4,steps=[1,2,2.5,4,5,10]).tick_values(0,L)
            t = t[(t>=0)&(t<L*.96)]
            ax.set(xlim=(0,L),ylim=(0,L),zlim=(min(-R,z.min())/factor,max(R,z.max())/factor),xticks=t,yticks=t,
                   zticks=np.linspace(-R,R,5)/factor,xlabel='X (nm)',ylabel='Y (nm)')
            ax.set_box_aspect((1,1,.49))
            ax.view_init(37,-56)
            ax.set_proj_type('ortho')
            for axis in (ax.xaxis,ax.yaxis,ax.zaxis):
                axis.set_pane_color((1,1,1,0))
                axis._axinfo['grid']['color']='#dddddd'
            rect = [.845,.2,.023,.6]
        cb = fig.colorbar(plt.cm.ScalarMappable(mpl.colors.Normalize(-R/factor,R/factor),c),
                          cax=fig.add_axes(rect),ticks=np.linspace(-R,R,5)/factor)
        cb.set_label(f'Height ({unit})',labelpad=9)
        if meta['clipped_pixels']: print('Warning: colors saturated outside scale. Inspect model.json.')
        if dim==2:
            cb.ax.tick_params(labelsize=46,length=15,width=2.4,pad=7)
            cb.set_label(f'Height ({unit})',fontsize=54,labelpad=16)
        cb.ax.yaxis.labelpad=16
        fig.set_dpi(300)
        fig.canvas.draw()
        renderer=fig.canvas.get_renderer()
        box=cb.ax.yaxis.label.get_window_extent(renderer)
        gap=box.x0-max(t.get_window_extent(renderer).x1 for t in cb.ax.get_yticklabels())
        assert gap>=65
        w,h=fig.get_size_inches()
        width=max(w,np.ceil(box.x1+64)/300)
        if width>w:
            positions=[(item,item.get_position().bounds) for item in fig.axes]
            fig.set_size_inches(width,h)
            for item,(xx,yy,ww,hh) in positions:
                item.set_position([xx*w/width,yy,ww*w/width,hh])
        print('gap px, margin px',gap,width*300-box.x1)
        fig.savefig(out/f'simulation-{dim}D.png',dpi=300,metadata={'Description':meta['model']})
        if dim==2:
            xy=line.copy()*L
            xy[:,1]=L-xy[:,1]
            ax.annotate('',xy[1],xy[0],arrowprops=dict(arrowstyle='-|>',lw=2,color='cyan',shrinkA=0,shrinkB=0))
            fig.savefig(out/'simulation-line.png',dpi=300,metadata={'Description':meta['model']})
        plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,8),layout='constrained')
    yunit='μm' if factor==1000 and a.height>=5000 else 'nm'
    yf=1000 if yunit=='μm' else 1
    if a.height<1: yf,yunit=.001,'pm'
    xf,xunit=(.001,'pm') if dist[-1]<1 else (1,'nm')
    ax.plot(dist/xf,profile/yf,color='red',lw=2)
    for axis in (ax.xaxis,ax.yaxis):
        axis.set_major_locator(mpl.ticker.MaxNLocator(nbins=7,integer=True,min_n_ticks=1,steps=[1,2,3,4,5,10]))
        axis.set_major_formatter(mpl.ticker.StrMethodFormatter('{x:.0f}'))
    ax.set(xlim=(0,dist[-1]/xf),xlabel=f'Distance ({xunit})',ylabel=f'Relative height ({yunit})')
    ax.set_ylim(min(profile.min(),-.08*a.height)/yf,1.15*a.height/yf)
    fig.savefig(out/'simulation-profile.png',dpi=300,metadata={'Description':meta['model']})
    plt.close(fig)
    print(meta)


if __name__ == '__main__':
    main()
