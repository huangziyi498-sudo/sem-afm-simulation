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
        return z, 80., [0, 1]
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
    return z, n*a.scale[1]/a.scale[0], [float(lo),float(hi)]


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
    a = p.parse_args()
    z, L, bounds = field(a,p)
    if not 0 < a.bar <= L*.55:
        p.error("Choose a positive --bar no longer than 55% of field width")
    out = a.out
    if out.exists() and any(out.iterdir()):
        p.error("Use a fresh output folder")
    out.mkdir(parents=True,exist_ok=True)
    n = 321
    z = np.asarray(Image.fromarray(z.astype('f')).resize((n,n),Image.Resampling.BILINEAR))
    kernel = np.exp(-.5*(np.arange(-9,10)/2.6)**2)
    for axis in (0,1):
        z = np.apply_along_axis(lambda r: np.convolve(
            np.pad(r,9,mode='edge'),kernel/kernel.sum(),'valid'),axis,z)
    z = 16+24*z
    meta = dict(model='SEM contrast simulation v1, not measured AFM',demo=a.demo,
                source_sha256=digest(a.input), mask_sha256=digest(a.mask),
                roi=a.roi, scale_px_nm=a.scale, bar_nm=a.bar, width_nm=L,
                contrast_bounds=bounds, grid=n, sigma_grid=2.6, baseline_nm=16,
                color_limits_nm=[0,40], height_range_nm=[float(z.min()),float(z.max())])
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
        fig = plt.figure(figsize=(9.6,6.94) if dim==2 else (11.6,7.6))
        if dim==2:
            ax = fig.add_axes([.02,.054,.66,.913])
            ax.imshow(z,cmap=c,vmin=0,vmax=40,extent=(0,L,0,L),origin='upper')
            ax.set(xticks=[],yticks=[])
            ax.plot([.95*L-a.bar,.95*L],[.068*L]*2,color='white',lw=4,solid_capstyle='butt')
            ax.text(.95*L-a.bar/2,.09*L,f'{a.bar:g} nm',ha='center',color='white',fontsize=21)
            rect = [.71,.054,.043,.913]
        else:
            ax = fig.add_axes([-.035,.02,.85,1.01],projection='3d')
            x,y = np.meshgrid(np.linspace(0,L,n),np.linspace(L,0,n))
            dy,dx = np.gradient(z,L/(n-1))
            light = 1+.41*(dx-dy)/np.sqrt(2+2*dx**2+2*dy**2)
            rgb = (c(z/40)[:,:,:3]*light[:,:,None]).clip(0,1)
            ax.plot_surface(x,y,z,facecolors=rgb,rstride=1,cstride=1,
                            shade=False,linewidth=0,antialiased=False)
            t = mpl.ticker.MaxNLocator(4,steps=[1,2,2.5,4,5,10]).tick_values(0,L)
            t = t[(t>=0)&(t<L*.96)]
            ax.set(xlim=(0,L),ylim=(0,L),zlim=(0,40),xticks=t,yticks=t,
                   zticks=range(0,41,10),xlabel='X (nm)',ylabel='Y (nm)')
            ax.set_box_aspect((1,1,.49))
            ax.view_init(37,-56)
            ax.set_proj_type('ortho')
            for axis in (ax.xaxis,ax.yaxis,ax.zaxis):
                axis.set_pane_color((1,1,1,0))
                axis._axinfo['grid']['color']='#dddddd'
            rect = [.845,.2,.023,.6]
        cb = fig.colorbar(plt.cm.ScalarMappable(mpl.colors.Normalize(0,40),c),
                          cax=fig.add_axes(rect),ticks=range(0,41,10))
        cb.set_label('Height (nm)',labelpad=9)
        fig.text(.02,.012,'SIMULATION',fontsize=10,color='#666666')
        fig.savefig(out/f'simulation-{dim}D.png',dpi=300,metadata={'Description':meta['model']})
        plt.close(fig)


if __name__ == '__main__':
    main()
