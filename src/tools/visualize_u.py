#!/usr/bin/env python3
"""Prepare a portable ParaView view of u and the IBM box from a CaNS checkpoint.

Run from the simulation directory:
  python3 /path/src_ibm/tools/visualize_u.py --checkpoint data/fld_0002000.bin

Only NumPy is required. The first field of a grouped MPI-IO checkpoint is u.
SP/DP field storage is detected from file size; grid.bin determines the precision
of the simulation metadata. Only sampled rows are copied, one Z plane at a time.
"""
from pathlib import Path
import argparse
import json
import math
import sys
import xml.etree.ElementTree as ET

import numpy as np


def geometry(path):
    words=path.read_text().split()
    if len(words)!=6:raise ValueError(f'{path}: expected three grid sizes and three domain lengths')
    sizes=tuple(int(x) for x in words[:3])
    lengths=tuple(float(x.replace('D','E').replace('d','e')) for x in words[3:])
    if any(n<2 for n in sizes) or not np.isfinite(lengths).all() or min(lengths)<=0:
        raise ValueError('Grid dimensions must be >=2 and domain lengths finite and positive')
    return sizes,lengths


def vertical_grid(data,nz,lz,endian):
    path=data/'grid.bin'
    if path.exists():
        width=path.stat().st_size//(4*nz)
        if width not in (4,8) or path.stat().st_size!=4*nz*width:
            raise ValueError(f'{path}: unexpected size, expected four arrays of ng(3) reals')
        values=np.fromfile(path,dtype=f'{endian}f{width}')
        z=values[2*nz:3*nz].astype(np.float64)
    else:
        path=data/'grid.out'
        values=np.loadtxt(path)
        if values.shape!=(nz+2,5):raise ValueError(f'{path}: expected ng(3)+2 rows and five columns')
        z=values[1:nz+1,2]
        width=None
    if not np.isfinite(z).all() or np.any(np.diff(z)<=0) or z[0]<=0 or z[-1]>=lz:
        raise ValueError('Invalid Z centres; check geometry.out, grid files and --endian')
    return z,width


def indices(n,stride):
    return np.unique(np.r_[np.arange(0,n,stride,dtype=np.int64),n-1])


def sampling(sizes,max_points,stride):
    if stride is not None:
        if min(stride)<1:raise ValueError('--stride values must be positive')
        return tuple(indices(n,s) for n,s in zip(sizes,stride)),tuple(stride)
    if max_points<8:raise ValueError('--max-points must be at least 8')
    scale=max(1,math.ceil((math.prod(sizes)/max_points)**(1/3)))
    stride=[scale]*3
    selected=[indices(n,s) for n,s in zip(sizes,stride)]
    while math.prod(map(len,selected))>max_points:
        axis=max(range(3),key=lambda d:len(selected[d]))
        stride[axis]+=1;selected[axis]=indices(sizes[axis],stride[axis])
    return tuple(selected),tuple(stride)


def checkpoint_info(path,sizes,simulation_bytes,endian):
    total=math.prod(sizes)
    candidates=[]
    for metadata_bytes in ([simulation_bytes] if simulation_bytes else [8,4]):
        for field_bytes in (4,8):
            if path.stat().st_size==4*total*field_bytes+2*metadata_bytes:
                candidates.append((field_bytes,metadata_bytes))
    if len(candidates)!=1:
        raise ValueError(f'{path}: expected a completed grouped binary checkpoint with u,v,w,p, no scalars. '
                         'A visualization vex_fld file, separate component, incomplete file or different grid cannot be used.')
    field_bytes,metadata_bytes=candidates[0]
    with path.open('rb') as f:
        f.seek(-2*metadata_bytes,2)
        time,step=np.frombuffer(f.read(),dtype=f'{endian}f{metadata_bytes}')
    if not np.isfinite([time,step]).all() or step<0 or abs(step-round(float(step)))>1.e-3:
        raise ValueError('Invalid checkpoint metadata; check --endian and input file')
    return field_bytes,float(time),int(round(float(step)))


def write_box(path,bounds):
    xmin,xmax,ymin,ymax,zmin,zmax=bounds
    points=[(xmin,ymin,zmin),(xmax,ymin,zmin),(xmax,ymax,zmin),(xmin,ymax,zmin),
            (xmin,ymin,zmax),(xmax,ymin,zmax),(xmax,ymax,zmax),(xmin,ymax,zmax)]
    text=['# vtk DataFile Version 3.0','IBM box','ASCII','DATASET POLYDATA','POINTS 8 double']
    text+=[' '.join(f'{v:.17g}' for v in point) for point in points]
    text+=['POLYGONS 6 30','4 0 3 2 1','4 4 5 6 7','4 0 1 5 4','4 1 2 6 5','4 2 3 7 6','4 3 0 4 7']
    path.write_text('\n'.join(text)+'\n')


def box_bounds(path):
    words=path.read_text().split()
    start=words.index('POINTS')
    count=int(words[start+1])
    points=np.array([float(v) for v in words[start+3:start+3+3*count]]).reshape((-1,3))
    if count!=8 or not np.isfinite(points).all():raise ValueError('Expected an eight-vertex IBM box VTK file')
    low=points.min(axis=0);high=points.max(axis=0)
    if np.any(high<=low):raise ValueError('Invalid IBM box extent')
    return [float(v) for pair in zip(low,high) for v in pair]


def write_xdmf(path,axes,time):
    x,y,z=axes
    root=ET.Element('Xdmf',Version='2.0')
    domain=ET.SubElement(root,'Domain')
    grid=ET.SubElement(domain,'Grid',Name='u_native_staggered_grid',GridType='Uniform')
    ET.SubElement(grid,'Time',Value=f'{time:.17g}')
    dims=f'{len(z)} {len(y)} {len(x)}'
    ET.SubElement(grid,'Topology',TopologyType='3DRectMesh',Dimensions=dims)
    geo=ET.SubElement(grid,'Geometry',GeometryType='VXVYVZ')
    for axis in axes:
        item=ET.SubElement(geo,'DataItem',Dimensions=str(len(axis)),NumberType='Float',Precision='8',Format='XML')
        item.text='\n'+' '.join(f'{v:.17g}' for v in axis)+'\n'
    attr=ET.SubElement(grid,'Attribute',Name='u',AttributeType='Scalar',Center='Node')
    item=ET.SubElement(attr,'DataItem',Dimensions=dims,NumberType='Float',Precision='4',
                       Format='Binary',Endian='Little',Seek='0')
    item.text='u.bin'
    ET.indent(root)
    ET.ElementTree(root).write(path,encoding='utf-8',xml_declaration=True)


def prepare(data,checkpoint,output,max_points=8_000_000,stride=None,endian='<',box=None):
    data=Path(data).resolve();checkpoint=Path(checkpoint).resolve();output=Path(output).resolve()
    sizes,lengths=geometry(data/'geometry.out')
    z,sim_bytes=vertical_grid(data,sizes[2],lengths[2],endian)
    width,time,step=checkpoint_info(checkpoint,sizes,sim_bytes,endian)
    selected,stride=sampling(sizes,max_points,stride)
    ix,iy,iz=selected;nx,ny,nz=sizes;lx,ly,lz=lengths
    if box is None:
        source_box=data/'ibm_box.vtk'
        if not source_box.is_file():raise ValueError('Missing data/ibm_box.vtk; supply --box XMIN XMAX YMIN YMAX ZMIN ZMAX')
        box=box_bounds(source_box)
    if len(box)!=6 or not np.isfinite(box).all() or any(box[2*d]>=box[2*d+1] for d in range(3)):
        raise ValueError('Invalid --box bounds')
    if any(box[2*d]<0 or box[2*d+1]>lengths[d] for d in range(3)):
        raise ValueError('IBM box is outside the physical domain')
    output.mkdir(parents=True,exist_ok=True)
    if (output/'u.bin').resolve()==checkpoint:raise ValueError('Output would overwrite checkpoint')
    npoints=len(ix)*len(iy)*len(iz)
    print(f'Checkpoint: {checkpoint}\nStep {step}, time {time:.9g}; field precision: {8*width} bits',flush=True)
    print(f'Grid {nx} x {ny} x {nz}; sample strides {stride} -> {len(ix)} x {len(iy)} x {len(iz)} '
          f'({npoints:,} points; {npoints*4/2**20:.1f} MiB)',flush=True)
    # Fortran ordering: X contiguous, then Y, then Z. Only the leading u field
    # is mapped. Its SP/DP representation is independent of grid/metadata RP.
    raw=np.memmap(checkpoint,mode='r',dtype=f'{endian}f{width}',shape=(nz,ny,nx),order='C')
    smallest=float('inf');largest=-float('inf')
    tmp=output/'u.bin.tmp'
    try:
        with tmp.open('wb') as f:
            for k in iz:
                plane=np.asarray(raw[int(k)][np.ix_(iy,ix)],dtype='<f4')
                if not np.isfinite(plane).all():raise ValueError(f'Non-finite u at sampled Z index {k+1}')
                smallest=min(smallest,float(plane.min()));largest=max(largest,float(plane.max()))
                plane.tofile(f)
        tmp.replace(output/'u.bin')
    finally:
        del raw
        tmp.unlink(missing_ok=True)
    # u(i,j,k) is at (xf(i),yc(j),zc(k)), not at cell-centred X.
    axes=((ix+1)*lx/nx,(iy+.5)*ly/ny,z[iz])
    write_xdmf(output/'u.xdmf',axes,time)
    write_box(output/'ibm_box.vtk',box)
    manifest=dict(checkpoint=str(checkpoint),step=step,time=time,source_shape=list(sizes),
                  shape=[len(ix),len(iy),len(iz)],stride=list(stride),field_bytes=width,
                  lengths=list(lengths),box=list(box),u_range=[smallest,largest],
                  coordinates='native u: xf, yc, zc; no cell-centre interpolation')
    (output/'view.json').write_text(json.dumps(manifest,indent=2)+'\n')
    (output/'view_u.py').write_text(PARAVIEW_SCRIPT)
    (output/'README.txt').write_text('''This folder is portable: copy its complete contents to your workstation.
Only u is exported; checkpoint and simulation data are unchanged.
The original stretched Z coordinates are retained. Data is point-sampled, not averaged.

Option 1: open u.xdmf and ibm_box.vtk in ParaView, then Apply/Show each.
Option 2: from this folder, run pvpython view_u.py --no-render
          then open u_scene.pvsm with ParaView (File > Load State).
Option 3: pvpython view_u.py --screenshot u_cube.png
          (requires a functioning render/offscreen backend).

In the ParaView Python shell, run the following, replacing the path:
p = '/absolute/path/to/view_u.py'
exec(compile(open(p).read(), p, 'exec'), {'__file__': p, '__name__': '__main__'})

The automatic scene uses a translucent volume, a centre-Y slice, a domain
outline and an opaque solid box. Volume rendering resamples the exported
rectilinear grid to an image for display only. For native-grid slices use
--mode slices. --resolution 256 controls the longest rendering dimension.
''')
    print(f'Created {output}/u.xdmf, ibm_box.vtk and view_u.py\nSampled u range: [{smallest:.6g}, {largest:.6g}]',flush=True)
    print('Copy the complete folder for viewing. No ParaView dependency is required to prepare it.')
    return manifest


# Embedded to keep the preparation script standalone on the cluster.
PARAVIEW_SCRIPT = r'''#!/usr/bin/env pvpython
"""Open the prepared u volume and IBM box in ParaView.
Run with pvpython or execute this file in the ParaView Python shell.
"""
from pathlib import Path
import argparse
import json
from paraview.simple import (OpenDataFile,GetActiveViewOrCreate,Show,ColorBy,
                            GetColorTransferFunction,GetOpacityTransferFunction,
                            ResampleToImage,Slice,Outline,GetScalarBar,Text,
                            Render,SaveState,SaveScreenshot,Interact)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=Path(globals().get('__file__','view_u.py')).resolve().parent)
    parser.add_argument('--mode',choices=['volume','slices'],default='volume')
    parser.add_argument('--resolution',type=int,default=256)
    parser.add_argument('--screenshot',type=Path)
    parser.add_argument('--no-render',action='store_true',help='Skip explicit drawing; ParaView may still need a graphics context')
    parser.add_argument('--interactive',action='store_true',help='Keep a pvpython render window open')
    args,_=parser.parse_known_args()
    if args.resolution<8 or args.resolution>1024:parser.error('--resolution must be between 8 and 1024')
    folder=args.directory.resolve()
    info=json.loads((folder/'view.json').read_text())
    field=OpenDataFile(str(folder/'u.xdmf'));field.UpdatePipeline()
    solid=OpenDataFile(str(folder/'ibm_box.vtk'));solid.UpdatePipeline()
    view=GetActiveViewOrCreate('RenderView')
    view.ViewSize=[1500,1000]
    if hasattr(view,'UseColorPaletteForBackground'):view.UseColorPaletteForBackground=0
    view.Background=[1.,1.,1.]
    view.OrientationAxesVisibility=1
    lx,ly,lz=info['lengths']
    low,high=info['u_range']
    if high<=low:high=low+max(1.,abs(low)*.01)
    lut=GetColorTransferFunction('u');lut.ApplyPreset('Cool to Warm (Extended)',True)
    lut.RescaleTransferFunction(low,high)
    opacity=GetOpacityTransferFunction('u')
    opacity.Points=[low,0.,.5,0.,high,.04,.5,0.]
    if args.mode=='volume':
        volume=ResampleToImage(Input=field)
        volume.UseInputBounds=1
        longest=max(lx,ly,lz)
        volume.SamplingDimensions=[max(8,int(args.resolution*v/longest)) for v in (lx,ly,lz)]
        volume.UpdatePipeline()
        display=Show(volume,view);display.Representation='Volume'
        ColorBy(display,('POINTS','u'))
        display.LookupTable=lut;display.ScalarOpacityFunction=opacity
        display.ScalarOpacityUnitDistance=max(lx,ly,lz)/10.
    middle_y=.5*(info['box'][2]+info['box'][3])
    middle_z=.5*(info['box'][4]+info['box'][5])
    for normal,origin in ([([0.,1.,0.],[lx*.5,middle_y,lz*.5])] if args.mode=='volume' else
                          [([0.,1.,0.],[lx*.5,middle_y,lz*.5]),([0.,0.,1.],[lx*.5,ly*.5,middle_z])]):
        cut=Slice(Input=field)
        cut.SliceType='Plane';cut.SliceType.Normal=normal;cut.SliceType.Origin=origin
        cut.UpdatePipeline()
        display=Show(cut,view);display.Representation='Surface'
        ColorBy(display,('POINTS','u'));display.LookupTable=lut
        display.Opacity=.65 if args.mode=='volume' else 1.
    box=Show(solid,view);box.Representation='Surface With Edges'
    box.ColorArrayName=['POINTS','']
    box.DiffuseColor=[.7,.72,.75];box.AmbientColor=[.7,.72,.75];box.Ambient=.3
    box.EdgeColor=[.08,.08,.08];box.Opacity=1.
    outline=Show(Outline(Input=field),view);outline.DiffuseColor=[.25,.25,.25]
    display.SetScalarBarVisibility(view,True)
    bar=GetScalarBar(lut,view);bar.Title='u';bar.ComponentTitle=''
    bar.TitleColor=[.1,.1,.1];bar.LabelColor=[.1,.1,.1]
    label=Text();label.Text=f"u | step {info['step']} | t = {info['time']:.6g}"
    annotation=Show(label,view);annotation.Color=[.1,.1,.1];annotation.FontSize=16
    view.CameraPosition=[1.6*lx,-1.2*ly,1.5*lz]
    view.CameraFocalPoint=[.5*lx,.5*ly,.3*lz]
    view.CameraViewUp=[0.,0.,1.]
    # paraview.simple.ResetCamera also calls Render, even in --no-render mode.
    view.ResetCamera()
    SaveState(str(folder/'u_scene.pvsm'))
    print('ParaView state:',folder/'u_scene.pvsm')
    if not args.no_render:Render(view)
    if args.screenshot:
        if args.no_render:parser.error('--screenshot requires rendering; remove --no-render')
        SaveScreenshot(str(args.screenshot.resolve()),view,ImageResolution=[1500,1000])
        print('Screenshot:',args.screenshot.resolve())
    if args.interactive:Interact(view)

if __name__=='__main__':main()
'''


def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--data-dir',type=Path,default=Path('data'))
    parser.add_argument('--checkpoint',type=Path,help='Grouped .bin checkpoint; default: DATA_DIR/fld.bin')
    parser.add_argument('--output',type=Path,default=Path('visu_u'))
    parser.add_argument('--max-points',type=int,default=8_000_000)
    parser.add_argument('--stride',type=int,nargs=3,metavar=('SX','SY','SZ'),help='Explicit strides override --max-points; 1 1 1 keeps all data')
    parser.add_argument('--endian',choices=['little','big'],default='little')
    parser.add_argument('--box',type=float,nargs=6,metavar=('XMIN','XMAX','YMIN','YMAX','ZMIN','ZMAX'))
    args=parser.parse_args()
    try:
        prepare(args.data_dir,args.checkpoint or args.data_dir/'fld.bin',args.output,args.max_points,
                args.stride,'<' if args.endian=='little' else '>',args.box)
    except (ValueError,OSError) as exc:
        parser.exit(1,f'ERROR: {exc}\n')

if __name__=='__main__':main()
