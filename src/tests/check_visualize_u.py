#!/usr/bin/env python3
"""SP/DP checkpoint extraction, native staggering, stretched grid and XDMF.
Requires NumPy; uses a real VTK reader as an additional check when installed.
"""
from pathlib import Path
import importlib.util
import json
import shutil
import tempfile
import xml.etree.ElementTree as ET
import numpy as np

TOOLS=Path(__file__).resolve().parents[1]/'tools'
spec=importlib.util.spec_from_file_location('visualize_u',TOOLS/'visualize_u.py')
vis=importlib.util.module_from_spec(spec);spec.loader.exec_module(vis)
try:
    import vtk
except ImportError:
    vtk=None

with tempfile.TemporaryDirectory(prefix='cans-visu-u-') as tmp:
    root=Path(tmp);sizes=(11,9,7);nx,ny,nz=sizes;lengths=(8.,6.,3.)
    zf=lengths[2]*(np.arange(nz+1)/nz)**1.7
    zc=.5*(zf[:-1]+zf[1:])
    source=np.arange(nx*ny*nz,dtype=np.float64).reshape((nz,ny,nx))*.01-.5
    for number,(field_width,sim_width,endian) in enumerate([(4,8,'<'),(8,8,'<'),(4,4,'<'),(4,8,'>')]):
        data=root/f'data-{number}';data.mkdir()
        (data/'geometry.out').write_text('11 9 7\n8 6 3\n')
        np.concatenate([np.ones(nz),np.diff(zf),zc,zf[1:]]).astype(f'{endian}f{sim_width}').tofile(data/'grid.bin')
        vis.write_box(data/'ibm_box.vtk',[2.,3.,2.,4.,0.,1.])
        checkpoint=data/'fld_0002000.bin'
        with checkpoint.open('wb') as f:
            for i in range(4):(source+i*10000).astype(f'{endian}f{field_width}').tofile(f)
            np.array([.125,2000],dtype=f'{endian}f{sim_width}').tofile(f)
        original=checkpoint.read_bytes()
        out=root/f'out-{number}'
        info=vis.prepare(data,checkpoint,out,64,endian=endian)
        chosen,strides=vis.sampling(sizes,64,None)
        ix,iy,iz=chosen
        expected=source.astype(f'{endian}f{field_width}')[np.ix_(iz,iy,ix)].astype('<f4')
        actual=np.fromfile(out/'u.bin',dtype='<f4').reshape(expected.shape)
        np.testing.assert_array_equal(actual,expected)
        assert checkpoint.read_bytes()==original
        assert info['field_bytes']==field_width and info['step']==2000 and info['time']==.125
        xml=ET.parse(out/'u.xdmf');axes=xml.findall('.//Geometry/DataItem')
        np.testing.assert_allclose(np.fromstring(axes[0].text,sep=' '),(ix+1)*lengths[0]/nx)
        np.testing.assert_allclose(np.fromstring(axes[1].text,sep=' '),(iy+.5)*lengths[1]/ny)
        np.testing.assert_allclose(np.fromstring(axes[2].text,sep=' '),zc[iz],rtol=1.e-6)
        assert xml.find('.//Attribute/DataItem').text=='u.bin'
        assert vis.box_bounds(out/'ibm_box.vtk')==[2.,3.,2.,4.,0.,1.]
        # Portable relative binary path: move the complete folder before reading.
        moved=root/f'moved-{number}';shutil.move(out,moved)
        if vtk:
            reader=vtk.vtkXdmfReader();reader.SetFileName(str(moved/'u.xdmf'));reader.Update()
            grid=reader.GetOutputDataObject(0)
            assert grid.GetNumberOfPoints()==expected.size
            values=grid.GetPointData().GetArray('u')
            np.testing.assert_allclose(values.GetRange(),[expected.min(),expected.max()])
            assert abs(grid.GetPoint(0)[0]-lengths[0]/nx)<1.e-12
        print('PASS field width / simulation width / endian:',field_width,sim_width,endian)
    selected,stride=vis.sampling((1500,3250,780),8_000_000,None)
    assert np.prod([len(a) for a in selected])<=8_000_000
    assert tuple(a[-1] for a in selected)==(1499,3249,779)
    assert tuple(a[0] for a in selected)==(0,0,0)
    bad=root/'bad.bin';bad.write_bytes(b'bad')
    try:vis.checkpoint_info(bad,sizes,8,'<')
    except ValueError:pass
    else:raise AssertionError('Incomplete checkpoint must be rejected')
print('PASS bounded sampling for production grid and incomplete-file rejection')
