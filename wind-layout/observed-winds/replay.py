"""Replay paired offshore wind measurements on three fixed Case 4 layouts."""
import calendar
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ARCHIVE = ROOT / 'wind-layout-audit/archive'
PACKAGED = (HERE/'inputs').is_dir()
FILES = {
    'DEBO': (ARCHIVE / 'results/optimization-results/debo.yaml', 'bcb8b1686171f897d46ee9657bba177ebfcf3cc63fc7f79ad0477b47e051f019'),
    'nominal': (ROOT / 'wind-layout/third-region-0.json','2e32180de5c90f8bff6d9c89487ac1d86b27d2ec7a7364f6825908ec2dba15c7'),
    'all_bearing': (ROOT / 'wind-direction-design/fine_frozen.json','6ee01842d51ebeaab3ad8de593e32059badb8ced2a506063f7d4a91210f9f6c7')}
if PACKAGED:
    FILES = {k:(HERE/'inputs'/n,FILES[k][1]) for k,n in [('DEBO','debo.yaml'),('nominal','nominal.json'),('all_bearing','all_bearing.json')]}


def load():
    layouts = []
    for path, checksum in FILES.values():
        data = path.read_bytes()
        normalized=hashlib.sha256(data.replace(b'\r\n',b'\n')).hexdigest()
        if path.suffix=='.yaml':
            assert normalized=='fab704ba71aedebc79f91e5341cada67ef3fd4bff7a0ebea04c8ed47846d3c99'
        else:
            assert normalized == checksum
        positions = (yaml.safe_load(data)['definitions']['position']['items'] if path.suffix == '.yaml' else json.loads(data))
        layouts.append(np.asarray(positions, dtype=float))
    return layouts


def remaining_speed(xy, bearing):
    angle = np.deg2rad(bearing-270.)
    c,s = np.cos(angle),np.sin(angle)
    along = xy[:,0]*c-xy[:,1]*s
    cross = xy[:,0]*s+xy[:,1]*c
    dx = along[:,None]-along
    dy = cross[:,None]-cross
    sigma = 0.0324555 * np.maximum(dx,0) + 198/np.sqrt(8)
    deficit = np.where(dx > 0,(1-np.sqrt(1-(8/9)*198**2/(8*sigma**2)))*np.exp(-.5*(dy/sigma)**2),0.)
    return 1-np.sqrt(np.sum(deficit**2,axis=1))


def farm_power(v, fraction):
    x = np.atleast_1d(v)[:,None] * fraction
    curve = np.where(x < 25, np.clip((x-4)/7,0,1)**3, 0.)
    return 10*curve.sum(axis=1)


def compare_reference(layouts):
    path = ARCHIVE / 'src/physics-models/provided_model.py'
    if PACKAGED:
        from urllib.request import urlopen
        path=HERE/'inputs/reference_model.py'
        if not path.exists():
            url='https://raw.githubusercontent.com/jaredthomas68/thomas2022-8-opt-algs-wflop/41d7290b8cc9bf3d90b25d844312f4790037806d/src/physics-models/provided_model.py'
            with urlopen(url,timeout=30) as response: path.write_bytes(response.read())
    assert hashlib.sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()=='0070928822b12aac25459c5ede8189f0e5e497f281c351c0d3b9eda4d656fbc4'
    spec=importlib.util.spec_from_file_location('official',path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    err=0.
    for xy in layouts:
        for d,v in [(0.,0.),(10.,8.4),(207.25,10.9),(217.,24.9),(359.,26.)]:
            frame=mod.WindFrame(xy,d)
            ref=mod.DirPower(frame,mod.GaussianWake(frame,198.),v,4.,25.,11.,1e7)/1e6
            err=max(err,abs(ref-farm_power(v,remaining_speed(xy,d))[0]))
    assert err < 1e-8,err
    return float(err)


def evaluate(layouts, year, direction, speed, known, scales, offsets, counts, outputs, quality):
    for offset in offsets:
        for alpha,scale in scales:
            power=np.zeros((3,len(speed)))
            for d in np.unique(direction[known]):
                select=known & (direction==d)
                velocities, inverse=np.unique(speed[select]*scale, return_inverse=True)
                for i,xy in enumerate(layouts):
                    power[i,select]=farm_power(velocities,remaining_speed(xy,float(d)+offset))[inverse]
            for yr in np.unique(year):
                keep=(year==yr)&known
                e=power[:,keep].mean(axis=1)*8760
                outputs.append(dict(year=int(yr),quality=quality,alpha=alpha,scale=scale,offset_deg=offset,
                    n=int(keep.sum()),DEBO_MWh=float(e[0]),nominal_gain=float(e[1]-e[0]),
                    all_bearing_gain=float(e[2]-e[0])))


def run_euro(layouts):
    archive=HERE/'potwind_321_2011.zip'
    if not archive.exists():
        from urllib.request import urlopen
        with urlopen('https://cdn.knmi.nl/knmi/asc/klimatologie/onderzoeksgegevens/potentiele_wind/potwind_321_2011.zip',timeout=30) as response: archive.write_bytes(response.read())
    if hashlib.sha256(archive.read_bytes()).hexdigest()!='479ba6fe40c42e46443ac4752ac7550a2d747d247864e452f3d36f4f972d3c12':
        raise ValueError('KNMI decade archive has changed since the audit.')
    z=ZipFile(archive)
    rows=np.array([list(map(int,l.split(','))) for l in z.read(z.namelist()[0]).decode().splitlines() if l[:1].isdigit()])
    date,hour,d,qd,s,qs=rows.T
    year=date//10000
    assert len(set(zip(date.tolist(),hour.tolist())))==len(rows)
    counts=[]
    out=[]
    for y in range(2011,2021):
        ix=year==y
        assert ix.sum()==24*(365+calendar.isleap(y))
        counts.append(dict(year=y,expected_hours=int(ix.sum()),missing=int((ix&((d<0)|(s<0))).sum()),
            calm_code_zero_speed=int((ix&(d==0)&(s==0)).sum()),calm_code_nonzero_speed=int((ix&(d==0)&(s>0)).sum()),
            variable_direction=int((ix&(d==990)).sum()),quality_zero_pair=int((ix&(qd==0)&(qs==0)).sum())))
    # 0 is calm, 360 is north; never interpret code 0 with nonzero speed as north.
    # Direction is immaterial for a known zero speed, including two variable-direction cases.
    known = (s>=0)&(((d>0)&(d<=360))|((s==0)&(d>=0)))
    scales = [(alpha,(119/10)**alpha) for alpha in (0.,.06,.10,.14,.20)]
    for quality,mask in [('all_nonmissing',known),('quality_zero',known&(qd==0)&(qs==0))]:
        evaluate(layouts,year,d,np.maximum(s,0)/10.,mask,scales,(-5,0,5),counts,out,quality)
    return counts,out


if __name__=='__main__':
    layouts=load()
    err=compare_reference(layouts)
    counts,out=run_euro(layouts)
    for data,name in [(counts,'euro_counts'),(out,'euro_years')]:
        with (HERE/(name+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
    print('Max official check error MW',err)
    for alpha in (0.,.06,.1,.14,.20):
        vals=[r for r in out if r['alpha']==alpha and r['offset_deg']==0 and r['quality']=='all_nonmissing']
        print('alpha',alpha,'hour weighted MWh/8760h gains',[(k,round(np.average([r[k] for r in vals],weights=[r['n'] for r in vals]),1),[round(r[k]) for r in vals]) for k in ('nominal_gain','all_bearing_gain')])
