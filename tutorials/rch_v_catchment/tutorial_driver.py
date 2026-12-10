"""Staged RCH V-catchment tutorial using the repository's original builders.

Run from any directory. All model work stays beside this file under work/.
The plot command needs only NumPy and Matplotlib. Other stages use the
same FloPy and pyGSFLOW environment as the repository builders.
"""
from pathlib import Path
import argparse
import ast
import contextlib
import csv
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CASES = ('all_recharge', 'mix')

def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False), encoding='utf-8')

def load(path):
    return json.loads(path.read_text(encoding='utf-8'))

@contextlib.contextmanager
def working_directory(path):
    old = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)

def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

def builder_name(case, usg=False):
    return 'vcatch2_usg.py' if usg and case == 'all_recharge' else 'vcatch2.py'

def prepare(repo, work):
    src = repo / 'tests' / 'v_catchment_2'
    work.mkdir(parents=True, exist_ok=True)
    paths = [Path('vcatch_database.py')]
    for case in CASES:
        paths.extend(Path(case) / f for f in ('vcatch2.py', 'sim_comp.py', 'v_catch_ppt.csv', 'gsflow-usg.exe'))
        paths.extend(Path(case) / 'usg_only' / f for f in (builder_name(case, True), 'v_catch_ppt.csv', 'usg.exe'))
    records = []
    for rel in paths:
        source = repo / 'tests/bin/gsflow-usg.exe' if rel.name == 'gsflow-usg.exe' else src / rel
        target = work / rel
        if not source.is_file():
            raise FileNotFoundError(source)
        if target.exists() and target.read_bytes() != source.read_bytes():
            raise FileExistsError(f'{target} differs from its source. Use a new --work folder.')
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
        records.append({'relative_source':str(source.relative_to(repo)), 'sha256':hashlib.sha256(source.read_bytes()).hexdigest()})
    dump(work / 'source_manifest.json', records)
    print(f'Prepared {len(records)} source files in {work}')

def geometry(work, case):
    import numpy as np
    from flopy.discretization import StructuredGrid
    m = module(work / case / 'vcatch2.py', f'tutorial_{case}')
    grid = StructuredGrid(delr=np.full(m.NCOL, m.DX), delc=np.full(m.NROW, m.DY))
    x, y = grid.xcellcenters, grid.ycellcenters
    dem = m.build_dem(x, y)
    active = np.ones(dem.shape, dtype=int)
    path = m.order_path_upstream_to_downstream(m.build_notch_path(active, x), dem)
    reaches, segments, irunbnd, _ = m.build_sfr2_from_path(dem, path, m.SFR_CONFIG)
    up, down, fraction, to_stream = m.build_d4_cascades_many_to_many(dem, active, irunbnd)
    m.check_fraction_sums(up, fraction, active, tol=m.CASCADE_TOL)
    if len(reaches) != m.NROW or np.any(np.diff([dem[r,c] for r,c in path]) > 0):
        raise ValueError('Stream path is not a descending reach per row')
    # The four-neighbor cascade graph must be acyclic. Terminal stream links use 0.
    indegree = np.zeros(dem.size, dtype=int)
    adjacency = [[] for _ in range(dem.size)]
    for u, d in zip(up, down):
        if d > 0:
            adjacency[int(u)-1].append(int(d)-1)
            indegree[int(d)-1] += 1
    queue = list(np.where(indegree == 0)[0]); seen = 0
    while queue:
        u = queue.pop(); seen += 1
        for d in adjacency[u]:
            indegree[d] -= 1
            if indegree[d] == 0: queue.append(d)
    if seen != dem.size: raise ValueError('Cascade graph contains a cycle')
    values = dict(case=case, nrow=m.NROW, ncol=m.NCOL, dx=m.DX, dy=m.DY,
        lx=m.LX, ly=m.LY, dem=dem.tolist(), x=x.tolist(), y=y.tolist(),
        path=path, up=up.tolist(), down=down.tolist(), fraction=fraction.tolist(),
        to_stream=to_stream.tolist(), precipitation_mm=m.PPT_MM.tolist(),
        width_m=m.SFR_CONFIG['width_m'], cascade_count=len(up),
        channel_x_m=float(x[path[0][0],path[0][1]]), start_date=m.START_DATE)
    dump(work / case / 'geometry.json', values)
    print(f'{case}: {m.NROW} by {m.NCOL}, {len(reaches)} reaches, {len(up)} cascade links, DAG passed')

def is_model_run(statement):
    return (isinstance(statement, ast.Assign) and isinstance(statement.value, ast.Call)
        and isinstance(statement.value.func, ast.Attribute)
        and isinstance(statement.value.func.value, ast.Name)
        and statement.value.func.value.id == 'subprocess'
        and statement.value.func.attr == 'run')

def relative_namefile(folder, usg):
    """Normalize generated file references, preserving units and file options."""
    path=folder/'vcatch2.nam';lines=[]
    output='output-test' if usg else 'output'
    (folder/output).mkdir(exist_ok=True)
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith('#'):
            lines.append(line);continue
        kind,unit,filename=line.split(maxsplit=2)
        tail=''
        for option in (' REPLACE',' OLD',' UNKNOWN'):
            if filename.upper().endswith(option):
                filename=filename[:-len(option)];tail=option;break
        filename=filename.replace('\\','/').rsplit('/',1)[-1].strip('"')
        if kind.upper() in ('LIST','DATA','DATA(BINARY)'):
            filename=output+'/'+filename
        lines.append(f'{kind:<14} {unit:>4} {filename}{tail}')
    path.write_text('\n'.join(lines)+'\n')

def build(work, case, usg):
    folder = work / case / ('usg_only' if usg else '')
    source = folder / builder_name(case, usg)
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    mains = [n for n in tree.body if isinstance(n, ast.If)
        and isinstance(n.test, ast.Compare) and isinstance(n.test.left, ast.Name)
        and n.test.left.id == '__name__']
    if len(mains) != 1: raise ValueError('Expected one main block in the original builder')
    main = mains[0]
    cut = next((i for i,n in enumerate(main.body) if is_model_run(n)), None)
    if cut is None: raise ValueError('Model launch marker changed; inspect the builder before continuing')
    ns = {'__name__':'tutorial_builder', '__file__':str(source)}
    with working_directory(folder):
        exec(compile(ast.Module(body=[n for n in tree.body if n is not main], type_ignores=[]), str(source), 'exec'), ns)
        exec(compile(ast.Module(body=main.body[:cut], type_ignores=[]), str(source), 'exec'), ns)
    relative_namefile(folder, usg)
    params = {}
    if not usg:
        for name in ('carea_max','smidx_coef','smidx_exp','soil2gw_max','ssr2gw_rate',
            'slowcoef_lin','slowcoef_sq','soil_moist_max','grav_lincoef'):
            params[name] = [float(v) for v in ns['params'].get_values(name)]
    dump(folder / 'build_metadata.json', {'start_date':ns['START_DATE'],
        'gage_specs':ns['gage_specs'], 'parameters':params,
        'expected_end_day':float(ns['SP1_PERLEN'] + ns['SP2_PERLEN_DAYS']) if usg else int(ns['NDAYS'])})
    nam = (folder / 'vcatch2.nam').read_text().upper()
    if 'RCH' not in nam or any(line.split() and line.split()[0].startswith('UZF') for line in nam.splitlines()):
        raise ValueError('Tutorial requires RCH and excludes UZF packages')
    if 'SEEPELEV' not in (folder / 'vcatch2.rch').read_text().upper():
        raise ValueError('RCH seepage elevation option was lost')
    print('Build-only completed; no numerical model has run.')

def run(work, case, usg):
    folder = work / case / ('usg_only' if usg else '')
    metadata = load(folder / 'build_metadata.json')
    executable = 'usg.exe' if usg else 'gsflow-usg.exe'
    input_file = 'vcatch2.nam' if usg else 'vcatch2_cont.control'
    # Relative names are intentional. The Fortran argument parser rejects spaces
    # in a fully qualified control/name-file argument even when Python quotes it.
    result = subprocess.run([f'.{os.sep}{executable}', input_file], executable=str(folder/executable), cwd=folder,
        capture_output=True, text=True, errors='replace')
    log = result.stdout + '\n' + result.stderr
    (folder / 'tutorial_run.log').write_text(log, encoding='utf-8')
    if result.returncode or 'normal termination' not in log.lower():
        raise RuntimeError(f'Model did not terminate normally. See {folder / "tutorial_run.log"}')
    helper = module(work / 'vcatch_database.py', 'tutorial_database')
    flows = helper.build_gage_output_df(metadata['gage_specs'], metadata['start_date'], missing='error')
    outlet = flows[flows['gage_name'] == 'outlet']
    end = float(outlet['model_time_days'].max())
    if abs(end - metadata['expected_end_day']) > 1e-6:
        raise ValueError(f'Output stopped at {end}, expected {metadata["expected_end_day"]}')
    flows.to_csv(folder / 'database' / 'streamflow_gage_output.csv', index=False)
    print(f'{case} {"USG-only" if usg else "GSFLOW-USG"}: normal termination, end day {end:g}')

def compare(work, case):
    import pandas as pd
    helper = module(work / 'vcatch_database.py', 'tutorial_database')
    folder = work / case
    gs = pd.read_csv(folder / 'database/streamflow_gage_output.csv')
    usg = pd.read_csv(folder / 'usg_only/database/streamflow_gage_output.csv')
    pairs = helper.build_comparison_df(gs, usg)
    pairs.to_csv(folder / 'database/streamflow_comparison.csv', index=False)
    series = helper.build_comparison_series(folder, pairs)
    series.to_csv(folder / 'database/comparison_series.csv', index=False)
    stats = helper.fit_stats(pairs['usg_only_flow_m3day'], pairs['gsflow_usg_flow_m3day'])
    stats.update(start_day=float(pairs['model_time_days'].min()), end_day=float(pairs['model_time_days'].max()),
        cumulative_usg_m3=float(pairs['usg_only_flow_m3day'].sum()),
        cumulative_gsflow_m3=float(pairs['gsflow_usg_flow_m3day'].sum()),
        available_series=series['variable'].drop_duplicates().tolist())
    dump(folder / 'comparison_metrics.json', stats)
    print(case, stats)

def plot(work, case, stage):
    # Kept separate so a plotting environment can render exported model data
    # without importing FloPy, pandas or pyGSFLOW.
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    g = load(work / case / 'geometry.json') if stage != 'results' else None
    out = work / case / 'figures'; out.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size':11, 'axes.titlesize':13, 'savefig.dpi':180})
    if stage in ('domain','stream','cascades'):
        dem=np.array(g['dem']);x=np.array(g['x']);y=np.array(g['y'])
        fig, ax=plt.subplots(figsize=(7,5.2))
        im=ax.pcolormesh(np.arange(g['ncol']+1)*g['dx'],np.arange(g['nrow']+1)*g['dy'],dem[::-1],
            cmap='terrain',edgecolors='#44444460',linewidth=.2,shading='flat')
        ax.set(xlabel='x (m)',ylabel='y (m)',xlim=(0,g['lx']),ylim=(0,g['ly']),title={'domain':'Domain and 25 m discretization','stream':'Domain with 40 SFR reaches','cascades':'Stream and D4 cascade directions'}[stage]);ax.set_aspect('equal')
        fig.colorbar(im,ax=ax,label='Synthetic elevation (m)')
        if stage != 'domain':
            rc=np.array(g['path']);xs=x[rc[:,0],rc[:,1]];ys=y[rc[:,0],rc[:,1]]
            ax.plot(xs,ys,color='#005ca8',lw=2,label='SFR channel')
            ax.scatter(xs[-1],ys[-1],marker='*',s=130,color='#b52a22',zorder=8,label='Outlet gage')
            ax.legend(fontsize=9,loc='upper right')
        if stage=='cascades':
            u=np.array(g['up'])-1;d=np.array(g['down'])-1;f=np.array(g['fraction']);mask=d>=0
            u,d,f=u[mask],d[mask],f[mask]
            keep=(u//g['ncol']%4==0)&(u%g['ncol']%4==0)
            ax.quiver(x.ravel()[u[keep]],y.ravel()[u[keep]],x.ravel()[d[keep]]-x.ravel()[u[keep]],y.ravel()[d[keep]]-y.ravel()[u[keep]],angles='xy',scale_units='xy',scale=.7,color='#b32319',width=.003)
        name={'domain':'01_domain.png','stream':'02_stream.png','cascades':'03_cascades.png'}[stage]
    elif stage=='section':
        dem=np.array(g['dem']);x=np.array(g['x'])[g['nrow']//2];z=dem[g['nrow']//2]
        fig,axes=plt.subplots(1,2,figsize=(8.4,3.6),sharey=True)
        for i,ax in enumerate(axes):
            ax.fill_between(x,z-5,z,color='#a7cadc',label='5 m aquifer')
            ax.plot(x,z,color='#333333',lw=1)
            if i: ax.fill_between(x,z,z+5,color='#dfc39b',label='5 m upper layer')
            r,c=g['path'][g['nrow']//2]
            ax.scatter([g['x'][r][c]],[z[c]],s=40,color='#005ca8',zorder=5)
            ax.set(xlabel='x (m)',title=('GSFLOW-USG   PRMS and layer 1' if not i else 'USG-T only   layers 1 and 2'))
            ax.legend(fontsize=8,loc='upper center')
        axes[0].set_ylabel('Synthetic elevation (m)');name='04b_section.png'
    elif stage=='forcing':
        fig,ax=plt.subplots(figsize=(7,3.2));ppt=g['precipitation_mm'];ax.bar(np.arange(1,len(ppt)+1),ppt,color='#126b9a')
        ax.set(xlabel='Model day',ylabel='Precipitation (mm/day)',xlim=(0,15),title='One day 1000 mm precipitation pulse');name='04_forcing.png'
    elif stage=='results':
        with (work / case / 'database/comparison_series.csv').open() as f: rows=list(csv.DictReader(f))
        order=('streamflow','surface_storage','unsaturated_storage','groundwater_storage')
        fig,axes=plt.subplots(2,2,figsize=(8.4,6.1));missing=[]
        for ax,var in zip(axes.ravel(),order):
            part=[r for r in rows if r['variable']==var and float(r['model_time_days'])<=100]
            if not part:
                ax.text(.5,.5,'Output unavailable',ha='center',transform=ax.transAxes);missing.append(var);continue
            t=[float(r['model_time_days']) for r in part]
            ax.plot(t,[float(r['usg_only']) for r in part],label='USG-T only',color='#126b9a')
            ax.plot(t,[float(r['gsflow_usg']) for r in part],label='GSFLOW-USG',color='#d35e18',linestyle='--')
            ax.set(xlabel='Model day',ylabel=part[0]['unit'],title=part[0]['variable_label']);ax.grid(alpha=.2)
        axes[0,0].legend(fontsize=9);fig.suptitle(case+'   New run comparison');name='05_results.png'
        if missing: print('Missing comparison series:', ', '.join(missing))
    else: raise ValueError(stage)
    fig.tight_layout();fig.savefig(out/name);plt.close(fig);print(out/name)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=('prepare','domain','stream','cascades','forcing','section','build','run','compare','results','plot'))
    parser.add_argument('--case',choices=CASES,default='all_recharge')
    parser.add_argument('--variant',choices=('coupled','usg'),default='coupled')
    parser.add_argument('--repo',type=Path,default=HERE.parents[1])
    parser.add_argument('--work',type=Path,default=HERE/'work/v_catchment_2')
    parser.add_argument('--plot-python',type=Path,default=Path(sys.executable))
    parser.add_argument('--figure',choices=('domain','stream','cascades','forcing','section','results'),default='domain')
    args=parser.parse_args();work=args.work.resolve()
    if args.stage=='prepare': prepare(args.repo.resolve(),work)
    elif args.stage=='build': build(work,args.case,args.variant=='usg')
    elif args.stage=='run': run(work,args.case,args.variant=='usg')
    elif args.stage=='compare': compare(work,args.case)
    elif args.stage=='plot': plot(work,args.case,args.figure)
    else:
        if args.stage in ('domain','stream','cascades','forcing','section'): geometry(work,args.case)
        try:
            subprocess.run([str(args.plot_python),str(Path(__file__).resolve()),'plot','--case',args.case,'--work',str(work),'--figure',args.stage],check=True,timeout=60)
        except subprocess.TimeoutExpired as exc:
            raise RuntimeError('Plotting timed out. Test NumPy linear algebra and use --plot-python with a working plotting interpreter.') from exc

if __name__=='__main__': main()
