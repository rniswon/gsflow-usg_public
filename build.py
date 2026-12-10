import os
import shutil
import subprocess
import sys

root = os.path.dirname(os.path.abspath(__file__))
compiler_name = sys.argv[1] if len(sys.argv) > 1 else "gfortran"
if compiler_name not in {"gfortran", "ifx"}:
    sys.exit("Usage: python build.py [gfortran|ifx]")
bundled_gfortran = os.path.join(root, "tools", "gfortran", "mingw64", "bin", "gfortran.exe")
if compiler_name == "gfortran" and os.name == "nt" and os.path.isfile(bundled_gfortran):
    compiler = bundled_gfortran
    os.environ["PATH"] = os.path.dirname(compiler) + os.pathsep + os.environ.get("PATH", "")
else:
    compiler = shutil.which(compiler_name)
if not compiler:
    sys.exit(
        f"{compiler_name} was not found. For portable Windows builds, copy the "
        "complete toolchain to tools/gfortran/mingw64, or install the compiler "
        "and add its bin directory to PATH."
    )
print(f"Using compiler: {compiler}", flush=True)
include_flags = [
    "-I" + os.path.join(root, "source"),
    "-I" + os.path.join(root, "source", "prms"),
    "-I" + os.path.join(root, "source", "gsflow"),
]
if compiler_name == "gfortran":
    compile_flags = [
        "-O2",
        "-fbacktrace",
        "-ffpe-summary=overflow",
        "-fdec",
    ] + include_flags
else:
    # ifx needs the module directory on the search path. Objects are
    # compiled in build/ifx. Windows wants /module:path (one token);
    # Linux accepts -module dir as two tokens.
    if sys.platform.startswith("win"):
        module_flag = ["-module:."]
    else:
        module_flag = ["-module", "."]
    compile_flags = ["-O2", "-traceback"] + module_flag + include_flags
    if os.name == "nt":
        compile_flags += ["/MT"]
    # Link only needs the object list; -module and -I confuse the linker.
    link_flags = ["-O2", "-traceback"]
    if os.name == "nt":
        link_flags += ["/MT"]
if compiler_name == "gfortran":
    link_flags = ["-O2", "-fbacktrace", "-ffpe-summary=overflow", "-fdec"]
    if os.name == "nt":
        link_flags += ["-static", "-static-libgcc", "-static-libgfortran"]

files = [
    r'array_movers.f90',
    r'prms/prms_constants.f90',
    r'prms/c_read_parameter_file.f90',
    r'prms/c_mmf_utils.f90',
    r'gsflow/gsflow_module.f90',
    r'gsflow/gsfgravhead.f90',
    r'prms/c_utils_prms.f90',
    r'prms/basin.f90',
    r'prms/climateflow.f90',
    r'prms/c_read_control_file.f90',
    r'prms/water_use_read.f90',
    r'prms/obs.f90',
    r'prms/c_prms_time.f90',
    r'prms/intcp.f90',
    r'prms/soltab.f90',
    r'prms/climate_hru.f90',
    r'prms/snowcomp.f90',
    r'prms/cascade.f90',
    r'prms/srunoff.f90',
    r'prms/gwflow.f90',
    r'prms/soilzone.f90',
    r'prms/glacr_melt.f90',
    r'prms/routing.f90',
    r'prms/muskingum_lake.f90',
    r'prms/basin_sum.f90',
    r'prms/basin_summary.f90',
    r'prms/c_read_data_file.f90',
    r'prms/ccsolrad.f90',
    r'gmodules.f',
    r'sparse.f',
    r'cln2basu1.f',
    r'cln2props1.f',
    r'prms/ddsolrad.f90',
    r'density.f',
    r'disu2gncb1.f',
    r'disu2gncn1.f',
    r'gwf2dpf1u1.f',
    r'dpt2aw_adsorb.f',
    r'prms/potet_pt.f90',
    r'prms/potet_hamon.f90',
    r'prms/potet_hs.f90',
    r'prms/potet_jh.f90',
    r'prms/potet_pm.f90',
    r'prms/transp_frost.f90',
    r'prms/transp_tindex.f90',
    r'prms/dynamic_param_read.f90',
    r'prms/soilzone_ag.f90',
    r'prms/dynamic_soil_param_read.f90',
    r'prms/frost_date.f90',
    r'gwf2QRT8u.f',
    r'gwf2rch8u1.f',
    r'gwf2evt8u1.f',
    r'gwf2fhb7u1.f',
    r'glo2basu1.f',
    r'xmdlib_2.f',
    r'xmd.f',
    r'pcgu7.f',
    r'ims_shim.f90',
    r'ims8reordering.f90',
    r'ims8misc.f90',
    r'ims8base.f90',
    r'ims8linear.f90',
    r'ims7wrap.f90',
    r'ilut.f90',
    r'blas1_d.f90',
    r'sparsekit.f90',
    r'rcm.f90',
    r'gwt2rxnu1.f',
    r'lak_gag_sfr_modules.f',
    r'gwt2mdtu1.for',
    r'glo2btnu1.f',
    r'glo2sgbu1.f',
    r'gwf2wel7u1.f',
    r'glo2sms-u1.f',
    r'gwfuzfcell.f90',
    r'gwf2uzfcellu1.f90',
    r'gsflow/gwflow_inactive_cell.f90',
    r'gsflow/gsflow_prms2usg.f90',
    r'gsflow/gsflow_budget.f90',
    r'gsflow/gsflow_main.f90',
    r'gwf2ets8u1.f',
    r'gsflow/gsflow_mfusg.f',
    r'gsflow/gsflow_prms.f90',
    r'gsflow/gsflow_sum.f90',
    r'gsflow/gsflow_usg2prms.f90',
    r'gwf2basu1.f',
    r'gwf2bcf-lpf-u1.f',
    r'gwf2chd7u1.f',
    r'gwf2drn7u1.f',
    r'gwf2drt8u.f',
    r'gwf2gag7u1.f',
    r'gwf2ghb7u1.f',
    r'gwf2hfb7u1.f',
    r'gwf2lak7u1.f',
    r'gwf2riv7u1.f',
    r'gwf2sfr7u1.f',
    r'gwf2str7u1.f',
    r'gwf2sub7u1.f',
    r'gwt2aw_adsorb.f',
    r'gwt2bndsu1.f',
    r'gwt2dptu1.f',
    r'prms/ide_dist.f',
    r'prms/map_results.f90',
    r'prms/muskingum.f90',
    r'prms/nhru_summary.f90',
    r'prms/nsegment_summary.f90',
    r'prms/nsub_summary.f90',
    r'parutl7.f',
    r'prms/potet_pan.f90',
    r'prms/potet_pm_sta.f90',
    r'prms/precip_1sta_laps.f90',
    r'prms/precip_dist2.f90',
    r'prms/precip_map.f90',
    r'prms/prms_summary.f90',
    r'ReadCBC.f',
    r'prms/segment_to_hru.f90',
    r'prms/sm_mmf_utils.f90',
    r'prms/sm_prms_time.f90',
    r'prms/statvar_out.f90',
    r'prms/temp_map.f90',
    r'prms/sm_read_control_file.f90',
    r'prms/sm_read_data_file.f90',
    r'prms/sm_read_parameter_file.f90',
    r'prms/sm_utils_prms.f90',
    r'prms/strmflow_character.f90',
    r'prms/stream_temp.f90',
    r'prms/strmflow.f90',
    r'prms/strmflow_in_out.f90',
    r'prms/subbasin.f90',
    r'prms/temp_1sta_laps.f90',
    r'prms/temp_dist2.f90',
    r'tvmu1.f',
    r'tvmu2.f',
    r'UpdtSt.for',
    r'utl7u1rd.f',
    r'utl7u1.f',
    r'prms/water_balance.f90',
    r'prms/write_climate_hru.f90',
    r'prms/xyz_dist.f',
]

objs = []
build_dir = os.path.join(root, "build", compiler_name)
os.makedirs(build_dir, exist_ok=True)
os.chdir(build_dir)

# GSFGRAVHEAD is compiled early via source/gsflow/gsfgravhead.f90 so
# soilzone can USE it without a circular dependency on gsflow_prms2usg.

for f in files:
    obj = os.path.basename(f).replace('.f90', '.o').replace('.f', '.o').replace('.for', '.o')
    # If multiple files have the same name but in different dirs, they might collide.
    # Let's prefix with dir name if needed or just use a unique name.
    # To be safe, let's use a unique name.
    rel_dir = os.path.dirname(f).replace("/", "_").replace("\\", "_")
    if rel_dir == "":
        obj_name = os.path.basename(f) + '.o'
    else:
        obj_name = rel_dir + '_' + os.path.basename(f) + '.o'
    
    cmd = [compiler, "-c"] + compile_flags + [os.path.join(root, "source", f), "-o", obj_name]
    print(f"Compiling {os.path.basename(f)}...", flush=True)
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        print(f"Error compiling {f}:")
        print(res.stdout)
        print(res.stderr)
        exit(1)
    objs.append(obj_name)

print("Linking...", flush=True)
if compiler_name == "ifx":
    link_cmd = [compiler] + link_flags + ["-o", "gsflow-usg.exe"] + objs
else:
    link_cmd = [compiler] + link_flags + objs + ["-o", "gsflow-usg.exe"]
res = subprocess.run(link_cmd, capture_output=True, text=True)
if res.returncode != 0:
    print("Error linking:")
    print(res.stdout)
    print(res.stderr)
    exit(1)

# Publish only after checking imports, so a failed build leaves the packaged exe intact.
built_exe = os.path.join(build_dir, "gsflow-usg.exe")
if os.name == "nt":
    powershell = os.path.join(os.environ["SystemRoot"], "System32", "WindowsPowerShell", "v1.0", "powershell.exe")
    subprocess.run([powershell, "-NoLogo", "-NoProfile", "-NonInteractive",
                    "-ExecutionPolicy", "Bypass", "-File",
                    os.path.join(root, "tests", "scripts", "check_windows_dependencies.ps1"),
                    "-Executable", built_exe], check=True)
release_exe = os.path.join(root, "tests", "bin", "gsflow-usg.exe")
os.makedirs(os.path.dirname(release_exe), exist_ok=True)
shutil.copy2(built_exe, release_exe)
print(f"Build successful! Published {release_exe}")
