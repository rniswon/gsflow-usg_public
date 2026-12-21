# GSFLOW-USG

Version 1.0.0

This is a GSI Environmental Inc. distribution of GSFLOW-USG. It is not a U.S. Geological Survey distribution.

GSFLOW-USG couples PRMS with MODFLOW-USG. This version includes unstructured grids and by-cell unsaturated-zone flow. The program banner reports version 1.0.0 from `source/gsflow/gsflow_module.f90`.

**Software use disclosure.** GSFLOW-USG and its documentation are provided "as is," with no guarantee of accuracy, reliability, or error-free operation. No express or implied warranty is made, including any warranty of merchantability or fitness for a particular purpose. To the extent permitted by law, GSI Environmental Inc. and the contributors disclaim liability for losses or damages resulting from use of the software or its outputs, including software defects, incorrect inputs, or improper application. Users are responsible for assessing suitability and independently verifying model inputs, assumptions, and results before relying on them.

## Build from source

Install GNU Fortran (gfortran) or Intel Fortran (ifx) and make it available on your PATH. With Python 3, run one of the following from the repository root.

```text
python build.py
python build.py ifx
```

The build creates files under `build/` and places the Windows executable at `tests/bin/gsflow-usg.exe`. The Windows release package is intended for running the examples without a compiler.

## Run a model

To run all four V-catchment models with the packaged release executable on Windows, double-click `tests/run_vcatch_tests.bat`, or run it from the repository root:

```
tests\run_vcatch_tests.bat
```

This user launcher checks DLL imports and runs `tests/bin/gsflow-usg.exe` for `all_recharge`, `all_recharge_uzf`, `mix`, and `mix_uzf`. It writes results and `vcatch_run.log` into each model's regular `output` folder. Python and a compiler are not required. It compares all numeric gage result columns against saved `test-out` files and displays **PASSED** only when all four comparisons pass. It reports failures and leaves the window open. See `tests/README.md`. Use `tests\run_vcatch_tests.bat --no-pause` for an unattended run.

Run the executable from the model directory and pass the PRMS control file. The Release executable used for the examples is `tests/bin/gsflow-usg.exe`. Each example folder has a batch file that runs that executable:

```
tests\v_catchment_2\all_recharge\run_vcatch.bat
tests\v_catchment_2\all_recharge_uzf\run_vcatch.bat
tests\v_catchment_2\mix\run_vcatch.bat
tests\v_catchment_2\mix_uzf\run_vcatch.bat
tests\sagehen_usg_uzf\run_sagehen.bat
tests\Sagehen_usg_rch\run_sagehen.bat
```

Input paths in the name and control files are relative to each model folder. New runs write to `output/`. The four V-Catchment `test-out/` folders contain the saved outlet gage files used by the Windows test launcher.

## Examples and test inputs

Use the Windows release package for the executables needed by the tutorial comparisons. Run the stand-alone groundwater examples to generate fresh comparison results in `usg_only/output-test/`.

### V catchment

Each problem is 365 daily time steps on a 40 by 44 grid. Run each from its own directory.

- `tests/v_catchment_2/all_recharge` uses `vcatch2_cont.control`
- `tests/v_catchment_2/all_recharge_uzf` is the same groundwater-recharge problem with by-cell UZF instead of RCH. It uses `vcatch2_cont.control`
- `tests/v_catchment_2/mix` uses `vcatch2_cont.control`
- `tests/v_catchment_2/mix_uzf` is the mixed-flow problem with by-cell UZF instead of RCH. It uses `vcatch2_cont.control`

A successful run prints `Normal termination of simulation` and `Number of time steps: 365`.

`sim_comp.py` in each problem compares a finished GSFLOW run with the MODFLOW-only run in `usg_only`. That script needs FloPy (`pip install flopy`) and the gage and budget files produced by both runs.

### Other examples

- `tests/sagehen_usg_uzf` is the Sagehen GSFLOW-USG example, including cell-average water-content restart.
- `tests/Sagehen_usg_rch` is the earlier Sagehen setup.

## Repository layout

- `source/` contains the Fortran model source, including PRMS and the coupling code.
- `build.py` builds with a locally installed compiler.
- `tests/` contains the example inputs, launchers, and four V-Catchment reference results.
- `doc/` contains the documentation report and supporting documents.
- `tutorials/` contains the V-Catchment tutorial, Python driver, and figures.

## Documentation

[GSFLOW-USG Documentation](doc/GSFLOW-USG_Documentation.pdf) is the main GSFLOW-USG documentation report.

See the [transport solver closure update](doc/Transport_solver_closures.md) for PCGU/IMS CICLOSE, flow tolerance, and truncated-Newton behavior.

[Tilted V Catchment Tutorial](tutorials/rch_v_catchment/GSFLOW_USG_RCH_Tutorial.docx) explains how to set up Python and run the examples. Step 1 describes the USG-T-enabled pyGSFLOW source required for the tutorial.

Upstream reports:

- Markstrom, S.R., Niswonger, R.G., Regan, R.S., Prudic, D.E., and Barlow, P.M., 2008, GSFLOW—Coupled groundwater and surface-water flow model based on the integration of the Precipitation-Runoff Modeling System (PRMS) and the Modular Ground-Water Flow Model (MODFLOW-2005): U.S. Geological Survey Techniques and Methods 6-D1.
- Panday, S., Langevin, C.D., Niswonger, R.G., Ibaraki, M., and Hughes, J.D., 2013, [MODFLOW–USG Version 1](https://pubs.usgs.gov/tm/06/a45/): U.S. Geological Survey Techniques and Methods 6–A45.

## License and attribution

GSFLOW-USG incorporates code from GSFLOW, PRMS, MODFLOW-USG, and USG-T. The distribution license and third-party notices are pending.
