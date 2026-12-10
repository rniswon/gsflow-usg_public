# RCH V catchment tutorials

Open `GSFLOW_USG_RCH_Tutorial.docx` for the AI prompts, construction figures, run instructions and comparisons for `all_recharge` and `mix`.

Run commands from this folder using the repository modeling Python environment:

```powershell
python tutorial_driver.py prepare
python tutorial_driver.py domain
python tutorial_driver.py stream
python tutorial_driver.py cascades
python tutorial_driver.py forcing
python tutorial_driver.py section
foreach ($case in @('all_recharge', 'mix')) {
    python tutorial_driver.py build --case $case --variant coupled
    python tutorial_driver.py build --case $case --variant usg
    python tutorial_driver.py run --case $case --variant coupled
    python tutorial_driver.py run --case $case --variant usg
    python tutorial_driver.py compare --case $case
    python tutorial_driver.py results --case $case
}
```

The driver locates sources at `../../tests/v_catchment_2` relative to its own folder. It copies the existing builders, data, executables and database helper into `work/v_catchment_2`. Original test folders are not modified. `build` executes the existing input-construction block but stops before launching the executable. The driver then normalizes generated name-file references to relative paths. `run` passes the relative control or name filename to the executable, checks normal termination and output end time, and updates the gage database. Scientific parameter assignments and file-format patches come from the source builders.

Model stages need NumPy, pandas, FloPy, pyGSFLOW and Plotly. Plot stages also need Matplotlib. Use the environment that already runs the repository builders. To render figures with a separate plotting environment, pass `--plot-python path/to/python.exe` to `domain`, `stream`, `cascades`, `forcing`, `section` or `results`. That interpreter needs only NumPy and Matplotlib. `python tutorial_driver.py --help` lists options. `--work` selects another run folder, and `--repo` overrides source discovery.

`illustrations` contains the figures embedded in the guide. They came from newly built and executed models, not copied saved simulation results. The coupled cases run for 365 days, and the USG-only cases for 367 days. Comparisons match model time and use the common 365-day interval. Inspect listing water budgets separately from cross-model fit statistics. The guide identifies report/script differences that affect exact reproduction.

The Word guide is organized to become Markdown, code and figure-display notebook cells. No notebook is required yet.
