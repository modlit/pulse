# pulse reference

`ref.py` runs the reference packages on the reference cases, writes the demo files in
`data/demo/` and generates `../src/testdata.rs`. It asserts every golden value in the
implementation plan before writing the fixture module.

## Rerun

```sh
uv venv -p 3.12 .venv
uv pip install systole-core==0.3.5 sleepecg==0.6.0 wfdb==4.3.1 neurokit2==0.3.0
nice .venv/bin/python reference/ref.py <data dir>
```

The data dir must hold `rr.txt` (systole's example file), the Fantasia records `f1y01` and
`f1o01` (downloaded if missing) and the nsr2db `nsr001` annotation file (`nsr001.ecg`, `.hea`).

`page_check.py` checks the page in headless Chromium:
`nice uv run --with playwright python reference/page_check.py`.

## Sources and licences

- **Fantasia database** (PhysioNet), records f1y01 (23-year-old woman) and f1o01 (77-year-old
  woman), minutes 30-35: Open Data Commons Attribution License v1.0. Iyengar N, Peng C-K,
  Morin R, Goldberger AL, Lipsitz LA. Age-related alterations in the fractal scaling of cardiac
  interbeat interval dynamics. Am J Physiol 1996;271:R1078-R1084. Goldberger AL et al.
  PhysioBank, PhysioToolkit, and PhysioNet. Circulation 2000;101(23):e215-e220.
- **MIT-BIH Normal Sinus Rhythm RR Interval Database** (nsr2db, PhysioNet), record nsr001:
  two five-minute windows of RR intervals (from 2.00 h and 2.43 h) are in `testdata.rs` as
  test fixtures only. Open Data Commons Attribution License v1.0; Goldberger et al. 2000.
- **systole** 0.3.5 (Apache-2.0), Legrand N, Allen M. Systole: A Python package for
  cardiac signal synchrony and analysis. JOSS 2022;7(69):3832. Its `rr.txt` example file is
  copied unchanged to `data/demo/rr.txt`.
- **sleepecg** 0.6.0 (BSD-3-Clause), Brunner C, Hofer F. SleepECG: a Python package for
  sleep staging based on heart rate information. JOSS 2023;8(86):5411.
