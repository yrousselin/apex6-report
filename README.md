# APEX6 Report: experimental report for Bruker APEX6 / SAINT data

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25333677.svg)](https://doi.org/10.5281/zenodo.25333677)

*[Version française : LISEZMOI.md](LISEZMOI.md)*

A small application that reads the files written by **Bruker APEX6** after a single-crystal X-ray diffraction experiment and gathers the useful numbers in **one plain-text report**: crystal and cell data, data collection, integration and merging statistics, and a quality summary.

It is available as a ready-to-use application for **macOS** and **Windows**, and as a Python script.

## What it does

The program reads up to three files (each one is optional, any combination works):

| File | Written by | What is read |
|---|---|---|
| `<sample>.xml` | APEX6 (sample database export) | formula, crystal, unit cell with standard uncertainties, space group, runs, Rint, absorption correction, merging statistics by resolution shell |
| `*_0m._ls` | SAINT (in the `work` folder) | integration statistics, completeness, redundancy, statistics for each run |
| `*_0m.p4p` | SAINT (in the `work` folder) | mosaicity, and the unit cell when no XML file is given |

The report contains:

- a **quality summary**, where each indicator is rated *Excellent*, *Good*, *Fair* or *Poor*, with the limits printed next to it;
- chemical and crystal data, unit cell and symmetry, calculated density;
- data collection: radiation, temperature, number of runs and frames, frame width, exposure time;
- reflections after scaling: Rint, completeness, redundancy, mean I/σ, resolution;
- scaling and absorption correction (T_min, T_max);
- SAINT integration statistics, with the number of spots excluded and why;
- a table of the runs, where runs with an unusually high raw Rsym are flagged;
- merging statistics by resolution shell.

See [example_report.txt](example_report.txt) for a complete report.

## Download

Click a file name to download it (the files are in the [downloads](downloads) folder):

| System | File | Notes |
|---|---|---|
| **macOS** | [`APEX6_Report.app.zip`](https://github.com/yrousselin/apex6-report/raw/main/downloads/APEX6_Report.app.zip) | for Macs with an Apple Silicon processor (M1 and later) |
| **Windows** | [`APEX6_Report.exe`](https://github.com/yrousselin/apex6-report/raw/main/downloads/APEX6_Report.exe) | 64-bit Windows |

Nothing else needs to be installed.

### First launch

The applications are not signed, so the system asks for a confirmation the first time.

- **macOS:** unzip the file, then right-click the application → **Open** → **Open**. If macOS still refuses, allow it in **System Settings → Privacy & Security**.
- **Windows:** if the message *"Windows protected your PC"* appears, click **More info** → **Run anyway**.

## Usage

1. Start the application.
2. Choose the files with the three **Browse...** buttons. When you choose the `._ls` file, the `.p4p` file next to it is filled in automatically (and the other way round).
3. Click **Generate report**. The report is shown in the window, and you are asked where to save it (default name: `sample.txt`).

## Quality criteria

| Indicator | Source | Excellent | Good | Fair |
|---|---|---|---|---|
| Rint (after scaling) | XML | ≤ 0.05 | ≤ 0.08 | ≤ 0.12 |
| Completeness (%) | XML and `._ls` | ≥ 99 | ≥ 98 | ≥ 95 |
| Mean I/σ (after scaling) | XML | ≥ 20 | ≥ 10 | ≥ 5 |
| Average I/σ (SAINT) | `._ls` | ≥ 25 | ≥ 15 | ≥ 10 |
| Reflections below 2σ (%) | `._ls` | ≤ 10 | ≤ 20 | ≤ 30 |
| Spot-shape correlation | `._ls` | ≥ 0.90 | ≥ 0.80 | ≥ 0.70 |
| Mosaicity (°) | `.p4p` | ≤ 0.40 | ≤ 0.50 | ≤ 0.60 |

Values beyond the *Fair* limit are rated *Poor*. The resolution is also compared with the IUCr minimum, sin(θmax)/λ ≥ 0.6 Å⁻¹.

These limits are **indicative**: they are choices made for routine small-molecule work, not an official standard. To change them, edit the `CRITERIA` block at the top of the script.

## Running the Python script

The script only uses the Python standard library (Python 3.8 or later, with Tkinter for the window).

```
python APEX6_Bruker_Data_report.py
```

It can also be used without the window:

```
python APEX6_Bruker_Data_report.py --xml sample.xml --ls sample_0m._ls --p4p sample_0m.p4p -o sample.txt
```

## Building the applications yourself

The applications are built with [PyInstaller](https://pyinstaller.org/), on the system they are meant for.

```
pip install pyinstaller
```

macOS:

```
pyinstaller --windowed --name "APEX6 Report" --icon icons/icone_APEX.icns APEX6_Bruker_Data_report.py
```

Windows:

```
pyinstaller --windowed --onefile --name "APEX6 Report" --icon icons/icone_APEX.ico APEX6_Bruker_Data_report.py
```

The result is in the `dist` folder.

## Limitations

- Tested with files from APEX6 and SAINT V8.42, for a copper-radiation data set. Other versions may write the files differently: please report any problem.
- The report is in English only.
- The raw Rsym given by SAINT is computed before scaling and absorption correction. It is printed for information and is not rated; Rint after scaling is the criterion.
- The meaning of the second value of the `MOSAIC` record of the `.p4p` file is not documented: both values are printed, only the first one is rated.
- The macOS application does not run on Macs with an Intel processor. Use the Python script, or build the application on such a Mac.


## How to cite

If you use this tool in your work, please cite it:

> Rousselin, Y. (2026). *APEX6 Report: experimental report for Bruker APEX6 / SAINT data* (version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25333677

This DOI always points to the latest version; each release also has its own DOI on Zenodo. The **Cite this repository** button on GitHub gives the same reference in APA and BibTeX formats.

## Credits

- The program reads files written by APEX6, SAINT, SADABS and XPREP (Bruker AXS). It is an independent tool, **not affiliated with or endorsed by Bruker**.
- Written by Yoann Rousselin with the help of Claude (Anthropic) as a coding assistant.

## Licence

MIT. See [LICENSE](LICENSE). You can use, modify and share this program freely, provided you keep the copyright notice.

## Author

**Yoann Rousselin**, CNRS research engineer (X-ray crystallography), ICMUB, Dijon (France).
Questions or bug reports: please open an *Issue* on this page.
