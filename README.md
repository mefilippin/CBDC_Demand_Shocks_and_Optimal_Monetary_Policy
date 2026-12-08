# Central Bank Digital Currency: Demand Shocks and Optimal Monetary Policy

Hanfeng Chen and Maria Elena Filippin

This repository contains the code that reproduces the paper's tables and figures. `paper_results/` holds the results published in the paper. To reproduce them, follow the instructions below. MATLAB writes your run to `results/` using the same filenames, so you can compare the two folders.

## Run the replication

Use Windows, MATLAB R2025b with Optimization Toolbox, and Dynare 7.1. Allow 20 GB of free disk space.
The full replication took about 35 minutes on a Windows 11 desktop with an 8-core AMD Ryzen 7 9800X3D processor and 32 GB of RAM.

Clone or download the repository to a writable location. Open the repository folder as the current folder in MATLAB and run `replicate`. If Dynare is installed outside `C:/dynare/7.1/matlab`, pass its MATLAB folder as an argument, for example `replicate("D:/dynare/7.1/matlab")`. Move any existing `results/` folder before running again.

## Find the results

Both `paper_results/` and `results/` use this layout.

| Location | Contents |
|---|---|
| `tables/` | The 18 numbered tables and both Appendix E diagnostic notes in TeX and CSV |
| `figures/` | The 13 numbered figures in PDF and their plotted values in CSV |
| `calibration.csv` | Calibration targets and fitted parameters |
| `cost_push.csv` | Implied and applied cost-push standard deviations |

MATLAB prints the temporary working folder at startup. For full-precision results, open `runs/<exercise>_<scenario>/results.mat` there and inspect `tables`. The sensitivity results are in `grid/` and `psi/`. Copy the working folder if you want to keep it.

In the CSVs, `MBANK` and `CBANK` denote monopolistic and competitive banks. `fixed_rate` denotes non-interest-bearing CBDC and `logit_spread` denotes the responsive-spread rule.

## License

The code is released under the MIT License; see `LICENSE`.
