# Numerical Experiments for "<Second-order cone programming for distributionally robust compliance optimization of trusses considering input distribution uncertainty>"

This folder contains MATLAB scripts to reproduce the figures in the paper.

## Environment
- MATLAB **R2023b**
- **CVX 2.1**
- **MOSEK 9.1.9** (as the CVX solver)
- Machine used in the paper: Windows 11, Intel Core i7 1.8 GHz, 16 GB RAM

> Before running:
> ```matlab
> cvx_setup;
> % optional:
> cvx_solver mosek   % or: sdpt3 / sedumi
> ```

## How to run
Run only the script for the figure(s) you want:
```matlab
run('run_and_plot_figure1_2_3_4')      % reproduces Figures 1–4
run('run_and_plot_figure5_6_7_8')      % reproduces Figures 5–8
run('run_and_plot_figure9_10_11_12')   % reproduces Figures 9–12
run('run_and_plot_figure13')           % reproduces Figures 13
run('run_and_plot_figure14')           % reproduces Figures 14
run('run_and_plot_figure15')           % reproduces Figures 15
run('run_and_plot_figure16')           % reproduces Figures 16