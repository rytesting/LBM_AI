# LBM_AI

Compare melting in a square cavity using the D2Q9 TRT solver. Put the current
`PCM_Sweep.m` and `PCM_Melting_D2Q9_TRT.m` in the same MATLAB folder.
Open that folder and run one of these commands.

```matlab
PCM_Sweep                          % Ra = 0, 10000 and 50000
PCM_Sweep('Ste')                   % Ste = 0.25, 0.5 and 1
PCM_Sweep('Pr', [0.5 1 2 5])       % choose your own values
PCM_Sweep('Fo', [0.05 0.10 0.20])  % different end times
```

To use the editor's **Run** button, change `number` and its `suggested` list
at the top of `PCM_Sweep.m`. Use two to four values for easy viewing.
The original single simulation still runs with `r = PCM_Melting_D2Q9_TRT();`.

## Read the live comparison

Each column shows temperature above liquid fraction, with the same colour limits
across cases. The two lower plots show the percentage melted and the hot-wall
Nusselt number against Fourier time. Each Nu value is an interval mean plotted
at its midpoint. Nu is an output. The solver's lowercase `nu` is viscosity.

All cases advance one reporting interval per update. They can use different
lattice time steps, so read the actual Fo shown for each case. With a common
end time, intermediate Fo values can differ slightly due to rounding. A sweep
of Fo changes `FoEnd`, so each panel advances towards its own end time.
Closing the window lets the computation finish without graphics.

## Settings and files

The comparison uses a 48 × 48 grid, FoEnd = 0.20 and 40 reporting intervals
by default. All other physical settings come from the original solver. Override
shared settings in the third argument. The swept value takes precedence.

```matlab
p = struct('lx',80,'FoEnd',0.50,'nReports',60,'Pr',1,'Ste',0.5);
[runs,folder] = PCM_Sweep('Ra',[0 1e4 5e4 1e5],p);
h = runs{2}.history;               % second value in the input order
disp([h.Fo(:) h.meanFl(:) h.NuHot(:)])
```

Each run creates a new folder under `PCM_results` with one MAT file per
case, containing the full solver result `r`. Set `p.saveResults = false` to
keep results only in memory. Set `p.showPlots = false` to skip the window.

Use MATLAB R2021a or newer for the display. With Parallel Computing Toolbox,
the sweep reuses an existing pool or starts a local pool. The number of cases
computing simultaneously depends on the available workers. Without a pool,
or with `p.useParallel = false`, the cases take turns between updates in one
MATLAB session. MATLAB prints the execution mode in the Command Window.

## Check the solver

Run `test_PCM_Sweep` for nine small numerical comparisons against uninterrupted
runs. Use `test_PCM_Sweep(true)` to also check that a single comparison window
contains two images per case. The test uses a temporary directory.
