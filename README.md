# Black–Scholes Finite Difference Methods

This repository contains the MATLAB implementation and supplementary theoretical analysis for a numerical study of the Black–Scholes equation applied to European down-and-out call options.

The project investigates finite difference methods for solving the equation. More specifically, for the semi-discretisation, second order central formula's were used. For the time step, the implicit trapezium rule was investigated.

## Repository Contents

| File | Description |
|---|---|
| [`DOcall_exact.m`](DOcall_exact.m) | Computes the exact solution of the down-and-out call option problem. |
| [`DOcall_numer.m`](DOcall_numer.m) | Computes the numerical solution using finite difference methods. |
| [`main.m`](main.m) | Runs the numerical experiments and generates the results presented in the paper. |
| [`paper.pdf`](paper.pdf) | Complete report, including the theoretical derivations and numerical analysis. |

## Requirements

- MATLAB (tested with MATLAB R2026b).
- Statistics and Machine Learning Toolbox.

## Usage

To reproduce the numerical experiments and generate the figures, run:

```matlab
main
```

The numerical implementation and experiments are contained in the MATLAB files listed above.

## Report

The complete report is available in [`paper.pdf`](paper.pdf) (in dutch).

The report includes:
- Mathematical formulation of the Black–Scholes problem.
- Spatial and temporal discretisation.
- Theoretical consistency, stability and convergence analysis.
- Numerical experiments and error analysis.

## Supplementary Material

This repository also preserves the theoretical derivations that were omitted from the condensed version of the report due to the assignment's page limit.



