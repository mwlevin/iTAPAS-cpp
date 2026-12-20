# iTAPAS-cpp

A single-file C++17 implementation of **iTAPAS** (Xie & Xie, 2016, "New insights and
improvements of using paired alternative segments for traffic assignment",
*Transportation Research Part B* 93, 406-424) for the static user-equilibrium
traffic assignment problem.

## Build

```
g++ -O3 -march=native -std=c++17 -pthread -o itapas src/itapas.cpp
```

or `make`. On Windows with MinGW-w64 add `-static`.

## Use

```
itapas <net.tntp> <trips.tntp> [-gap 1e-12] [-maxtime s] [-maxiter n] [-flows out.txt] [-verify]
```

Input is the TNTP format of
[bstabler/TransportationNetworks](https://github.com/bstabler/TransportationNetworks).
Link cost is `fft*(1 + B*(x/cap)^power) + tollFactor*toll + distanceFactor*length`
(factors from the network file's metadata, default 0). The first-through-node
rule is honoured. Convergence is measured by the relative gap `TSTT/SPTT - 1`.
`-flows` writes `tail head flow cost` per link in input order. Run `itapas`
without arguments for the tuning options.

The solver is single-threaded (only the gap evaluation uses several threads).
Memory is dominated by the origin-based link flows: `8 * zones * links` bytes,
plus `8 * zones * nodes` for the stored shortest path trees.

## What is implemented

* Procedure 4 of the paper: maximum-flow-first search (MFS) for PAS
  identification, with the feedback loop and on-the-fly cycle removal.
* Procedure 5: one origin per PAS, PAS matching, "shift first", PAS sweeps.

Departures from the paper (each can be switched off; `-paper` restores the
paper's choices):

* shortest path trees are warm-started from the origin's previous tree and
  accept a new label only if it is better by a small relative margin;
* up to 100 PAS sweeps per iteration instead of 20, and no random local shifts;
* when the origin owning a PAS runs out of flow on the costlier segment, the
  replacement is picked from the origins known to use that segment instead of
  from the next 50 origins;
* Newton steps that overshoot are corrected with a secant step.

The post-processing for proportionality (Procedure 6 of the paper) is **not**
implemented: the output is an equilibrium link-flow solution.

## Speed

Compared with [tap-b](https://github.com/spartalab/tap-b) (Algorithm B, built
with its recommended `-O2`) on an Intel i7-12700K, Windows 11, GCC 16.2.
Seconds to reach each relative gap; `-` means not reached within a 300 s limit.
Both programs exclude gap evaluation from the reported time. iTAPAS times
include initialization; tap-b's do not (its initialization time is in the
"Init" column and comes on top). Full table: [results/benchmark.md](results/benchmark.md).

| Network | Solver | Init | 1e-4 | 1e-6 | 1e-8 | 1e-10 | 1e-12 |
|---|---|---|---|---|---|---|---|
| ChicagoSketch | iTAPAS (1 thread) | (incl.) | 0.051 | 0.067 | 0.075 | 0.075 | 0.075 |
| ChicagoSketch | tap-b (1 thread) | +0.03 | 0.340 | 0.483 | 0.693 | 0.918 | 1.086 |
| ChicagoSketch | tap-b (12 threads) | +0.03 | 0.121 | 0.177 | 0.262 | 0.367 | 0.489 |
| GoldCoast | iTAPAS (1 thread) | (incl.) | 1.617 | 2.259 | 2.750 | 3.069 | 3.373 |
| GoldCoast | tap-b (1 thread) | +2.9 | 16.9 | 28.5 | 42.8 | 62.2 | 76.9 |
| GoldCoast | tap-b (12 threads) | +2.8 | 2.844 | 3.944 | 7.579 | 13.9 | 17.0 |
| BerlinCenter | iTAPAS (1 thread) | (incl.) | 1.226 | 1.564 | 1.679 | 1.679 | 1.843 |
| BerlinCenter | tap-b (1 thread) | +9.9 | 5.983 | 8.632 | 13.8 | 19.3 | 22.2 |
| BerlinCenter | tap-b (12 threads) | +9.8 | 0.563 | 0.943 | 1.551 | 2.049 | 2.667 |
| Birmingham | iTAPAS (1 thread) | (incl.) | 2.196 | 2.525 | 3.177 | 3.177 | 4.238 |
| Birmingham | tap-b (1 thread) | +3.3 | 20.2 | 39.9 | 58.0 | 86.7 | 118.7 |
| Birmingham | tap-b (12 threads) | +3.2 | 4.331 | 6.799 | 9.154 | 15.1 | 20.6 |
| Philadelphia | iTAPAS (1 thread) | (incl.) | 5.874 | 8.186 | 9.733 | 12.0 | 13.5 |
| Philadelphia | tap-b (1 thread) | +3.5 | 133.9 | 248.9 | - | - | - |
| Philadelphia | tap-b (12 threads) | +3.5 | 95.0 | 170.6 | - | - | - |
| ChicagoRegional | iTAPAS (1 thread) | (incl.) | 9.964 | 12.7 | 14.6 | 18.4 | 19.4 |
| ChicagoRegional | tap-b (1 thread) | +5.4 | 216.9 | - | - | - | - |
| ChicagoRegional | tap-b (12 threads) | +5.5 | 170.7 | 287.1 | - | - | - |

The Beckmann objective agrees with tap-b's to about 15 significant digits on
the networks where both converged.

Known weak spot: **Austin** (7,388 zones, power-5.5 BPR, heavily congested)
converges slowly, to a gap of about 3e-5 in 75 s. Sydney was not benchmarked.

`scripts/benchmark.ps1` reproduces the table; `scripts/compare_flows.ps1`
compares link flows with tap-b's output.
