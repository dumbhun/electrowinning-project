# Sequential Electrowinning Digital Twin

A C++ simulation of voltage-stepped sequential electrowinning for copper (Cu), nickel (Ni), and cobalt (Co).

## Features

- Simulates sequential metal deposition using a voltage-stepped controller.
- Estimates deposited mass using Faraday's law.
- Monitors current, potential, and charge.
- Generates live HTML graphs and a final benchmark report.
- Compares recovery, mass estimation error, and purity.

## Tech Stack

C++, HTML, SVG, CSV

## Getting Started

Compile:

```bash
g++ -O2 -o twin electrowinning_twin.cpp
```

Run:

```bash
./twin
```

The simulation generates `live.html` and `results.html`.

## Command-Line Options

```bash
./twin --order wrong
./twin --stop 5 --noise 5
./twin --speed 200
./twin --no-open
./twin --log serial_log.txt
```

## Benchmark Targets

| Metric                | Target |
| --------------------- | ------ |
| Recovery              | ≥ 95%  |
| Mass estimation error | ≤ 5%   |
| Purity                | ≥ 96%  |

## Limitations

This is a simplified simulated model for controller verification, not experimental validation. Some parameters are assumed, while nickel and cobalt deposition potentials are literature-anchored.

## References

- Chang & Kuan (2025), *Separation and Purification Technology*, 377, 134284.
- UNIST study on nickel/cobalt separation using ethaline (ChCl\:EG).
