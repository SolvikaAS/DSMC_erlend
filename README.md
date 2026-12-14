# DSMC_erlend

A Direct Simulation Monte Carlo (DSMC) solver for gas flow around an axis-aligned
box obstacle. The solver uses two spatial coordinates and three velocity components,
with MPI domain decomposition for parallel runs.

Particles move through a Cartesian grid, undergo binary elastic collisions, and
reflect diffusely or specularly from the obstacle surface. Sampled particle moments provide
number density, bulk velocity, and translational temperature fields.

## Requirements

- A C++20 compiler.
- CMake 3.20 or newer.
- An MPI implementation with C++ build support, such as Open MPI or MPICH.
- Python 3, NumPy, Matplotlib, and SciPy for plotting.

## Build

Run these commands from the project root:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

The executable is `build/dsmc`. If CMake cannot find MPI, ensure its development
headers and libraries are installed. You can also specify the MPI compiler:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=mpicxx
cmake --build build --parallel
```

Use a fresh build directory when changing compilers.

## Run

Run with one MPI process:

```bash
mpiexec -n 1 ./build/dsmc
```

Or run with four processes:

```bash
mpiexec -n 4 ./build/dsmc
```

Recreate the archived 200 K diffuse-wall comparison with the current solver:

```bash
mpiexec -n 4 ./build/dsmc_diffuse
```

This target uses `setups/diffuse.cpp`: a monatomic gas with molar mass 0.040 kg/mol,
gamma = 5/3, a 300 K diffuse wall, and 100,000 time steps. It writes the combined
field to `results/diffuse/`. The `dsmc` target retains the settings in the solver
source files.

Set the angle of attack in degrees without rebuilding:

```bash
mpirun -np 4 ./build/dsmc --angle-of-attack 15
```

`--aoa` is an alias for `--angle-of-attack`. Accepted angles range from -180 to
180 degrees. At zero degrees the freestream flows toward positive x; positive
angles tilt it toward negative y. The box stays aligned with the grid. Use
`./build/dsmc --help` to see the options.

Choose the wall interaction near the top of `src/Boundary.cpp`, then rebuild:

```cpp
WallModel WallInteraction = WallModel::Specular;
```

Use `WallModel::Diffuse` to select diffuse reflection. Diffuse reflection samples outgoing
velocities at the wall temperature `Tw`. Specular reflection from the stationary
box reverses the normal velocity and preserves tangential velocity and kinetic
energy; it does not use `Tw`.

For Cercignani–Lampis–Lord (CLL) reflection, select and configure it in
`src/Boundary.cpp`, then rebuild:

```cpp
WallModel WallInteraction = WallModel::CLL;
double CLLNormalAccommodation = 0.8;
double CLLTangentialAccommodation = 0.8;
```

Both accommodation coefficients range from 0 to 1 and use SPARTA's `acc_n` and
`acc_t` convention. `(0, 0)` gives specular reflection, while `(1, 1)` gives the
fully accommodated diffuse distribution at `Tw`. Intermediate values retain
part of the incident velocity distribution. The tangential coefficient is an
energy accommodation parameter; if using a tangential momentum coefficient
`sigma_t` in [0, 1], convert it with `acc_t = sigma_t * (2 - sigma_t)`.
Rotation has an independent wall accommodation setting described below.
See [SPARTA's wall-model documentation](https://sparta.github.io/doc/surf_collide.html).

To save both cases, run with `WallModel::Specular`, then change the setting to
`WallModel::Diffuse`, rebuild, and run the same `dsmc` executable again.

MPI automatically divides the grid into a two-dimensional process layout.
Rank 0 prints setup information and progress messages. Progress reports include
the time step, total particle count, and collision count every 100 steps.
Errors identify the process where they occur. Each process uses a time-based random seed, so repeated
runs need not produce identical results.

### Open boundary particle injection

By default, all four outer faces are open to the specified freestream. Particles
that leave an open face are removed. Incoming particles are generated directly on each face; there are
no external strips, ghost cells, or strip-width parameter.

`src/Injection.cpp` calculates the incoming molecular flux from the freestream
density, velocity, and temperature. For inward normal velocity `v`, the crossing
distribution is proportional to `v` times the one-dimensional Maxwellian, with
`v > 0`. The normal velocity uses this flux weighting; the tangential velocities
and internal energies use the freestream temperature. A uniformly sampled arrival
time determines how far the particle travels during the remaining time step.
Injected particles use the same obstacle collision handling as existing particles.

Only MPI ranks touching an outer face inject there, along their own portion of
the face. Interior MPI faces transfer existing particles without injection.

### Periodic boundaries

Enable periodicity independently for each axis:

```bash
# Left/right wrap; bottom/top remain open.
mpiexec -n 4 ./build/dsmc --periodic-x

# Both axes wrap; no freestream injection or particle deletion.
mpiexec -n 4 ./build/dsmc --periodic-x --periodic-y
```

`--periodic-y` alone wraps the bottom/top pair. These flags also work with
`dsmc_diffuse`. The defaults `PeriodicX = false` and `PeriodicY = false` are in
`src/Geometry.cpp` and can be set by a setup before calling `RunSimulation`.

A periodic pair wraps a particle to the opposite face without changing velocity,
rotation, or vibration. The remaining trajectory continues after each crossing,
including any subsequent obstacle impact. Multiple crossings and simultaneous
corner crossings are supported. Fully periodic motion conserves particle count;
open axes still absorb exiting particles and inject the incoming freestream.

The MPI Cartesian topology uses the same periodic axes, and wrapped particles
are transferred to their owning rank before collision indexing. The output JSON
records the selected axes in `boundaries`, for example
`{"x": "periodic", "y": "open"}`. Periodic geometry repeats the box in the adjacent
domains; it remains present unless the setup changes the obstacle geometry.


## Simulation settings

Time, gas, and sampling settings are defined near the top of
`src/Initialization.cpp`. Domain bounds, grid dimensions, and obstacle geometry
are defined in `src/Geometry.cpp`. Edit these settings and rebuild to change the
simulation. The flow angle can also be set with `--angle-of-attack`, and periodic axes with
`--periodic-x` / `--periodic-y`; other parameters currently require editing the source.

| Setting | Default | Meaning |
| --- | --- | --- |
| `Dt` | `1e-5` s | Time step |
| `NStep` | `100000` | Number of time steps |
| `FirstSamplingStep` | `10000` | Sampling starts when `Step > FirstSamplingStep` |
| `SamplingPeriod` | `1` | Sample every this many steps after sampling starts |
| `NX`, `NY` | `100`, `100` | Global grid dimensions |
| `X1`, `X2`, `Y1`, `Y2` | `-20`, `20`, `-20`, `20` m | Domain bounds |
| `DZ` | `0.1` m | Thickness used to calculate cell volume |
| `PeriodicX`, `PeriodicY` | `false`, `false` | Wrap the selected axis instead of using open boundaries |
| `NPCFree` | `10` | Target freestream simulation particles per cell |
| `MaFree`, `NFree`, `TFree` | `4`, `1e17` m⁻³, `3000` K | Freestream Mach number, number density, and temperature |
| `HeatCapacityRatio` | `1.4` | Gamma used for the Mach-to-speed conversion |
| `BoxX`, `BoxY` | `0`, `0` m | Box centre |
| `BoxWidth`, `BoxHeight` | `4`, `4` m | Box dimensions along x and y |
| `AttackAngle` | `0` degrees | Default flow angle, overridden by `--angle-of-attack` |
| `Tw` | `300` K | Wall temperature |
| `MolarMass` | `0.0280134` kg/mol | Nitrogen (N2) molar mass |
| `DRef`, `ViscosityIndex`, `Tref` | `4.17e-10` m, `0.74`, `273` K | Nitrogen VHS parameters |

Array capacities are defined in `include/Constants.h`. The solver retains shared
global state, declared in `include/SimulationState.h` and `include/Geometry.h`,
with definitions in `src/Initialization.cpp` and `src/Geometry.cpp`.

## Larsen–Borgnakke rotational relaxation

Each `PCL` stores rotational energy in `ERot` [J per molecule]. Translational
energy is calculated from its three velocity components. The default gas is
nitrogen (N2), with two rotational degrees of freedom enabled. Configure these
values near the top of `src/Collision.cpp`, then rebuild:

```cpp
int RotationalDOF = 2;                       // 0: monatomic, 2: linear, 3: nonlinear
double RotationalCollisionNumber = 5.0;      // Z >= 1; pair exchange probability 1/Z
double RotationalWallAccommodation = 1.0;    // Probability in [0, 1]
```

Use gas-appropriate `MolarMass`, `DRef`, `ViscosityIndex`, and `Tref` in
`src/Initialization.cpp` when changing species. These settings do not select a
gas automatically. The Mach-to-speed conversion uses the explicit setting
`HeatCapacityRatio = 1.4`, giving
`UFree = MaFree*sqrt(HeatCapacityRatio*kB*TFree/MoleculeMass)`.
This selects the inlet velocity convention; rotation and vibration remain
active in initialization and collisions. Initial and injected particles sample rotation at the supplied
gas temperature, with mean `RotationalDOF*kB*T/2`.

The default nitrogen VHS values follow the parameter set reported in
[Determination of the Scalar Friction Factor](https://www.tandfonline.com/doi/abs/10.1080/02786826.2012.690543).
The constant pair collision number remains `Z = 5`, with full rotational wall
accommodation. At fixed Mach number, changing species also changes the flow speed.

The implementation uses a constant-probability, pair-based Larsen–Borgnakke
model. An accepted collision redistributes rotational energy with probability `1/Z`;
otherwise it retains each particle's rotational energy.
On redistribution, the relative translational energy `m*g*g/4` and both rotational
energies form one pool. A Dirichlet distribution partitions it with shapes
`(2.5 - ViscosityIndex, RotationalDOF/2, RotationalDOF/2)`. Isotropic scattering
then uses the new relative speed, preserving momentum and total energy.
The VHS translational shape uses the viscosity exponent; the solver's separate
`Omega` variable equals `2*ViscosityIndex - 1`.
For reference, see the energy redistribution in
[SPARTA's collision implementation](https://github.com/sparta/sparta/blob/master/src/collide_vss.cpp).
This implementation selects both partners together and partitions their shared
pool simultaneously. `Z` specifies that pair selection probability; it is not
automatically a measured macroscopic rotational relaxation time.

Specular walls retain rotation. At diffuse and CLL walls,
`RotationalWallAccommodation` is the probability of resampling rotation at `Tw`;
otherwise the incident rotational energy is retained. This parameter is
independent of CLL's translational coefficients. MPI transfers include rotational
energy and its accumulated cell moment.

This model supports continuous rotation with constant degrees of freedom and
`ViscosityIndex` in [0.5, 1].

## Vibrational mode

Nitrogen also has one quantized harmonic-oscillator mode, currently disabled
for the 3000 K vibration on/off comparison.
Each particle stores its vibrational energy in `EVib` [J above the ground state]:
`EVib = level*kB*VibrationalTheta`, where `level` is a nonnegative integer.
The settings in `src/Collision.cpp` are:

```cpp
bool VibrationalMode = false;              // Set true to enable vibration.
double VibrationalTheta = 3371.0;          // N2 characteristic temperature [K]
double VibrationalCollisionNumber = 100.0; // Per-particle exchange probability 1/Z
double VibrationalWallAccommodation = 1.0;
```

The characteristic temperature follows
[SPARTA's nitrogen species data](https://github.com/sparta/sparta/blob/master/data/air.species).
`Z = 100` is an adjustable constant model setting, not a calibrated nitrogen
relaxation law. Use `Z >= 1`, accommodation in [0, 1], and a positive characteristic
temperature; settings are used directly without validation.

After rotational redistribution, each collision partner independently relaxes
vibration with probability `1/Z`. Its available pool is the current relative
translational energy plus its own `EVib`. The code samples an accessible level
with weight `(1 - level*kB*theta/pool)^(1.5 - ViscosityIndex)` and returns the
remaining energy to translation. The other molecule's vibration and both
rotational energies stay fixed during that step. These sequential exchanges
preserve the VHS equilibrium distribution, total energy, and momentum. See
[SPARTA's discrete vibrational collision sampling](https://github.com/sparta/sparta/blob/master/src/collide_vss.cpp).

Initial and injected particles sample Boltzmann-distributed levels at the gas
temperature, with mean energy `kB*theta/(exp(theta/T)-1)`. Specular walls retain
vibration; diffuse and CLL walls resample it at `Tw` with probability
`VibrationalWallAccommodation`. MPI transfers include `EVib` and its cell sum.
The current freestream temperature is 3000 K. When vibration is enabled,
the equilibrium excited fraction is `exp(-3371/T)`: about 32.5% at
3000 K, compared with 3.4% at 1000 K and nearly zero at 200 K. This is a gradual
population change, with no sharp activation temperature. Chemistry, anharmonicity,
quantized rotation, and temperature-dependent relaxation rates are not included.

## Results

At the end of each run, rank 0 saves the field and metadata according to the
wall model selected in `Boundary.cpp`:

```text
results/
├── specular/
│   ├── DSMC2D_Field.plt
│   └── DSMC2D_Field.json
├── diffuse/
│   ├── DSMC2D_Field.plt
│   └── DSMC2D_Field.json
└── cll/
    ├── DSMC2D_Field.plt
    └── DSMC2D_Field.json
```

A run replaces only the files for its selected wall model. The solver creates
the folders automatically. Results
always go into the source project's `results/` folder, regardless of where the
executable is launched.

The JSON file records geometry, wall model, flow angle, and simulation settings,
including the freestream gamma and speed.
Keep it alongside the field for plotting. The Knudsen number printed during setup
uses `BoxHeight` as the reference length.

CLL metadata also records both accommodation coefficients.
The JSON `rotation` entry records degrees of freedom, pair collision number,
and rotational wall accommodation. The `vibration` entry records whether the
mode is enabled, its characteristic temperature, collision number, and wall
accommodation.

`DSMC2D_Field.plt` contains all translational, rotational, and vibrational fields
in one file. It has two header lines followed by these 12 columns, in order:

| Column | Quantity | Unit |
| --- | --- | --- |
| `X`, `Y` | Cell-centre coordinates | m |
| `N` | Number density | m⁻³ |
| `Ux`, `Uy` | Mean velocity components | m/s |
| `Tx`, `Ty` | Directional translational temperatures | K |
| `T` | Mean translational temperature over all three velocity components | K |
| `Trot` | Rotational temperature | K |
| `Ttotal` | Equilibrium temperature with the same total thermal energy | K |
| `Tvib` | Vibrational temperature | K |
| `EVib` | Mean vibrational energy per molecule | J |

`Trot = 2*mean(ERot)/(RotationalDOF*kB)`.
`Tvib = theta/log(1 + kB*theta/EVib)`; the ground state has zero vibrational
temperature. `Ttotal` includes translational, rotational, and vibrational energy.
With vibration disabled,
`Ttotal = (3*T + RotationalDOF*Trot)/(3 + RotationalDOF)`.
Empty cells and disabled internal modes use zero for the corresponding fields.
The first eight columns retain their previous meanings; pressure still uses
translational `T`.

New runs no longer write `DSMC2D_Rotation.plt` or `DSMC2D_Vibration.plt`.

Field output is currently written only at the end of the run. `PrintPeriod` does
not enable intermediate field files in the current time loop.

## Plotting

Create a Python environment and install the plotting dependencies:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r postprocessing/requirements.txt
```

Save density, temperature, pressure, and velocity plots to `results/plots/`:

```bash
python postprocessing/plot_field.py
```

For runs with active rotation, this also saves `dsmc_rotational_temperature.png`,
showing rotational temperature in kelvin. Active vibration adds
`dsmc_vibrational_temperature.png`. These read `Trot` and `Tvib` directly from
the combined field. Older eight-column runs still use `DSMC2D_Rotation.plt`
and `DSMC2D_Vibration.plt` from the same run. Keep the JSON metadata beside the
field file. The default run is selected by `WALL_MODEL` in
`postprocessing/plot_cli.py`; pass another `DSMC2D_Field.plt` path to change it.

Save temperature and pressure plots along the grid column closest to a chosen
`x` coordinate:

```bash
python postprocessing/plot_x.py --x -5
```

Compare the recreated diffuse run with its saved SPARTA profile:

```bash
python postprocessing/compare_runs.py
```

The defaults compare `results/diffuse/DSMC2D_Field.plt` with
`sparta_results/sparta_y_x_-5_diffuse.plt` along y at x = -5 m. A four-panel figure
shows number density, translational temperature, pressure, and in-plane speed.
The script also saves paired profile samples as CSV and relative L2 errors and
mean biases as JSON in `results/plots/comparison/`.

Choose different saved files or a different profile explicitly:

```bash
python postprocessing/compare_runs.py --dsmc results/diffuse \
  --sparta sparta_results/sparta_y_x_-5_diffuse.plt --axis y --position -5
```

Both profiles must sample the same physical line and coordinates. Error metrics
use finite paired samples without rescaling. The relative L2 error is
`100 * norm(DSMC - SPARTA) / norm(SPARTA)`; mean bias is
`100 * mean(DSMC - SPARTA) / mean(SPARTA)`.

For single-field plots, select `WALL_MODEL = "specular"`, `"diffuse"`, or `"cll"` near
the top of `postprocessing/plot_cli.py`, or pass the field path explicitly:

```bash
python postprocessing/plot_field.py results/diffuse/DSMC2D_Field.plt
```

The other SPARTA exports remain in `sparta_results/`. SPARTA profiles use the
original eight field columns in SI units and two header lines.

SPARTA values are plotted without density rescaling. Its export has no simulation
metadata, so match freestream density, geometry, angle, wall model, and sampling
settings yourself before interpreting agreement with the DSMC results.

Plots use a noninteractive backend, so saving also works when desktop display
access is unavailable. You can override the default output directory:

```bash
python postprocessing/plot_field.py --output-dir results/plots
```

The field plot masks the obstacle interior using the saved JSON metadata without
drawing a box overlay. If metadata
is absent, it assumes the default 6 m × 6 m box at the origin. Old circular-obstacle
results should be plotted with the earlier plotting script; generate a new run
for the box geometry.
Use `--help` on either script to see its options.

## Tests

The build includes checks for face and corner intersections, grazing trajectories,
initial particle exclusion, flow-angle calculations, outgoing wall reflections,
and Larsen–Borgnakke conservation, partition statistics, closed-gas equilibration,
thermal rotation and vibration, quantum-level populations, wall accommodation,
sampling, and MPI datatype transfers. Boundary injection checks cover incoming
flux, velocity distributions, arrival times, internal energies, obstacle impacts,
and particle ownership with one and four MPI processes. Periodic checks cover
corner crossings, multiple wraps, mixed open/periodic faces, obstacle impacts after
wrapping, and conservation through MPI transfers:

```bash
ctest --test-dir build --output-on-failure
```

With the Python plotting dependencies installed, check profile extraction and
comparison validation:

```bash
python -m unittest discover -s tests -p 'test_*.py'
```

## Project layout

```text
DSMC_erlend/
├── CMakeLists.txt
├── include/          # Data types, constants, module interfaces, shared state
├── src/              # Entry point and solver implementations
├── rng/              # Random number generators
├── postprocessing/   # Python plotting scripts and requirements
├── sparta_results/   # SPARTA reference exports for comparison
├── tests/            # Geometry and wall-reflection checks
├── results/          # Generated field data and plots
├── build/            # Generated build files and executable
└── .vscode/          # IntelliSense configuration
```

| Module | Responsibility |
| --- | --- |
| `Simulation` | MPI lifecycle and time loop |
| `Initialization` | Time/gas/sampling parameters, derived gas properties, and initial conditions |
| `Boundary` | Particle injection, physical boundaries, motion, and wall reflection |
| `Geometry` | Domain/grid/obstacle settings, cell dimensions, indexing, and obstacle exclusion |
| `Collision` | Binary collision selection, scattering, rotational and vibrational energy exchange |
| `Sampling` | Accumulate moments and write field output |
| `MPIManager` | Domain decomposition, particle exchange, and field gathering |

The mathematical Gamma function used during setup is a private helper in
`src/Initialization.cpp`.

## VS Code

CMake generates `build/compile_commands.json`. The checked-in IntelliSense
configuration uses it to find the same headers, MPI include paths, and compiler
definitions as the build. Configure the project with CMake before opening source
files. If stale include errors remain, run **Developer: Reload Window** from the
Command Palette.

## Version control

Commit source files, plotting scripts, dependency lists, documentation, and build
configuration. `build/`, generated files under `results/`, `.venv/`, Python
caches, and `.save` backups are ignored. `results/.gitkeep` retains an empty
results directory in a fresh checkout.
