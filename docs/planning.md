# Plan a simulation

A small number of values set the cost, the memory, and the noise of a run. This page says what each value does in
the code, and how you measure the cost of your own run. It gives no recommended values, because they depend on the
model. [Reference costs](#reference-costs) gives the cost of two production runs.
[Example: a nebular spectrum](example.md) shows the effect of some of these values on a small model.

## The values

| Value | Where | What it sets |
| --- | --- | --- |
| `NUM_PACKETS` | `artisoptions.h` | the memory of the packets, the work of the propagation, and the noise |
| `ntimesteps`, `tmin_days`, `tmax_days` | `input.txt`, lines `#  1:` and `#  3:` | the time grid |
| `timestep_start`, `timestep_finish` | `input.txt`, line `#  2:` | the timesteps of this job |
| `num_lte_timesteps` | `input.txt`, line `# 18:` | the timesteps that solve the gas state in LTE |
| `optical_depth_is_thick`, `num_grey_timesteps` | `input.txt`, line `# 19:` | the grey treatment of the first timesteps |
| the rank count | `mpirun -np` or the job script | the share of the packets and of the cells of each rank |
| the level limits | `compositiondata.txt` and `ION_NLEVELS_EXCITED_NLTE` | the memory of the atomic data and the size of the NLTE solution |
| the grid | `model.txt` and `CUBOID_NCOORDGRID_X`, `_Y`, `_Z` | the number of cells |

[Input files](inputfiles.md) describes `input.txt`, and [Compile-time options](options.md) describes each option.

## The packets

`sn3d` divides [NUM_PACKETS](options.md#num_packets) between the {term}`ranks <rank>`.
If the division has a remainder, the first ranks each get one extra packet.
For example, with 10 packets and 3 ranks, rank 0 gets 4 packets and the other ranks get 3 each.
The log of each rank gives the initial count and the memory of its packets.

```text
Simulation propagates 2500000 packets on this rank (total 1e+07 with nprocs 4)
[info] mem_usage: packets occupy 572.205 MB
```

These lines come from the run of [Example: a nebular spectrum](example.md). The size of a packet depends on the
build, so read the value from your log.

Each rank also writes its packets to a {term}`restart file`, `packets_nnnn_ts*.tmp`, which has approximately the size
of its packets in memory. `sn3d` removes the files of the previous timestep only after it writes the new files,
so the model folder needs space for two sets.

The spectrum of a timestep holds the escaped packets that arrive at the observer in that timestep, so their number sets
the noise of the spectrum. The relative noise of a sum of N packets of equal energy is 1/sqrt(N). The log of each rank
gives the packets that escaped during the propagation of a timestep. This count is only a guide. It counts each type of
escaped packet, also the {term}`gamma packets <gamma packet>`, and the spectrum holds only the
{term}`r-packets <r-packet>`. The light travel time also moves a packet to the timestep of its arrival:

```text
During timestep 33 on MPI process 0, 47523 pellets decayed and 48972 packets escaped. (t=220.124 [d])
```

`artistools check --frompackets <model folder>` adds a check of the packet noise.

## The time grid

`tmin_days` and `tmax_days` give the time range, and `ntimesteps` divides it. With the default
[TIMESTEP_SIZE_METHOD](options.md#timestep_size_method), the timesteps are equal in the logarithm of the time, so
each timestep is wider than the timestep before it by the same factor. The other schemes use a constant width for
all or for a part of the range. `timesteps.out` lists the start, the midpoint, and the width of each timestep.

Each timestep has one grid update, one propagation of all the packets, and one set of output (see
[How a simulation works](simulation.md)). Thus the timestep count sets these properties:

- the number of grid updates and of writes of the restart files;
- the time resolution of `spec.out` and of `light_curve.out`, because `sn3d` writes one spectrum for each timestep;
- the number of iterations of the gas state. The grid update of a timestep uses the {term}`estimators <estimator>` of
  the timestep before it, so the gas state needs some timesteps to follow a change.

With [NLTE_TIME_DEPENDENT_FIRST_TIMESTEP](options.md#nlte_time_dependent_first_timestep), the error of the time term
is first order in the ratio of the width of a timestep to its midpoint time. `sn3d` writes a warning to the log when
that ratio is above 0.1.

### The time range

The time range also sets how the packets divide over the time:

- The {term}`pellets <pellet>` decay between the first and the last time of the simulation (see
  [UNIFORM_PELLET_ENERGIES](options.md#uniform_pellet_energies)). A longer time range thus gives each interval of
  time a smaller share of the packets.
- [INITIAL_PACKETS_ON](options.md#initial_packets_on) gives a share of the packets to the energy that the ejecta
  hold at `tmin_days`. With this option, the decay times of the pellets start at the snapshot time of `model.txt`,
  and not at `tmin_days`. A pellet that decays before `tmin_days` becomes a packet of that initial energy.

For a spectrum, allow time for light to travel across the ejecta. A packet from the far side arrives later than
a packet that escapes at the same time from the near side. The [input check](running.md#check-the-input-before-a-job)
gives the range of {term}`arrival times <arrival time>` that have light from the whole model.

:::{figure} images/arrival_times.svg
:alt: A circle with one packet at its far side and one packet at its near side, on a line to the observer.

Two packets escape at the same time t from a surface with the speed v. The packet from the far side arrives later by
2 v t / c than the packet from the near side.
:::

Let $v$ be the upper limit on the speed of the escape surface and $c$ the speed of packet propagation.
For a simulation from $t_\mathrm{min}$ to $t_\mathrm{stop}$, the check uses

$$
t_\mathrm{min} (1 + v/c) \leq t_\mathrm{arrive} \leq t_\mathrm{stop} (1 - v/c).
$$

Here $t_\mathrm{stop}$ is the start of `timestep_finish`. It equals `tmax_days` only for a run that reaches the end
of the model. The propagation grid sets $v$. Each length coordinate extends to a speed of $v_\mathrm{max}$.
The most distant point on the grid sets the upper limit.

| Propagation grid | Upper limit $v$ |
| --- | --- |
| Spherical | $v_\mathrm{max}$ |
| Cylindrical | $\sqrt{2}\,v_\mathrm{max}$ |
| Cartesian | $\sqrt{3}\,v_\mathrm{max}$ |

With [FORCE_SPHERICAL_ESCAPE_SURFACE](options.md#force_spherical_escape_surface), the check also limits $v$ to
$v_\mathrm{max} + d/t_\mathrm{min}$. Here $d$ is the diagonal of a propagation cell at $t_\mathrm{min}$.

Use `sn3d -c -t <days>` to check the entire timestep of a spectrum. For example, the [Quickstart](quickstart.md)
gives a range from 0.59 to 5.23 days. A request for 5 days selects timestep 15, from 4.47 to 5.25 days.
The end of that timestep lies outside the range. [Troubleshooting](troubleshooting.md#the-results) explains how to
check the range after a run.

### The first timesteps

The first timesteps of a run use approximations:

- The first `num_lte_timesteps` timesteps solve the ionisation balance in LTE. The value must be 1 or more. With the
  Spencer-Fano solver, the first solution is at timestep `num_lte_timesteps` + 1.
- In the first `num_grey_timesteps` timesteps, a cell is thick when its grey optical depth to the outer boundary is at
  or above `optical_depth_is_thick`. A thick cell gets a {term}`grey opacity`, and its {term}`k-packets <k-packet>` emit
  from a Planck function (see [Methods and references](methods.md#the-grey-opacity-of-a-thick-cell)). The log of the
  rank names each thick cell at each timestep.
- [MULTIBIN_RADFIELD_FIRST_TIMESTEP](options.md#multibin_radfield_first_timestep) and
  [DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP](options.md#detailed_bf_estimators_first_timestep) give the first timestep
  of two methods. When `MULTIBIN_RADFIELD_FIRST_TIMESTEP` has a value, `num_lte_timesteps` must be at or below it,
  or the run stops.

The gas state changes after each of these points. [Example: a nebular spectrum](example.md#8-check-the-results) shows
the electron temperature of a cell against the timestep, and how many timesteps the solution needs to become stable
there. Make the same plot for your model.

## The ranks

Each rank does two types of work in each timestep:

- **The grid update.** `sn3d` divides the {term}`model grid cells <model grid cell>` that contain matter equally among
  the ranks, in the order of the cells. Each rank solves the state of its own cells. `modelgridrankassignments.out` and
  the log of each rank give the cells of that rank. When the rank count is at or above the number of model grid cells,
  each of the first ranks gets one cell, and the other ranks update no cell.
- **The propagation.** Each rank moves its own share of the packets through the whole grid.

The ranks wait for each other after the grid update and after the propagation. The slowest rank therefore sets the
time of a timestep. `artistools plotlogfiles <model folder>` plots the time that each rank took.

The memory of a node has two parts. The ranks of one node share most of the large arrays, so a node holds one copy
of them. Most `mem_usage` lines of these arrays have the text `(node shared memory)`. Each rank holds its own packets
and its own accumulators of the estimators. With
[DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS](options.md#detailed_bf_estimators_node_shared_accumulators), the
ranks of a node share the accumulators of the detailed bound-free estimators, and a run with more than one rank on a
node is then not reproducible.

A resumed run needs the same rank count as the run that wrote the restart files. It also needs the same binary, and
thus the same `NUM_PACKETS`, because the restart files hold the packets of the first job. `NUM_PACKETS` must be at
or above the rank count. [Running sn3d](running.md) describes the threads.

## The grid

Each model grid cell that contains matter needs one solution of the gas state at each timestep. The packets move through
the {term}`propagation cells <propagation cell>`. With [GRID_TYPE_OVERRIDE](options.md#grid_type_override), a 1D, a 2D,
or a 3D spherical model goes on a 3D Cartesian grid, and [CUBOID_NCOORDGRID_X](options.md#cuboid_ncoordgrid_x) and the
two other values set the size of that grid. The number of solutions of the gas state stays the same, because more than
one propagation cell then shares one model grid cell. A model grid cell that holds the centre of no propagation cell is
the exception. It becomes an empty cell and gets no solution, so use a grid that is fine enough for the thinnest cell of
the model.

## The atomic data and the NLTE levels

Column 5 of `compositiondata.txt` limits the levels that a run reads for each ion (see
[Example: a nebular spectrum](example.md)). The limit sets the number of lines, and thus the memory of the line list
and of the transition lists. That page gives the memory and the wall time for three limits. The log lists the
levels, the lines, and the bound-free transitions of each ion after it reads the atomic data:

```text
[info]  in total 12 ions, 5263 levels (4262 ionising), 519292 lines, 14780 photoionisation transitions
```

[ION_NLEVELS_EXCITED_NLTE](options.md#ion_nlevels_excited_nlte) sets the number of excited levels of each ion in
full NLTE. The NLTE solver puts these levels of all the ions of an element into one rate matrix (see
[Methods and references](methods.md#the-nlte-populations)), so the option sets most of the size of that matrix. The
log gives
the sum of the excited NLTE levels and of the superlevels over all ions:

```text
[info] Total NLTE levels: 1008, of which 11 are superlevels
```

## Reference costs

The notes of each [release](https://github.com/artis-mcrt/artis/releases) give the core hours of two production runs.
This table holds the values of the release `v2026.11.9`. Both runs used 960 cores of AMD EPYC 9654 processors on the
Virgo cluster:

| Model | Mode | Time range [days] | `NUM_PACKETS` | Core hours |
| --- | --- | --- | --- | --- |
| a Type Ia supernova model, `sim2010` in the release notes | classic | 2 to 120 | 5e8 | 4355 |
| the W7 model of Shingles et al. (2022), MNRAS, 512, 6150-6163, doi:10.1093/mnras/stac902 | NLTE nebular | 150 to 410 | 2e9 | 1156 |

Use these values only as a first estimate. The cost changes with the model, the grid, the level limits, and the
timestep count, and the release notes do not give the timestep count of these runs. The cost also changes between
versions of the code. Measure the cost of your own run as the next section describes.

## Measure the cost of your run

Measure the cost with a short run before you ask for the full allocation:

1. Set `timestep_finish` to a small value, so that the job stops early. Give a stop value that is after the first
   timesteps of [The first timesteps](#the-first-timesteps). A timestep in LTE solves no NLTE populations and no
   Spencer-Fano equation, so it does not show the time of a later timestep.
2. Use the same number of ranks on each node as the full run. The memory of a node depends on it.
   With fewer ranks in total, each rank holds more packets. To find the largest packet count per rank,
   divide `NUM_PACKETS` by the total rank count. Round the result up to the next integer.
3. Run `sn3d`, and read the log of rank 0.

The log gives these values:

- The memory of the packets and of each large array:

    ```sh
    grep mem_usage output_0-0.txt
    ```

- The progress line estimates the time for the remaining timesteps from the time of the last timestep. This
  excerpt shows the estimate.

    ```text
    timestep 23 is complete (24 of 50 timesteps of the model) after 0.00 hours. If each timestep takes this time, the remaining 26 requested timesteps take 0.01 hours.
    ```

- The core hours of the job, in the last line of the log:

    ```text
    sn3d finished (job: pktprop ts 0 to ts 49 grid-preprop, 0.017 wallclock hours * 4 processes * 1 threads = 0.069 core hours)
    ```

`artistools corehours <model folder>` sums the core hours of all the jobs of a model folder.

To continue after the short run, set `timestep_finish` in `input.txt` to the number of timesteps, and start `sn3d`
again. `input.txt` already holds the start timestep and the continuation flag. The new job propagates the last
timestep of the short run again (see [Input files](inputfiles.md)).

For a run in several jobs, allow time for the first propagation and the grid update of the second timestep.
Then `sn3d` writes new restart files and [tests the remaining wall time](running.md#a-simulation-in-several-jobs).

Next: [Runs on a cluster](clusters.md).
