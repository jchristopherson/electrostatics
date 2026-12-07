# electrostatics
A Fortran finite-element library for the solution of problems in electrostatics.

## Status
[![CMake](https://github.com/jchristopherson/electrostatics/actions/workflows/cmake.yml/badge.svg)](https://github.com/jchristopherson/electrostatics/actions/workflows/cmake.yml)
[![Actions Status](https://github.com/jchristopherson/electrostatics/workflows/fpm/badge.svg)](https://github.com/jchristopherson/electrostatics/actions)
[![doc-deployment](https://github.com/jchristopherson/electrostatics/actions/workflows/doc-deployment.yml/badge.svg)](https://github.com/jchristopherson/electrostatics/actions/workflows/doc-deployment.yml)

## Feature Matrix

| Category | Functionality | Status | Documentation | Examples |
|-----------|---------------|----------|---------------|----------|
| Static Analysis | 2D $-\nabla \cdot (\varepsilon \nabla \phi) = \rho$ per unit depth, sparse CSR assembly and solve | ✅ | ✅ | ✅ |
| Elements | Linear and quadratic triangles and quadrilaterals (`triangle3`, `triangle6`, `quadrilateral4`, `quadrilateral9`), mixed meshes | ✅ | ✅ | ✅ |
| Meshes | Heterogeneous element collections, named node sets and boundary edge selections | ✅ | ✅ | ✅ |
| Materials & Sources | Element-wise permittivity and volumetric charge density | ✅ | ✅ | ✅ |
| Boundary Conditions | Prescribed potential, surface charge, normal displacement flux | ✅ | ✅ | ✅ |
| Field Recovery | Nodal electric field $\mathbf{E} = -\nabla \phi$ with area-weighted averaging | ✅ | ✅ | ✅ |
| Post-Processing | Element operators for electrode charge, capacitance, and force evaluation | ✅ | ✅ | ✅ |
| Gmsh Input | ASCII MSH 2.x and 4.1 import with physical-group boundaries | ✅ | ✅ | ✅ |
| ParaView Output | VTK XML unstructured grid (`.vtu`) with potential and field | ✅ | ✅ | ✅ |
| CSV Output | Nodal coordinates, potential, and field | ✅ | ✅ | ✅ |
| Parallel Execution | OpenMP element integration and field recovery, progress callbacks | ✅ | ✅ | ✅ |
| Extensibility | Custom elements, boundary conditions, and output writers | ✅ | ✅ | ❌ |
| Robin Boundaries | Mixed potential/flux conditions | ❌ | ❌ | ❌ |
| Nonlinear Materials | Field-dependent permittivity | ❌ | ❌ | ❌ |
| Transient Analysis | Conductive electroquasistatic charge relaxation | ❌ | ❌ | ❌ |
| 3D Analysis | Solid elements and 3D solver | ❌ | ❌ | ❌ |

## Documentation
- [Fortran API documentation](https://jchristopherson.github.io/electrostatics/)

The [Usage](#usage) section below describes the solver, mesh, boundary-condition,
input, and output interfaces. Complete example programs, with representative
plots, are described in the [Examples](#examples) section at the end of this
document.

## Building

### Prerequisites
- A Fortran compiler with Fortran 2018 support.
- CMake 3.24+ for the CMake workflow.
- fpm for the FPM workflow.
- An OpenMP-capable Fortran compiler and runtime.
- BLAS and LAPACK available to the linker (required by the FPM build configuration).
- Optional, for the [comb-drive example](#mems-comb-drive-actuator): Python with the
  `gmsh` package, and [ParaView](https://www.paraview.org/).

### Build With CMake
Configure and build from the repository root:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
```

Useful CMake options:
- `-DBUILD_TESTING=ON` to build test targets.
- `-DBUILD_ELECTROSTATICS_EXAMPLES=ON` to build example programs.
- `-DBUILD_SHARED_LIBS=ON` to build shared libraries.

Run tests (if enabled):

```sh
ctest --test-dir build --output-on-failure
```

Install the library:

```sh
cmake --install build --prefix <install-prefix>
```

### Build With FPM
From the repository root:

```sh
fpm build --profile release
```

Run tests:

```sh
fpm test
```

Install:

```sh
fpm install --prefix <install-prefix>
```

FPM resolves the package dependencies declared in `fpm.toml` automatically.

## Contributing
Contributors should follow the [style guide](STYLE_GUIDE.md) for Fortran source, tests, and documentation comments.

## Quick Start

### Use From FPM
Add `electrostatics` to your `fpm.toml` dependencies:

```toml
[dependencies]
electrostatics = { git = "https://github.com/jchristopherson/electrostatics.git" }
```

Then build and run your project:

```sh
fpm build
fpm run
```

### Use From CMake
If `electrostatics` is installed and discoverable via `CMAKE_PREFIX_PATH`, link it as a package:

```cmake
find_package(electrostatics REQUIRED)
target_link_libraries(your_target PRIVATE electrostatics::electrostatics)
```

If you prefer vendoring it directly, add it as a subdirectory and link the target:

```cmake
add_subdirectory(path/to/electrostatics)
target_link_libraries(your_target PRIVATE electrostatics)
```

### Minimal Program
The following program solves a single-element problem whose solution is
$\phi = x$ volts, then writes ParaView and CSV output.

```fortran
program example
    use iso_fortran_env, only : real64
    use electrostatics, only : finite_element_mesh, quadrilateral4, &
        boundary_condition_set, potential_condition, &
        surface_charge_condition, solve_static, recover_electric_field, &
        vtu_writer, csv_writer
    implicit none
    type(finite_element_mesh) :: mesh
    type(quadrilateral4) :: element
    type(boundary_condition_set) :: conditions
    type(potential_condition) :: potential_bc
    type(surface_charge_condition) :: charge_bc
    type(vtu_writer) :: vtu
    type(csv_writer) :: csv
    real(real64) :: xy(2,4), phi(4), field(2,4)
    real(real64), parameter :: eps = 8.8541878128d-12

    xy = reshape([0.0d0, 0.0d0, &
                  1.0d0, 0.0d0, &
                  1.0d0, 1.0d0, &
                  0.0d0, 1.0d0], [2,4])
    call mesh%initialize(xy, 1)
    call element%initialize([1,2,3,4])
    call mesh%assign_element(1, element)
    call mesh%define_node_set("left", [1,4])
    call mesh%define_boundary("right", reshape([2,3], [2,1]))
    call potential_bc%on_boundary("left", 0.0d0)
    call conditions%add(potential_bc)
    call charge_bc%on_boundary("right", eps)
    call conditions%add(charge_bc)
    call solve_static(mesh, [eps], [0.0d0], conditions, phi)
    call recover_electric_field(mesh, phi, field)
    call vtu%write("potential.vtu", mesh, phi, field)
    call csv%write("potential.csv", mesh, phi, field)
end program
```

## Usage

### Static Solver
`solve_static` solves the 2D equation

$$
-\nabla \cdot \left( \varepsilon \nabla \phi \right) = \rho
$$

per unit out-of-plane depth, where $\phi$ is the potential, $\varepsilon$ the
permittivity, and $\rho$ the charge density. The solver is
unit agnostic: the units of permittivity, charge density, and coordinates must
simply be consistent. In SI units permittivity is absolute (F/m), charge
density is volumetric (C/m³), coordinates are in metres, and potential is in
volts. Expressing a micro-scale model in micrometres, with permittivity in
F/µm, keeps values closer to unity. Materials and charge density are constant
within each element. Prescribed nodal potentials and constant-per-edge surface
charge or normal displacement flux are supported; unspecified boundary fluxes
are zero. Every connected mesh component must contain a prescribed node.

The optional `progress` callback is called on the caller's thread, with
`stage`, `completed`, and `total` arguments. Stages are `elements`,
`assembly`, and `solve`; each has a start and end event. Element integration
and assembly also report intermediate progress on large meshes. The sparse
solve currently only reports its start and end.

### Meshes and Elements
`finite_element_mesh` owns coordinates and a heterogeneous collection of
`finite_element` objects. Built-in `triangle3`, `triangle6`, `quadrilateral4`
and `quadrilateral9` elements can be mixed in one conforming mesh, with
counterclockwise Gmsh node ordering. The mesh checks matching shared edge
interpolation nodes, but callers must also ensure that there are no hanging
nodes, overlapping cells or other geometric topology defects. The built-in
geometry is isoparametric, and a four-point
Gauss rule in each reference direction is used (with a Duffy transform for
triangles). Jacobians are checked at the integration points; users must also
ensure curved elements are valid everywhere. Elements are integrated in
parallel with OpenMP; assembly uses sparse CSR storage and linalg's sparse
linear solver. The post-solve residual norm must be at most
$\sqrt{\epsilon_{\text{mach}}}$ times the right-hand-side norm, where
$\epsilon_{\text{mach}}$ is the machine precision.

Element slots and node indices are one-based; material and charge arrays
follow element-slot order. Use `mesh%boundary_nodes(name)` and
`mesh%boundary_edges(name)` to obtain copies of a named selection. A node set
need not be an exterior boundary; an edge selection must contain distinct
exterior 2- or 3-node edges in Gmsh order (endpoints, then midpoint). A named
edge selection has one interpolation order; use multiple selections and
conditions when necessary. If coordinates or element slots are changed after
selections are defined, update the selections to match the revised mesh.

### Boundary Conditions
Boundary conditions are separate from the mesh. `potential_condition` selects
nodes with `on_boundary` or `on_nodes`; `surface_charge_condition` and
`normal_displacement_condition` select edges with `on_boundary` or `on_edges`.
Each condition supplies one constant value. A condition set owns copies added
with `add`; changing the original condition does not change the set. Use
`clear` and add updated conditions for another solve. Prescribed potentials
at a shared node must agree; flux loads accumulate. Positive surface charge
contributes positively to the load. Positive outward $\mathbf{D} \cdot \mathbf{n}$
contributes negatively, since $\mathbf{D} = -\varepsilon \nabla \phi$. Curved edges use four-point
Gauss quadrature and must be regular everywhere; only quadrature points are
checked. Boundary loads at fixed nodes affect reactions, which the solver
does not return.

### Gmsh Input
`gmsh_file` reads ASCII Gmsh MSH 2.x and 4.1 files and imports their supported
triangle and quadrilateral elements into a `finite_element_mesh`. Named
one-dimensional physical groups are imported as named boundary edge
selections. Supported cells are linear and quadratic triangles and
quadrilaterals; other surface element orders and binary MSH files are rejected.
The node order from the file is retained, and Gmsh node tags are translated to
the mesh's one-based node indices.

```fortran
use electrostatics, only : finite_element_mesh, gmsh_file
type(gmsh_file) :: input
type(finite_element_mesh) :: mesh

call input%read("model.msh")
call input%import_mesh(mesh)
```

Apply boundary conditions to imported physical groups with the existing
`on_boundary` interfaces, for example `potential_bc%on_boundary("left", 0.0d0)`.
All imported boundary groups must consist of exterior edges of a consistent
interpolation order.

### ParaView and CSV Output
`recover_electric_field` computes the electric field $\mathbf{E} = -\nabla \phi$ at the
interpolation nodes of each 2D element, then averages contributions at
shared nodes using element area as the weight. Its units are those of the
potential divided by those of the coordinates (V/m for SI models). This nodal
field is intended for visualization: averaging smooths discontinuities at
material interfaces and conductor corners. Do not use it as a one-sided flux
or stress estimate. Every mesh node must belong to an element.

`vtu_writer%write` writes an ASCII VTK XML unstructured grid with a nodal scalar
named `potential` in volts. Its optional `electric_field` argument writes
point vectors named `electric_field`. Pass a `(2, node count)` array
to write zero z components, or a `(3, node count)` array for three-component
vectors. Calls without the argument write potential only.
Open the resulting `.vtu` file directly in ParaView. The writer preserves the
supported linear and quadratic triangle and quadrilateral cell types and
Gmsh node ordering, including mixed-cell meshes, and converts connectivity to
zero-based VTK indices. Coordinates may have two components (zero z is
written) or three components for an embedded surface mesh.

The output path is replaced if it already exists. Invalid inputs and file
errors cause `error stop`; a failed write may leave an incomplete file. The
writer does not output time-series metadata.

`csv_writer%write` writes one row per node with one-based node number,
coordinates, potential, and optional field components. Column names carry
SI unit labels. CSV contains nodal data only, not connectivity. Like VTU
output, it replaces an existing destination and reports I/O errors.

For equipotential lines, apply ParaView's **Contour** filter to the dataset,
select the point-data array `potential`, and enter the desired contour values
in volts. In a 2D mesh the filter creates lines; the VTU stores the nodal
potential, not precomputed contour geometry. The contours can be displayed
alongside glyphs or streamlines.

In ParaView, select the dataset and apply **Glyph** with `electric_field` as
the orientation and scale array to display arrows. Adjust the scale factor
and glyph sampling for the geometry. For field lines, apply **Stream Tracer**,
select `electric_field` as the vector array, and place the seed source inside
the air mesh; the arrows and lines follow the field from higher to lower
potential. For a planar mesh, enable surface streamlines if that option is
available. Use integration steps small enough to resolve narrow gaps. A
**Calculator** filter with `mag(electric_field)` gives the field magnitude.

### Extending the Library
Custom elements may extend `finite_element` and implement its deferred
topology, local operator, field and VTK-type methods. Custom conditions may
extend `boundary_condition` and implement `apply`; custom output formats may
extend `solution_writer`. Element operators can also be evaluated directly
through `element%matrices`. A custom element's connectivity must use the node
order expected by its VTK cell type. Element `matrices` and `field` implementations
must be safe to call concurrently for different elements, because the solver
and field recovery use OpenMP. Public routines terminate with `error stop` on
invalid inputs or detected failures.

### Planned Work and Limitations
Robin boundaries, nonlinear materials, 3D solving, and transient analysis are
not yet implemented. The intended transient model is
conductive electroquasistatic
charge relaxation. The existing diffeq, nonlin and autodiff dependencies are
not yet used by the static solver.

## Examples

### MEMS Parallel-Plate Actuator
The [`mems_parallel_plate`](examples/mems_parallel_plate.f90) example solves
for the field around two 2 mm long, 10 µm thick conducting electrodes, with a
4 µm face-to-face gap, held at 0 and 300 V. The model is in SI units. The
conductor interiors are omitted from the structured `quadrilateral4` air mesh
and each electrode perimeter is equipotential. The model includes in-plane
fringing and applies zero normal flux at an outer boundary 20 gaps away. The
20 µm electrode dimension is treated as an out-of-plane depth. This 2D
extrusion does not model fringing at the ends of that depth or mechanical
deformation.

The example obtains electrode charge from the finite-element reactions and
capacitance from $C = Q/V$. It integrates the one-sided Maxwell stress on both
faces of the upper plate to report the attractive force. It also prints ideal
parallel-plate estimates for comparison and writes `mems_parallel_plate.vtu`
and `mems_parallel_plate.csv` to `examples/output/`, relative to the working
directory, replacing existing files with those names.

```sh
cmake -S . -B build -DBUILD_ELECTROSTATICS_EXAMPLES=ON -DBUILD_TESTING=ON
cmake --build build --target mems_parallel_plate
ctest --test-dir build -R mems_parallel_plate_example --output-on-failure
```

In ParaView the excluded conductor interiors appear as holes in the air mesh.
The file includes both potential and recovered electric-field vectors. For
equipotentials, try contour values of 50, 100, 150, 200, and 250 V; the
150 V contour crosses the center of the gap. For field lines, a line seed
from `(0.0001, 0.00000215, 0)` to
`(0.0019, 0.00000215, 0)` metres lies inside the gap. In Stream Tracer, use
length units for integration steps and try an initial step of `1e-7` m and
a maximum step of `2e-7` m; adjust the propagation length and seed density
as needed. A glyph scale factor near `1e-14` is a useful starting point when
scaling arrows by the field magnitude.

The sharp plate corners and finite outer boundary make these results approximate.
For the supplied mesh, doubling the subdivisions changed capacitance by about
0.005% and force by 0.02%; doubling the padding changed capacitance by about
0.05% and force by less than 0.01%. Repeat such checks when changing the
geometry or seeking tighter accuracy.

The plot below shows the field magnitude and the 50 to 250 V equipotentials at
the free end of the plates. The field is uniform at
$V/g = 300\ \text{V} / 4\ \mu\text{m} = 75\ \text{V}/\mu\text{m}$
within the gap and fringes around the plate ends.

![Parallel-plate field magnitude at the plate ends](images/mems_parallel_plate_field.png)

### MEMS Comb-Drive Actuator
The [complete](examples/complete) example illustrates a front-to-back
workflow: the Python Gmsh API builds the mesh, the library solves it, and
ParaView is used to analyze the results. The model is a plan view of a lateral
comb-drive actuator with a 20 µm device thickness:

- a 200 µm × 100 µm sled, suspended at its corners by four folded flexures,
  each 2 µm wide and 50 µm long, ending in anchors;
- 8 rotor fingers on one end of the sled interdigitated with 9 stator fingers,
  each 4 µm wide and 25 µm long, with a 2 µm gap and 15 µm overlap;
- air extending 200 µm beyond the device on all sides.

[`mesh_builder.py`](examples/complete/mesh_builder.py) uses the OpenCASCADE
kernel to subtract the conductors from the air region and writes a quadratic
(`triangle6`/`line3`) MSH 4.1 mesh, refined near the conductor edges. The
conductor outlines become the `stator_electrode` and `rotor_electrode`
physical groups, and the outer edge becomes `outer`. The model is built in
micrometres. Because the solver is unit agnostic,
[`comb_drive_example.f90`](examples/complete/comb_drive_example.f90) keeps
the coordinates in µm and uses the permittivity of free space in F/µm, so the
potential is in V and the electric field is in V/µm. The stator is held at
300 V, the rotor (sled, fingers, flexures, and anchors) at 0 V, and the outer
boundary has zero normal flux.

The driver reports the electrode charges in fC, the capacitance in fF, and the
electrostatic force on the rotor in µN, alongside ideal parallel-plate comb
estimates that neglect fringing. The force is evaluated by virtual work. At
constant potential, the force on the rotor is the derivative of the
co-energy with respect to a rigid rotor displacement $\mathbf{u}$:

$$
\mathbf{F} = \frac{\partial W^{\ast}}{\partial \mathbf{u}}, \qquad
W^{\ast} = \frac{t}{2} \boldsymbol{\phi}^{T} \mathbf{K} \boldsymbol{\phi}
$$

where $t$ is the out-of-plane depth and $\mathbf{K}$ the assembled stiffness
matrix. Only elements touching the rotor change when its boundary nodes are
displaced, so the derivative is a central difference of those element
matrices. Unlike a surface
Maxwell-stress integral of the recovered nodal field, this is not degraded by
the field singularities at the finger corners, where most of the axial force
originates. The ideal comb, with $N$ rotor fingers, gap $g$, and overlap
$x_0$, has

$$
C_{\text{ideal}} = \frac{2 N \varepsilon_0 t x_0}{g}, \qquad
F_{\text{ideal}} = \frac{1}{2} V^2 \frac{\partial C_{\text{ideal}}}{\partial x_0}
= \frac{N \varepsilon_0 t V^2}{g}
$$

| Quantity | Finite element | Ideal comb |
|----------|----------------|------------|
| Capacitance | 28.1 fF | 21.3 fF |
| Force along the comb axis | 61.0 µN | 63.8 µN |
| Transverse force | 0.02 µN | 0 µN |

Fringing at the finger tips, the backbone, and the sled adds capacitance
that changes little with engagement, so the total capacitance is well above
the ideal value while the axial force remains close to it. The rotor and
stator charges balance to about 2e-8. Halving the minimum element size
changes the capacitance by about 0.1% and the force by about 1.5%.

Run the workflow from the repository root:

```sh
python examples/complete/mesh_builder.py
cmake -S . -B build -DBUILD_ELECTROSTATICS_EXAMPLES=ON
cmake --build build --target comb_drive_example
./build/examples/comb_drive_example
```

The mesh, `comb_drive.vtu`, and `comb_drive.csv` are written to
`examples/complete/output/`. Coordinates in these files are in µm and the
field is in V/µm; the CSV column headers carry the writer's SI labels. Open
`comb_drive.vtu` in ParaView to analyze the
results. [`analyze_comb_drive.py`](examples/complete/analyze_comb_drive.py) is
an optional `pvpython` script that renders the potential and field magnitude
near the comb.

The overview below shows the potential and equipotentials in 30 V steps over
the entire model. The sled, flexures, and rotor fingers are at 0 V, and the
field is concentrated around the comb on the right-hand end of the sled.

![Comb-drive potential](images/comb_drive_potential.png)

The close-up shows the field magnitude between the fingers. It is nearly
uniform at $V/g = 300\ \text{V} / 2\ \mu\text{m} = 150\ \text{V}/\mu\text{m}$
in the overlap region, with peaks at the
finger corners and a rapid decay beyond the finger tips.

![Comb-drive field magnitude between the fingers](images/comb_drive_field.png)
