# electrostatics

An in-development Fortran finite-element library for electrostatics.

## Current capabilities

`solve_static` solves the 2D equation
`-div(epsilon * grad(phi)) = rho` per unit out-of-plane depth. Permittivity
is absolute (F/m), charge density is volumetric (C/m³), coordinates are in
metres, and potential is in volts. Materials and charge density are constant
within each element. Prescribed nodal potentials and constant-per-edge surface
charge or normal displacement flux are supported; unspecified boundary fluxes
are zero. Every connected mesh component must contain a prescribed node.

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
linear solver. The post-solve residual norm must be at most `sqrt(epsilon)`
times the right-hand-side norm, where `epsilon` is the machine precision.

The optional `progress` callback is called on the caller's thread, with
`stage`, `completed`, and `total` arguments. Stages are `elements`,
`assembly`, and `solve`; each has a start and end event. Element integration
and assembly also report intermediate progress on large meshes. The sparse
solve currently only reports its start and end.

For example:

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

The example's solution is `phi = x` volts. Element slots and node indices are
one-based; material and charge arrays follow element-slot order. Use
`mesh%boundary_nodes(name)` and `mesh%boundary_edges(name)` to obtain copies
of a named selection. A node set need not be an exterior boundary; an edge
selection must contain distinct exterior 2- or 3-node edges in Gmsh order
(endpoints, then midpoint). A named edge selection has one interpolation order;
use multiple selections and conditions when necessary.
If coordinates or element slots are changed after selections are defined,
update the selections to match the revised mesh.

## Gmsh input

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

Boundary conditions are separate from the mesh. `potential_condition` selects
nodes with `on_boundary` or `on_nodes`; `surface_charge_condition` and
`normal_displacement_condition` select edges with `on_boundary` or `on_edges`.
Each condition supplies one constant value. A condition set owns copies added
with `add`; changing the original condition does not change the set. Use
`clear` and add updated conditions for another solve. Prescribed potentials
at a shared node must agree; flux loads accumulate. Positive surface charge
contributes positively to the load. Positive outward `D dot n` contributes
negatively, since `D = -epsilon * grad(phi)`. Curved edges use four-point
Gauss quadrature and must be regular everywhere; only quadrature points are
checked. Boundary loads at fixed nodes affect reactions, which the solver
does not return.

Custom elements may extend `finite_element` and implement its deferred
topology, local operator, field and VTK-type methods. Custom conditions may
extend `boundary_condition` and implement `apply`; custom output formats may
extend `solution_writer`. Element operators can also be evaluated directly
through `element%matrices`. A custom element's connectivity must use the node
order expected by its VTK cell type. Element `matrices` and `field` implementations
must be safe to call concurrently for different elements, because the solver
and field recovery use OpenMP. Public routines terminate with `error stop` on
invalid inputs or detected failures.

## ParaView output

`recover_electric_field` computes the electric field `E = -grad(phi)` in V/m
at the interpolation nodes of each 2D element, then averages contributions at
shared nodes using element area as the weight. This nodal field is intended
for visualization: averaging smooths discontinuities at material interfaces
and conductor corners. Do not use it as a one-sided flux or stress estimate.
Every mesh node must belong to an element.

`vtu_writer%write` writes an ASCII VTK XML unstructured grid with a nodal scalar
named `potential` in volts. Its optional `electric_field` argument writes
point vectors named `electric_field` in V/m. Pass a `(2, node count)` array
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
coordinates in metres, potential in volts, and optional field components in
V/m. Column names carry units. CSV contains nodal data only, not connectivity.
Like VTU output, it replaces an existing destination and reports I/O errors.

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
available. Use integration steps small enough to resolve narrow gaps.

## MEMS parallel-plate example

The `mems_parallel_plate` example solves for the field around two 2 mm long,
10 µm thick conducting electrodes, with a 4 µm face-to-face gap, held at 0
and 300 V. The conductor interiors are omitted from the air mesh and each
electrode perimeter is equipotential. The model includes in-plane fringing
and applies zero normal flux at an outer boundary 20 gaps away. The 20 µm
electrode dimension is treated as an out-of-plane depth. This 2D extrusion
does not model fringing at the ends of that depth or mechanical deformation.

The example obtains electrode charge from the finite-element reactions and
capacitance from `Q/V`. It integrates the one-sided Maxwell stress on both
faces of the upper plate to report the attractive force. It also prints ideal
parallel-plate estimates for comparison and writes `mems_parallel_plate.vtu`
and `mems_parallel_plate.csv` in the current directory, replacing existing
files with those names. In
ParaView the excluded conductor interiors appear as holes in the air mesh.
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

```sh
cmake -S . -B build -DBUILD_ELECTROSTATICS_EXAMPLES=ON -DBUILD_TESTING=ON
cmake --build build --target mems_parallel_plate
ctest --test-dir build -R mems_parallel_plate_example --output-on-failure
```

Run the built `mems_parallel_plate` executable from the directory in which
the VTU file should be written, then open that file in ParaView.

## Planned work and limitations

Robin boundaries, nonlinear materials, 3D solving, and transient analysis are
not yet implemented. The intended transient model is
conductive electroquasistatic
charge relaxation. The existing diffeq, nonlin and autodiff dependencies are
not yet used by the static solver.

## Build and test

```sh
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build --output-on-failure
```
