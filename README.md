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

Meshes are provided as arrays. Each call accepts a single element type:
3- or 6-node triangles, or 4- or 9-node quadrilaterals, with counterclockwise
Gmsh node ordering. The geometry is isoparametric, and a four-point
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
    use electrostatics, only : solve_static, set_potential, &
        add_surface_charge, recover_electric_field, write_vtu
    implicit none
    real(real64) :: xy(2,4), phi(4), field(2,4), prescribed(4), boundary_load(4)
    real(real64) :: permittivity(1), charge(1), surface_charge(1)
    integer :: elements(4,1), edges(2,1)
    logical :: fixed(4)

    xy = reshape([0.0d0, 0.0d0, &
                  1.0d0, 0.0d0, &
                  1.0d0, 1.0d0, &
                  0.0d0, 1.0d0], [2,4])
    elements(:,1) = [1, 2, 3, 4]
    edges(:,1) = [2, 3]
    permittivity = 8.8541878128d-12
    charge = 0.0d0
    fixed = .false.
    prescribed = 0.0d0
    boundary_load = 0.0d0
    call set_potential([1,4], 0.0d0, fixed, prescribed)
    surface_charge = permittivity
    call add_surface_charge(xy, edges, surface_charge, boundary_load)
    call solve_static(xy, elements, permittivity, charge, fixed, &
        prescribed, phi, boundary_load=boundary_load)
    call recover_electric_field(xy, elements, phi, field)
    call write_vtu("potential.vtu", xy, elements, phi, field)
end program
```

The example's solution is `phi = x` volts. `set_potential` can be called for
multiple node sets; assignments to the same node must agree. Boundary loads
accumulate across calls. `add_surface_charge` accepts one density in C/m² per
edge, with positive density contributing positively to the load. Alternatively,
`add_normal_displacement` accepts outward `D dot n` in C/m²; because
`D = -epsilon * grad(phi)`, positive outward displacement contributes
negatively to the load. The caller must supply actual exterior edges without
unintended duplicates, matching the interpolation order of the adjacent
elements. Each call accepts two-node edges or three-node quadratic edges in
Gmsh order (endpoints, then midpoint). Curved edges use four-point Gauss
quadrature and must be regular everywhere; only quadrature points are checked.
Boundary loads at fixed nodes affect reactions, which the current solver does
not return.

`element_matrices` is also available for applications that need individual
element stiffness and charge vectors. Public routines terminate with
`error stop` on invalid inputs or detected solver failures.

## ParaView output

`recover_electric_field` computes the electric field `E = -grad(phi)` in V/m
at the interpolation nodes of each 2D element, then averages contributions at
shared nodes using element area as the weight. This nodal field is intended
for visualization: averaging smooths discontinuities at material interfaces
and conductor corners. Do not use it as a one-sided flux or stress estimate.
Every mesh node must belong to an element.

`write_vtu` writes an ASCII VTK XML unstructured grid with a nodal scalar
named `potential` in volts. Its optional `electric_field` argument writes
point vectors named `electric_field` in V/m. Pass a `(2, node count)` array
to write zero z components, or a `(3, node count)` array for three-component
vectors. Existing calls without the argument write potential only.
Open the resulting `.vtu` file directly in ParaView. The writer preserves the
supported linear and quadratic triangle
and quadrilateral cell types and Gmsh node ordering. It accepts a single cell
type per file, matching the current solver, and converts connectivity to
zero-based VTK indices. Coordinates may have two components (zero z is
written) or three components for an embedded surface mesh.

The output path is replaced if it already exists. Invalid inputs and file
errors cause `error stop`; a failed write may leave an incomplete file. The
writer does not output time-series metadata.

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
in the current directory, replacing any existing file with that name. In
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

Gmsh file import, mixed-element meshes, Robin
boundaries, nonlinear materials, 3D, and transient analysis are not yet
implemented. The intended transient model is conductive electroquasistatic
charge relaxation. The existing diffeq, nonlin and autodiff dependencies are
not yet used by the static solver.

## Build and test

```sh
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build --output-on-failure
```
