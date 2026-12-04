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
        add_surface_charge, write_vtu
    implicit none
    real(real64) :: xy(2,4), phi(4), prescribed(4), boundary_load(4)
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
    call write_vtu("potential.vtu", xy, elements, phi)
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

`write_vtu` writes an ASCII VTK XML unstructured grid with a nodal scalar
named `potential` in volts. Open the resulting `.vtu` file directly in
ParaView. The writer preserves the supported linear and quadratic triangle
and quadrilateral cell types and Gmsh node ordering. It accepts a single cell
type per file, matching the current solver, and converts connectivity to
zero-based VTK indices. Coordinates may have two components (zero z is
written) or three components for an embedded surface mesh.

The output path is replaced if it already exists. Invalid inputs and file
errors cause `error stop`; a failed write may leave an incomplete file. The
writer currently outputs only nodal potential, not derived electric fields or
time-series metadata.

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
