# electrostatics

An in-development Fortran finite-element library for electrostatics.

## Current capabilities

`solve_static` solves the 2D equation
`-div(epsilon * grad(phi)) = rho` per unit out-of-plane depth. Permittivity
is absolute (F/m), charge density is volumetric (C/m³), coordinates are in
metres, and potential is in volts. Materials and charge density are constant
within each element. Prescribed nodal potentials are supported; all other
boundary fluxes are zero. Every connected mesh component must contain a
prescribed node.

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
    use electrostatics, only : solve_static
    implicit none
    real(real64) :: xy(2,3), phi(3), prescribed(3)
    real(real64) :: permittivity(1), charge(1)
    integer :: elements(3,1)
    logical :: fixed(3)

    xy = reshape([0.0d0, 0.0d0, &
                  1.0d0, 0.0d0, &
                  0.0d0, 1.0d0], [2,3])
    elements(:,1) = [1, 2, 3]
    permittivity = 8.8541878128d-12
    charge = 0.0d0
    fixed = [.true., .true., .false.]
    prescribed = [0.0d0, 1.0d0, 0.0d0]
    call solve_static(xy, elements, permittivity, charge, fixed, &
        prescribed, phi)
end program
```

`element_matrices` is also available for applications that need individual
element stiffness and charge vectors. Both public routines terminate with
`error stop` on invalid inputs or detected solver failures.

## Planned work and limitations

Gmsh file import, ParaView-compatible output, mixed-element meshes, nonzero
flux boundaries, nonlinear materials, 3D, and transient analysis are not yet
implemented. The intended transient model is conductive electroquasistatic
charge relaxation. The existing diffeq, nonlin and autodiff dependencies are
not yet used by the static solver.

## Build and test

```sh
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build --output-on-failure
```
