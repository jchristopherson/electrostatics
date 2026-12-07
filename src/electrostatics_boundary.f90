! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The Software is provided "as is", without warranty of any kind, express or
! implied, including but not limited to the warranties of merchantability,
! fitness for a particular purpose and noninfringement.
module electrostatics_boundary
    !! Boundary conditions for two-dimensional electrostatic problems.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    public :: set_potential
    public :: add_surface_charge
    public :: add_normal_displacement

contains
! ------------------------------------------------------------------------------
    subroutine set_potential(nodes, value, fixed, prescribed)
        !! Prescribes a constant potential at a node set. Repeated assignments
        !! must agree exactly. Invalid inputs terminate with ERROR STOP.
        integer, intent(in), dimension(:) :: nodes
            !! One-based node indices; an empty set is permitted.
        real(real64), intent(in) :: value
            !! Finite prescribed potential in volts.
        logical, intent(inout), dimension(:) :: fixed
            !! Existing prescribed-node flags, updated for the node set.
        real(real64), intent(inout), dimension(:) :: prescribed
            !! Nodal potentials in volts; selected fixed values must be finite.
        integer :: i, node

        if (size(fixed) /= size(prescribed)) &
            error stop "invalid boundary nodal dimensions"
        if (.not.ieee_is_finite(value)) error stop "invalid boundary potential"
        if (any(nodes < 1) .or. any(nodes > size(fixed))) &
            error stop "invalid boundary node"
        do i = 1, size(nodes)
            node = nodes(i)
            if (fixed(node)) then
                if (.not.ieee_is_finite(prescribed(node))) &
                    error stop "invalid boundary potential"
                if (prescribed(node) /= value) &
                    error stop "conflicting boundary potentials"
            end if
        end do
        do i = 1, size(nodes)
            fixed(nodes(i)) = .true.
            prescribed(nodes(i)) = value
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine add_surface_charge(xy, edges, density, load)
        !! Adds boundary charge to the nodal load per unit out-of-plane depth.
        !! Positive density adds to the right-hand side and corresponds to
        !! negative outward D dot n. Input edges must be exterior mesh edges;
        !! the caller must prevent accidental duplicate edges and ensure curved
        !! edges are regular everywhere. Invalid inputs terminate with
        !! ERROR STOP.
        real(real64), intent(in), dimension(:,:) :: xy
            !! Finite nodal coordinates in metres, shape (2, number of nodes).
        integer, intent(in), dimension(:,:) :: edges
            !! One edge per column, with 2 or 3 one-based node indices in
            !! Gmsh order: endpoints followed by the midpoint for 3 nodes.
        real(real64), intent(in), dimension(:) :: density
            !! Finite, constant surface charge density in C/m**2 per edge.
        real(real64), intent(inout), dimension(:) :: load
            !! Finite nodal loads in C/m; edge contributions are added.
        real(real64), allocatable :: local_load(:,:)
        integer :: m, ne, e, a, b

        m = size(edges, 1)
        ne = size(edges, 2)
        if (size(xy, 1) /= 2) error stop "invalid boundary coordinates"
        if (m /= 2 .and. m /= 3) error stop "unsupported boundary edge"
        if (size(load) /= size(xy, 2) .or. size(density) /= ne) &
            error stop "invalid boundary dimensions"
        if (any(edges < 1) .or. any(edges > size(xy, 2))) &
            error stop "invalid boundary node"
        if (.not.all(ieee_is_finite(xy))) &
            error stop "invalid boundary coordinates"
        if (.not.all(ieee_is_finite(density))) &
            error stop "invalid surface charge"
        if (.not.all(ieee_is_finite(load))) &
            error stop "invalid boundary load"
        do e = 1, ne
            do a = 1, m
                do b = a+1, m
                    if (edges(a,e) == edges(b,e)) &
                        error stop "repeated boundary node"
                end do
            end do
        end do

        allocate(local_load(m,ne))
        !$omp parallel do default(none) shared(ne,xy,edges,density,local_load) &
        !$omp private(e)
        do e = 1, ne
            call integrate_edge(xy(:,edges(:,e)), density(e), local_load(:,e))
        end do
        !$omp end parallel do
        ! Adjacent edges may share nodes, so scatter contributions serially.
        do e = 1, ne
            do a = 1, m
                load(edges(a,e)) = load(edges(a,e)) + local_load(a,e)
            end do
        end do
        if (.not.all(ieee_is_finite(load))) &
            error stop "invalid boundary load"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine add_normal_displacement(xy, edges, outward_flux, load)
        !! Adds a prescribed outward D dot n to the nodal load. Since
        !! D = -epsilon * grad(phi), positive outward flux contributes
        !! negatively to the weak-form right-hand side. Input restrictions
        !! and error handling are the same as for add_surface_charge.
        real(real64), intent(in), dimension(:,:) :: xy
            !! Finite nodal coordinates in metres, shape (2, number of nodes).
        integer, intent(in), dimension(:,:) :: edges
            !! Exterior 2- or 3-node edges in Gmsh node order.
        real(real64), intent(in), dimension(:) :: outward_flux
            !! Finite, constant outward D dot n in C/m**2 for each edge.
        real(real64), intent(inout), dimension(:) :: load
            !! Finite nodal loads in C/m; flux contributions are added.

        call add_surface_charge(xy, edges, -outward_flux, load)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine integrate_edge(xy, density, load)
        !! Integrates one constant-density edge with four-point Gauss
        !! quadrature. A singular or nonfinite tangent causes ERROR STOP.
        real(real64), intent(in), dimension(:,:) :: xy
            !! Coordinates of 2 or 3 edge nodes in Gmsh order.
        real(real64), intent(in) :: density
            !! Surface charge density in C/m**2.
        real(real64), intent(out), dimension(:) :: load
            !! Consistent nodal edge loads in C/m.
        real(real64), parameter :: p(4) = [ &
            -0.8611363115940526d0, -0.3399810435848563d0, &
             0.3399810435848563d0,  0.8611363115940526d0 ]
        real(real64), parameter :: w(4) = [ &
            0.3478548451374539d0, 0.6521451548625461d0, &
            0.6521451548625461d0, 0.3478548451374539d0 ]
        real(real64) :: shape(3), deriv(3), tangent(2), metric, scale, t
        integer :: i, m

        m = size(xy, 2)
        scale = maxval(abs(xy(:,2:m) - spread(xy(:,1), 2, m-1)))
        load = 0.0d0
        do i = 1, 4
            t = p(i)
            if (m == 2) then
                shape(1:2) = [(1.0d0-t)/2.0d0, (1.0d0+t)/2.0d0]
                deriv(1:2) = [-0.5d0, 0.5d0]
            else
                shape = [t*(t-1.0d0)/2.0d0, t*(t+1.0d0)/2.0d0, &
                    1.0d0-t*t]
                deriv = [t-0.5d0, t+0.5d0, -2.0d0*t]
            end if
            tangent = matmul(xy(:,2:m) - spread(xy(:,1), 2, m-1), &
                deriv(2:m))
            metric = norm2(tangent)
            if (.not.ieee_is_finite(metric)) &
                error stop "invalid boundary tangent"
            if (metric <= 100.0d0*epsilon(metric)*scale) &
                error stop "singular boundary edge"
            load = load + w(i)*metric*density*shape(1:m)
        end do
    end subroutine
end module
