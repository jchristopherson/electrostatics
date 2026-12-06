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
module electrostatics_fields
    !! Electric-field recovery for two-dimensional finite-element meshes.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use electrostatics_mesh, only : finite_element_mesh
    implicit none
    private
    public :: recover_electric_field

contains
! ------------------------------------------------------------------------------
    subroutine recover_electric_field(mesh, potential, field)
        !! Computes nodal E = -grad(potential) for visualization. Element
        !! fields evaluated at each local node are averaged using element
        !! areas. This smooths discontinuities at material interfaces and
        !! conductor corners; it is not a one-sided flux or stress estimate.
        !! All nodes must belong to an element. Invalid inputs or geometry
        !! terminate with ERROR STOP.
        type(finite_element_mesh), intent(in) :: mesh
            !! Fully populated 2D mesh; element types may differ.
        real(real64), intent(in), dimension(:) :: potential
            !! Finite nodal potentials in volts.
        real(real64), intent(out), dimension(:,:) :: field
            !! Recovered nodal electric field in V/m, shape (2, node count).
        real(real64), allocatable :: local_field(:,:,:), area(:), weights(:)
        integer, allocatable :: elements(:,:), node_counts(:), nodes(:)
        integer :: n, m, ne, e, a, node

        call mesh%validate()
        if (size(mesh%coordinates,1) /= 2) error stop "coordinates must be 2D"
        n = size(mesh%coordinates,2)
        ne = size(mesh%elements)
        if (size(potential) /= n .or. size(field,1) /= 2 .or. &
            size(field,2) /= n) error stop "invalid field dimensions"
        if (.not.all(ieee_is_finite(potential))) &
            error stop "invalid field potential"
        allocate(node_counts(ne))
        do e = 1, ne
            node_counts(e) = mesh%elements(e)%element%node_count()
        end do
        m = maxval(node_counts)
        allocate(elements(m,ne), source=0)
        do e = 1, ne
            nodes = mesh%elements(e)%element%connectivity()
            elements(1:node_counts(e),e) = nodes
        end do

        allocate(local_field(2,m,ne), area(ne), weights(n))
        !$omp parallel do default(none) &
        !$omp shared(ne,mesh,elements,node_counts,potential,local_field,area) &
        !$omp private(e)
        do e = 1, ne
            call mesh%elements(e)%element%field( &
                mesh%coordinates(:,elements(1:node_counts(e),e)), &
                potential(elements(1:node_counts(e),e)), &
                local_field(:,1:node_counts(e),e), area(e))
        end do
        !$omp end parallel do
        ! Shared nodes are scattered serially to avoid races.
        field = 0.0d0
        weights = 0.0d0
        do e = 1, ne
            if (.not.ieee_is_finite(area(e)) .or. area(e) <= 0.0d0) &
                error stop "invalid element area"
            if (.not.all(ieee_is_finite(local_field(:,1:node_counts(e),e)))) &
                error stop "invalid element electric field"
            do a = 1, node_counts(e)
                node = elements(a,e)
                field(:,node) = field(:,node) + area(e)*local_field(:,a,e)
                weights(node) = weights(node) + area(e)
            end do
        end do
        if (.not.all(ieee_is_finite(weights)) .or. &
            .not.all(ieee_is_finite(field))) &
            error stop "invalid recovered field"
        if (any(weights <= 0.0d0)) error stop "field node has no element"
        do node = 1, n
            field(:,node) = field(:,node)/weights(node)
        end do
        if (.not.all(ieee_is_finite(field))) &
            error stop "invalid recovered field"
    end subroutine
end module
