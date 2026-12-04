! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module electrostatics_fields
    !! Electric-field recovery for two-dimensional finite-element meshes.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use electrostatics_elements, only : element_electric_field
    implicit none
    private
    public :: recover_electric_field

contains
! ------------------------------------------------------------------------------
    subroutine recover_electric_field(xy, elements, potential, field)
        !! Computes nodal E = -grad(potential) for visualization. Element
        !! fields evaluated at each local node are averaged using element
        !! areas. This smooths discontinuities at material interfaces and
        !! conductor corners; it is not a one-sided flux or stress estimate.
        !! All nodes must belong to an element. Invalid inputs or geometry
        !! terminate with ERROR STOP.
        real(real64), intent(in), dimension(:,:) :: xy
            !! Finite 2D nodal coordinates in metres, shape (2, node count).
        integer, intent(in), dimension(:,:) :: elements
            !! One-based Gmsh-ordered connectivity, one element per column.
            !! All elements must have the same supported node count.
        real(real64), intent(in), dimension(:) :: potential
            !! Finite nodal potentials in volts.
        real(real64), intent(out), dimension(:,:) :: field
            !! Recovered nodal electric field in V/m, shape (2, node count).
        real(real64), allocatable :: local_field(:,:,:), area(:), weights(:)
        integer :: n, m, ne, e, a, b, node

        n = size(xy,2)
        m = size(elements,1)
        ne = size(elements,2)
        if (size(xy,1) /= 2 .or. n == 0 .or. ne == 0) &
            error stop "invalid field mesh dimensions"
        if (m /= 3 .and. m /= 4 .and. m /= 6 .and. m /= 9) &
            error stop "unsupported field element"
        if (size(potential) /= n .or. size(field,1) /= 2 .or. &
            size(field,2) /= n) error stop "invalid field dimensions"
        if (any(elements < 1) .or. any(elements > n)) &
            error stop "invalid field connectivity"
        if (.not.all(ieee_is_finite(xy))) error stop "invalid field coordinates"
        if (.not.all(ieee_is_finite(potential))) &
            error stop "invalid field potential"
        do e = 1, ne
            do a = 1, m
                do b = a+1, m
                    if (elements(a,e) == elements(b,e)) &
                        error stop "repeated field element node"
                end do
            end do
        end do

        allocate(local_field(2,m,ne), area(ne), weights(n))
        !$omp parallel do default(none) &
        !$omp shared(ne,xy,elements,potential,local_field,area) private(e)
        do e = 1, ne
            call element_electric_field(xy(:,elements(:,e)), &
                potential(elements(:,e)), local_field(:,:,e), area(e))
        end do
        !$omp end parallel do
        ! Shared nodes are scattered serially to avoid races.
        field = 0.0d0
        weights = 0.0d0
        do e = 1, ne
            do a = 1, m
                node = elements(a,e)
                field(:,node) = field(:,node) + area(e)*local_field(:,a,e)
                weights(node) = weights(node) + area(e)
            end do
        end do
        if (.not.all(ieee_is_finite(weights)) .or. &
            .not.all(ieee_is_finite(field))) error stop "invalid recovered field"
        if (any(weights <= 0.0d0)) error stop "field node has no element"
        do node = 1, n
            field(:,node) = field(:,node)/weights(node)
        end do
        if (.not.all(ieee_is_finite(field))) error stop "invalid recovered field"
    end subroutine
end module
