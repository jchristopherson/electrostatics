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
module electrostatics_static
    !! Two-dimensional, scalar-potential electrostatic finite elements.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use electrostatics_mesh, only : finite_element_mesh
    use electrostatics_boundary_types, only : boundary_condition_set
    use linalg, only : csr_matrix, create_empty_csr_matrix, &
        sparse_direct_solve
    implicit none
    private
    public :: solve_static
    public :: progress_callback

    abstract interface
        subroutine progress_callback(stage, completed, total)
            !! Receives coarse solver progress on the calling thread.
            character(len=*), intent(in) :: stage
                !! Stage name: elements, assembly, or solve.
            integer, intent(in) :: completed
                !! Number of completed units in this stage.
            integer, intent(in) :: total
                !! Total units in this stage.
        end subroutine
    end interface

contains
! ------------------------------------------------------------------------------
    subroutine solve_static(mesh, permittivity, charge, conditions, &
        potential, progress)
        !! Solves the 2D static Poisson problem per unit out-of-plane depth.
        !! Elements may have different types. Unspecified boundary flux is
        !! zero. Every connected
        !! component must be anchored by a prescribed potential. Invalid
        !! inputs and failed linear solves terminate with ERROR STOP.
        type(finite_element_mesh), intent(in) :: mesh
            !! Fully populated finite-element mesh.
        real(real64), intent(in), dimension(:) :: permittivity
            !! Positive absolute permittivity in F/m for each element.
        real(real64), intent(in), dimension(:) :: charge
            !! Volume charge density in C/m**3 for each element.
        type(boundary_condition_set), intent(in) :: conditions
            !! Independent boundary conditions resolved against the mesh.
        real(real64), intent(out), dimension(:) :: potential
            !! Computed nodal potential in volts.
        procedure(progress_callback), optional :: progress
            !! Receives stage progress events on the calling thread.
        type(csr_matrix) :: matrix
        real(real64), allocatable :: ke(:,:,:), fe(:,:), rhs(:), values(:)
        real(real64), allocatable :: solution(:), residual(:)
        real(real64), allocatable :: prescribed(:), boundary_load(:)
        integer, allocatable :: counts(:), offsets(:), used(:), cols(:)
        integer, allocatable :: parent(:), free_index(:), free_node(:)
        integer, allocatable :: elements(:,:), node_counts(:), nodes(:)
        logical, allocatable :: anchored(:), fixed(:)
        integer :: n, m, ne, e, a, b, row, col, pos, k, nnz, tmp
        integer :: root, other, first, last, nf
        real(real64) :: value

        call mesh%validate()
        if (size(mesh%coordinates,1) /= 2) error stop "coordinates must be 2D"
        n = size(mesh%coordinates, 2)
        ne = size(mesh%elements)
        if (size(permittivity) /= ne .or. size(charge) /= ne) &
            error stop "invalid material dimensions"
        if (.not.all(ieee_is_finite(permittivity)) .or. &
            any(permittivity <= 0.0d0)) error stop "invalid permittivity"
        if (.not.all(ieee_is_finite(charge))) error stop "invalid charge"
        if (size(potential) /= n) error stop "invalid nodal dimensions"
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
        allocate(fixed(n), source=.false.)
        allocate(prescribed(n), boundary_load(n), source=0.0d0)
        call conditions%apply(mesh, fixed, prescribed, boundary_load)
        if (.not.any(fixed)) error stop "potential must be anchored"
        if (.not.all(ieee_is_finite(prescribed) .or. .not.fixed)) &
            error stop "invalid prescribed potential"
        if (.not.all(ieee_is_finite(boundary_load))) &
            error stop "invalid boundary load"

        ! Union nodes sharing an element, then require a prescribed potential
        ! in each component to remove its constant-potential null mode.
        allocate(parent(n), anchored(n))
        do row = 1, n
            parent(row) = row
        end do
        do e = 1, ne
            do a = 1, node_counts(e)
                do b = a+1, node_counts(e)
                    if (elements(a,e) == elements(b,e)) &
                        error stop "repeated element node"
                end do
                root = elements(1,e)
                do while (parent(root) /= root)
                    root = parent(root)
                end do
                other = elements(a,e)
                do while (parent(other) /= other)
                    other = parent(other)
                end do
                parent(other) = root
            end do
        end do
        anchored = .false.
        do row = 1, n
            root = row
            do while (parent(root) /= root)
                root = parent(root)
            end do
            if (fixed(row)) anchored(root) = .true.
        end do
        do row = 1, n
            root = row
            do while (parent(root) /= root)
                root = parent(root)
            end do
            if (.not.anchored(root)) error stop "unanchored mesh component"
        end do

        ! Elements write to disjoint slices. Batching keeps callbacks on the
        ! caller's thread and gives progress during parallel integration.
        allocate(ke(m,m,ne), fe(m,ne), rhs(n))
        if (present(progress)) call progress("elements", 0, ne)
        do first = 1, ne, 256
            last = min(first + 255, ne)
            !$omp parallel do default(none) &
            !$omp shared(mesh,elements,node_counts,permittivity,charge,ke,fe) &
            !$omp shared(first,last) &
            !$omp private(e)
            do e = first, last
                call mesh%elements(e)%element%matrices( &
                    mesh%coordinates(:,elements(1:node_counts(e),e)), &
                    permittivity(e), charge(e), &
                    ke(1:node_counts(e),1:node_counts(e),e), &
                    fe(1:node_counts(e),e))
            end do
            !$omp end parallel do
            if (present(progress)) call progress("elements", last, ne)
        end do
        do e = 1, ne
            if (.not.all(ieee_is_finite(ke(1:node_counts(e), &
                1:node_counts(e),e))) .or. &
                .not.all(ieee_is_finite(fe(1:node_counts(e),e)))) &
                error stop "invalid element operator"
        end do

        if (present(progress)) call progress("assembly", 0, ne)
        ! Eliminate prescribed degrees of freedom rather than placing unit
        ! diagonal entries beside permittivity-scaled free-node equations.
        allocate(free_index(n), free_node(n))
        free_index = 0
        nf = 0
        do row = 1, n
            if (fixed(row)) cycle
            nf = nf + 1
            free_index(row) = nf
            free_node(nf) = row
        end do
        if (nf == 0) then
            potential = prescribed
            if (present(progress)) call progress("assembly", ne, ne)
            if (present(progress)) call progress("solve", 0, 1)
            if (present(progress)) call progress("solve", 1, 1)
            return
        end if
        ! Reserve an upper bound per row, including a diagonal slot. Shared
        ! element contributions are merged before compacting into CSR.
        allocate(counts(nf), offsets(nf+1), used(nf))
        counts = 1
        do e = 1, ne
            do a = 1, node_counts(e)
                row = free_index(elements(a,e))
                if (row == 0) cycle
                counts(row) = counts(row) + node_counts(e)
            end do
        end do
        offsets(1) = 1
        do row = 1, nf
            offsets(row+1) = offsets(row) + counts(row)
        end do
        allocate(cols(offsets(nf+1)-1), values(offsets(nf+1)-1))
        cols = 0
        values = 0.0d0
        used = 1
        rhs = 0.0d0
        do row = 1, nf
            rhs(row) = boundary_load(free_node(row))
        end do
        do row = 1, nf
            cols(offsets(row)) = row
        end do
        do e = 1, ne
            do a = 1, node_counts(e)
                row = free_index(elements(a,e))
                if (row == 0) cycle
                rhs(row) = rhs(row) + fe(a,e)
                do b = 1, node_counts(e)
                    col = elements(b,e)
                    if (fixed(col)) then
                        ! Move K_free,fixed * phi_fixed to the load vector.
                        rhs(row) = rhs(row) - ke(a,b,e)*prescribed(col)
                        cycle
                    end if
                    col = free_index(col)
                    pos = offsets(row)
                    do while (pos < offsets(row) + used(row))
                        if (cols(pos) == col) exit
                        pos = pos + 1
                    end do
                    if (pos == offsets(row) + used(row)) then
                        cols(pos) = col
                        used(row) = used(row) + 1
                    end if
                    values(pos) = values(pos) + ke(a,b,e)
                end do
            end do
            if (present(progress)) then
                if (mod(e,256) == 0 .and. e < ne) &
                    call progress("assembly", e, ne)
            end if
        end do
        ! Sort the occupied columns in each row for the linalg CSR solver.
        nnz = sum(used)
        matrix = create_empty_csr_matrix(nf, nf, nnz)
        k = 1
        do row = 1, nf
            matrix%row_indices(row) = k
            do a = offsets(row), offsets(row)+used(row)-1
                do b = a+1, offsets(row)+used(row)-1
                    if (cols(b) < cols(a)) then
                        tmp = cols(a)
                        cols(a) = cols(b)
                        cols(b) = tmp
                        value = values(a)
                        values(a) = values(b)
                        values(b) = value
                    end if
                end do
                matrix%column_indices(k) = cols(a)
                matrix%values(k) = values(a)
                k = k + 1
            end do
        end do
        matrix%row_indices(nf+1) = k
        if (present(progress)) call progress("assembly", ne, ne)
        if (present(progress)) call progress("solve", 0, 1)
        ! An anchored system with zero load has the exact zero solution.
        if (all(rhs(1:nf) == 0.0d0)) then
            allocate(solution(nf), source=0.0d0)
        else
            solution = sparse_direct_solve(matrix, rhs(1:nf))
        end if
        if (.not.all(ieee_is_finite(solution))) &
            error stop "static linear solve failed"
        ! Check the residual of the original reduced system, independently
        ! of the sparse solver's internal convergence reporting.
        allocate(residual(nf), source=rhs(1:nf))
        do row = 1, nf
            do k = matrix%row_indices(row), matrix%row_indices(row+1)-1
                residual(row) = residual(row) - &
                    matrix%values(k)*solution(matrix%column_indices(k))
            end do
        end do
        if (.not.all(ieee_is_finite(residual))) &
            error stop "invalid static solve residual"
        if (norm2(residual) > sqrt(epsilon(1.0d0))*norm2(rhs(1:nf))) &
            error stop "static linear solve did not converge"
        potential = prescribed
        do row = 1, nf
            potential(free_node(row)) = solution(row)
        end do
        if (present(progress)) call progress("solve", 1, 1)
    end subroutine
end module
