! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module electrostatics_static
    !! Two-dimensional, scalar-potential electrostatic finite elements.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use electrostatics_elements, only : element_matrices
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
    subroutine solve_static(xy, elements, permittivity, charge, fixed, &
        prescribed, potential, progress, boundary_load)
        !! Solves the 2D static Poisson problem per unit out-of-plane depth.
        !! All elements must have the same supported node count and positive
        !! Jacobians. Unspecified boundary flux is zero. Every connected
        !! component must be anchored by a prescribed potential. Invalid
        !! inputs and failed linear solves terminate with ERROR STOP.
        real(real64), intent(in), dimension(:,:) :: xy
            !! Nodal coordinates in metres, shape (2, number of nodes).
        integer, intent(in), dimension(:,:) :: elements
            !! One-based Gmsh-ordered connectivity, one element per column.
        real(real64), intent(in), dimension(:) :: permittivity
            !! Positive absolute permittivity in F/m for each element.
        real(real64), intent(in), dimension(:) :: charge
            !! Volume charge density in C/m**3 for each element.
        logical, intent(in), dimension(:) :: fixed
            !! True for nodes with prescribed potential.
        real(real64), intent(in), dimension(:) :: prescribed
            !! Prescribed nodal potentials in volts; ignored at free nodes.
        real(real64), intent(out), dimension(:) :: potential
            !! Computed nodal potential in volts.
        procedure(progress_callback), optional :: progress
            !! Receives stage progress events on the calling thread.
        real(real64), intent(in), optional, dimension(:) :: boundary_load
            !! Nodal boundary loads in C/m, added to the free-node RHS.
            !! Contributions at prescribed nodes affect reactions only.
        type(csr_matrix) :: matrix
        real(real64), allocatable :: ke(:,:,:), fe(:,:), rhs(:), values(:)
        real(real64), allocatable :: solution(:), residual(:)
        integer, allocatable :: counts(:), offsets(:), used(:), cols(:)
        integer, allocatable :: parent(:), free_index(:), free_node(:)
        logical, allocatable :: anchored(:)
        integer :: n, m, ne, e, a, b, row, col, pos, k, nnz, tmp
        integer :: root, other, first, last, nf
        real(real64) :: value

        n = size(xy, 2)
        m = size(elements, 1)
        ne = size(elements, 2)
        if (size(xy, 1) /= 2 .or. n == 0 .or. ne == 0) &
            error stop "invalid mesh dimensions"
        if (m /= 3 .and. m /= 4 .and. m /= 6 .and. m /= 9) &
            error stop "unsupported element"
        if (size(permittivity) /= ne .or. size(charge) /= ne) &
            error stop "invalid material dimensions"
        if (size(fixed) /= n .or. size(prescribed) /= n .or. &
            size(potential) /= n) error stop "invalid nodal dimensions"
        if (any(elements < 1) .or. any(elements > n)) &
            error stop "invalid connectivity"
        if (.not.any(fixed)) error stop "potential must be anchored"
        if (.not.all(ieee_is_finite(prescribed) .or. .not.fixed)) &
            error stop "invalid prescribed potential"
        if (present(boundary_load)) then
            if (size(boundary_load) /= n) &
                error stop "invalid boundary load dimensions"
            if (.not.all(ieee_is_finite(boundary_load))) &
                error stop "invalid boundary load"
        end if

        ! Union nodes sharing an element, then require a prescribed potential
        ! in each component to remove its constant-potential null mode.
        allocate(parent(n), anchored(n))
        do row = 1, n
            parent(row) = row
        end do
        do e = 1, ne
            do a = 1, m
                do b = a+1, m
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
            !$omp shared(xy,elements,permittivity,charge,ke,fe,first,last) &
            !$omp private(e)
            do e = first, last
                call element_matrices(xy(:,elements(:,e)), &
                    permittivity(e), charge(e), ke(:,:,e), fe(:,e))
            end do
            !$omp end parallel do
            if (present(progress)) call progress("elements", last, ne)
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
            do a = 1, m
                row = free_index(elements(a,e))
                if (row == 0) cycle
                counts(row) = counts(row) + m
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
        if (present(boundary_load)) then
            do row = 1, nf
                rhs(row) = boundary_load(free_node(row))
            end do
        end if
        do row = 1, nf
            cols(offsets(row)) = row
        end do
        do e = 1, ne
            do a = 1, m
                row = free_index(elements(a,e))
                if (row == 0) cycle
                rhs(row) = rhs(row) + fe(a,e)
                do b = 1, m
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
