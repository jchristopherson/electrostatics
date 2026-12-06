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
program mems_parallel_plate
    !! Static 2D parallel-plate actuator with fringing in surrounding air.
    use iso_fortran_env, only : real64
    use electrostatics, only : solve_static, recover_electric_field, &
        finite_element_mesh, quadrilateral4, boundary_condition_set, &
        potential_condition, vtu_writer, csv_writer
    implicit none
    real(real64), parameter :: eps0 = 8.8541878128d-12
    real(real64), parameter :: voltage = 300.0d0
    real(real64), parameter :: gap = 4.0d-6
    real(real64), parameter :: length = 2.0d-3
    real(real64), parameter :: depth = 20.0d-6
    real(real64), parameter :: thickness = 10.0d-6
    integer, parameter :: x_counts(7) = [8,16,16,64,16,16,8]
    integer, parameter :: y_counts(7) = [8,16,10,8,10,16,8]
    real(real64) :: x_breaks(8), y_breaks(8), ke(4,4), fe(4), reaction(4)
    real(real64) :: total_charge, low_charge, capacitance, force
    real(real64) :: ideal_capacitance, ideal_force, dx, dy_below, dy_above
    real(real64) :: below(2), above(2)
    real(real64), allocatable :: x(:), y(:), xy(:,:), phi(:)
    real(real64), allocatable :: permittivity(:), rho(:), field(:,:)
    integer, allocatable :: elements(:,:), low_nodes(:), high_nodes(:), ids(:,:)
    type(finite_element_mesh) :: mesh
    type(quadrilateral4) :: quad
    type(boundary_condition_set) :: conditions
    type(potential_condition) :: potential_bc
    type(vtu_writer) :: vtu
    type(csv_writer) :: csv
    integer :: nx, ny, plate_start, plate_end, low_bottom, low_top
    integer :: high_bottom, high_top, i, j, e, a, n, k, num_cells

    ! A graded mesh resolves the plate corners while keeping the long interior
    ! inexpensive. The outer boundary is 20 gaps away from each plate end
    ! and from the nearest plate face.
    x_breaks = [-20.0d0*gap, -4.0d0*gap, 0.0d0, 4.0d0*gap, &
        length-4.0d0*gap, length, length+4.0d0*gap, length+20.0d0*gap]
    y_breaks = [-thickness-20.0d0*gap, -thickness-4.0d0*gap, &
        -thickness, 0.0d0, gap, gap+thickness, &
        gap+thickness+4.0d0*gap, gap+thickness+20.0d0*gap]
    x = make_axis(x_breaks, x_counts)
    y = make_axis(y_breaks, y_counts)
    nx = size(x)-1
    ny = size(y)-1
    plate_start = sum(x_counts(1:2))
    plate_end = sum(x_counts(1:5))
    low_bottom = sum(y_counts(1:2))
    low_top = sum(y_counts(1:3))
    high_bottom = sum(y_counts(1:4))
    high_top = sum(y_counts(1:5))

    ! Omit conductor interiors from the air mesh; retain their perimeter
    ! nodes so that each complete metal surface can be held equipotential.
    allocate(ids(0:nx,0:ny))
    ids = 0
    n = 0
    do j = 0, ny
        do i = 0, nx
            if (i > plate_start .and. i < plate_end) then
                if (j > low_bottom .and. j < low_top) cycle
                if (j > high_bottom .and. j < high_top) cycle
            end if
            n = n+1
            ids(i,j) = n
        end do
    end do
    num_cells = nx*ny - (plate_end-plate_start) * &
        ((low_top-low_bottom)+(high_top-high_bottom))
    allocate(xy(2,n), elements(4,num_cells))
    allocate(phi(size(xy,2)))
    allocate(permittivity(num_cells), rho(num_cells))
    allocate(low_nodes(2*(plate_end-plate_start+1)+2*(low_top-low_bottom-1)))
    allocate(high_nodes(2*(plate_end-plate_start+1)+ &
        2*(high_top-high_bottom-1)))
    do j = 0, ny
        do i = 0, nx
            if (node(i,j) == 0) cycle
            xy(:,node(i,j)) = [x(i+1), y(j+1)]
        end do
    end do
    e = 0
    do j = 0, ny-1
        do i = 0, nx-1
            if (i >= plate_start .and. i < plate_end) then
                if (j >= low_bottom .and. j < low_top) cycle
                if (j >= high_bottom .and. j < high_top) cycle
            end if
            e = e + 1
            elements(:,e) = [node(i,j), node(i+1,j), &
                node(i+1,j+1), node(i,j+1)]
        end do
    end do
    do i = plate_start, plate_end
        k = i-plate_start+1
        low_nodes(k) = node(i,low_bottom)
        high_nodes(k) = node(i,high_bottom)
        low_nodes(k+plate_end-plate_start+1) = node(i,low_top)
        high_nodes(k+plate_end-plate_start+1) = node(i,high_top)
    end do
    k = 2*(plate_end-plate_start+1)
    do j = 1, low_top-low_bottom-1
        low_nodes(k+2*j-1) = node(plate_start,low_bottom+j)
        low_nodes(k+2*j) = node(plate_end,low_bottom+j)
    end do
    do j = 1, high_top-high_bottom-1
        high_nodes(k+2*j-1) = node(plate_start,high_bottom+j)
        high_nodes(k+2*j) = node(plate_end,high_bottom+j)
    end do
    call mesh%initialize(xy, num_cells)
    do e = 1, num_cells
        call quad%initialize(elements(:,e))
        call mesh%assign_element(e, quad)
    end do
    call mesh%define_node_set("lower electrode", low_nodes)
    call mesh%define_node_set("upper electrode", high_nodes)
    permittivity = eps0
    rho = 0.0d0
    call potential_bc%on_boundary("lower electrode", 0.0d0)
    call conditions%add(potential_bc)
    call potential_bc%on_boundary("upper electrode", voltage)
    call conditions%add(potential_bc)
    print '(a,i0,a,i0)', "Nodes: ", size(xy,2), "; elements: ", size(elements,2)
    call solve_static(mesh, permittivity, rho, conditions, phi, progress)

    ! Element residuals at constrained nodes are electrode charges per unit
    ! depth. Including both faces and end walls captures fringing charge.
    total_charge = 0.0d0
    low_charge = 0.0d0
    do e = 1, size(elements,2)
        call mesh%elements(e)%element%matrices( &
            xy(:,elements(:,e)), eps0, 0.0d0, ke, fe)
        reaction = matmul(ke, phi(elements(:,e))) - fe
        do a = 1, 4
            n = elements(a,e)
            if (any(high_nodes == n)) then
                total_charge = total_charge + reaction(a)*depth
            else if (any(low_nodes == n)) then
                low_charge = low_charge + reaction(a)*depth
            end if
        end do
    end do
    capacitance = total_charge/voltage

    ! Integrate Maxwell stress on the horizontal faces of the upper plate.
    ! Equipotential vertical end walls have no vertical traction. On each
    ! horizontal face, the one-sided normal field varies linearly per cell.
    dy_below = y(high_bottom+1)-y(high_bottom)
    dy_above = y(high_top+2)-y(high_top+1)
    force = 0.0d0
    do i = plate_start, plate_end-1
        dx = x(i+2)-x(i+1)
        do a = 1, 2
            n = i+a-1
            below(a) = (phi(node(n,high_bottom))- &
                phi(node(n,high_bottom-1)))/dy_below
            above(a) = (phi(node(n,high_top+1))- &
                phi(node(n,high_top)))/dy_above
        end do
        force = force + 0.5d0*eps0*depth*dx * &
            (mean_square(below)-mean_square(above))
    end do
    ideal_capacitance = eps0*length*depth/gap
    ideal_force = 0.5d0*eps0*length*depth*(voltage/gap)**2
    print '(a)', "Air, 10 um thick plates, 20 um out-of-plane depth"
    print '(a)', "Outer boundary: zero normal flux, 20 gap padding"
    print '(a,es14.6,a)', "Upper electrode charge: ", total_charge, " C"
    print '(a,es14.6,a)', "Lower electrode charge: ", low_charge, " C"
    print '(a,es14.6)', "Relative charge imbalance: ", &
        abs(total_charge+low_charge)/abs(total_charge)
    print '(a,es14.6,a)', "Capacitance: ", capacitance*1.0d12, " pF"
    print '(a,es14.6,a)', "Attractive force: ", force*1.0d6, " uN downward"
    print '(a,es14.6,a)', "Ideal parallel-plate capacitance: ", &
        ideal_capacitance*1.0d12, " pF"
    print '(a,es14.6,a)', "Ideal parallel-plate force: ", &
        ideal_force*1.0d6, " uN"
    allocate(field(2,size(phi)))
    call recover_electric_field(mesh, phi, field)
    call vtu%write("examples/output/mems_parallel_plate.vtu", mesh, phi, field)
    call csv%write("examples/output/mems_parallel_plate.csv", mesh, phi, field)
    print '(a)', "Wrote mems_parallel_plate.vtu and mems_parallel_plate.csv"
contains
! ------------------------------------------------------------------------------
    integer function node(i, j) result(index)
        !! Maps grid coordinates to a mesh node, or zero inside a conductor.
        integer, intent(in) :: i
            !! Horizontal grid index from zero to nx.
        integer, intent(in) :: j
            !! Vertical grid index from zero to ny.
        index = ids(i,j)
    end function

! ------------------------------------------------------------------------------
    function make_axis(breaks, counts) result(axis)
        !! Builds an axis of uniform subintervals between successive breaks.
        real(real64), intent(in), dimension(:) :: breaks
            !! Increasing segment endpoints in metres.
        integer, intent(in), dimension(:) :: counts
            !! Positive number of cells in each segment.
        real(real64), allocatable :: axis(:)
            !! Coordinates including both outer endpoints.
        integer :: segment, step, index

        allocate(axis(sum(counts)+1))
        axis(1) = breaks(1)
        index = 1
        do segment = 1, size(counts)
            do step = 1, counts(segment)
                index = index + 1
                axis(index) = breaks(segment) + &
                    (breaks(segment+1)-breaks(segment))* &
                    real(step,real64)/real(counts(segment),real64)
            end do
        end do
    end function

! ------------------------------------------------------------------------------
    real(real64) function mean_square(values) result(mean)
        !! Returns the mean square of a linearly interpolated edge field.
        real(real64), intent(in) :: values(2)
            !! Field values at the two edge endpoints.
        mean = (values(1)**2 + values(1)*values(2) + values(2)**2)/3.0d0
    end function

! ------------------------------------------------------------------------------
    subroutine progress(stage, completed, total)
        !! Reports completion of each solver stage.
        character(len=*), intent(in) :: stage
            !! Solver stage.
        integer, intent(in) :: completed
            !! Completed units.
        integer, intent(in) :: total
            !! Total units.
        if (completed == total) print '(2a)', "Completed: ", stage
    end subroutine
end program
