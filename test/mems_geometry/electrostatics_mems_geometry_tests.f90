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
program electrostatics_mems_geometry_tests
    !! Validates the example's VTU air mesh and electrode potentials.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    implicit none
    integer, parameter :: npoints = 9455, ncells = 9024
    real(real64), parameter :: length = 2.0d-3, gap = 4.0d-6
    real(real64), parameter :: thickness = 10.0d-6, tol = 1.0d-14
    real(real64) :: xy(2,npoints), potential(npoints), point(3), center(2)
    real(real64) :: electric_field(3,npoints)
    integer :: unit, status, i, a, nodes(4), value, low_count, high_count
    integer :: gap_count
    character(len=512) :: filename

    call get_command_argument(1, filename)
    open(newunit=unit, file=trim(filename), status="old", action="read", &
        iostat=status)
    if (status /= 0) error stop "cannot read example VTU"
    call expect(unit, '<?xml version="1.0"?>')
    call expect(unit, &
        '<VTKFile type="UnstructuredGrid" version="0.1"' // &
        ' byte_order="LittleEndian">')
    call expect(unit, '<UnstructuredGrid>')
    call expect(unit, '<Piece NumberOfPoints="9455" NumberOfCells="9024">')
    call expect(unit, '<Points>')
    call expect(unit, &
        '<DataArray type="Float64" NumberOfComponents="3" format="ascii">')
    do i = 1, npoints
        read(unit, *, iostat=status) point
        if (status /= 0) error stop "invalid example VTU point"
        xy(:,i) = point(1:2)
        if (point(3) /= 0.0d0) error stop "nonzero 2D coordinate"
        if (inside_metal(point(1), point(2))) &
            error stop "mesh node inside electrode"
    end do
    call expect(unit, '</DataArray>')
    call expect(unit, '</Points>')
    call expect(unit, '<Cells>')
    call expect(unit, &
        '<DataArray type="Int64" Name="connectivity" format="ascii">')
    do i = 1, ncells
        read(unit, *, iostat=status) nodes
        if (status /= 0) error stop "invalid example VTU connectivity"
        nodes = nodes+1
        if (any(nodes < 1) .or. any(nodes > npoints)) &
            error stop "example VTU node out of range"
        center = 0.0d0
        do a = 1, 4
            center = center + xy(:,nodes(a))/4.0d0
        end do
        if (inside_metal(center(1), center(2))) &
            error stop "air element inside electrode"
    end do
    call expect(unit, '</DataArray>')
    call expect(unit, &
        '<DataArray type="Int64" Name="offsets" format="ascii">')
    do i = 1, ncells
        read(unit, *, iostat=status) value
        if (status /= 0) error stop "invalid cell offset"
        if (value /= 4*i) error stop "invalid cell offset"
    end do
    call expect(unit, '</DataArray>')
    call expect(unit, &
        '<DataArray type="UInt8" Name="types" format="ascii">')
    do i = 1, ncells
        read(unit, *, iostat=status) value
        if (status /= 0) error stop "invalid cell type"
        if (value /= 9) error stop "invalid cell type"
    end do
    call expect(unit, '</DataArray>')
    call expect(unit, '</Cells>')
    call expect(unit, &
        '<PointData Scalars="potential" Vectors="electric_field">')
    call expect(unit, &
        '<DataArray type="Float64" Name="potential" format="ascii">')
    do i = 1, npoints
        read(unit, *, iostat=status) potential(i)
        if (status /= 0) error stop "invalid example VTU potential"
    end do
    call expect(unit, '</DataArray>')
    call expect(unit, &
        '<DataArray type="Float64" Name="electric_field"' // &
        ' NumberOfComponents="3" format="ascii">')
    do i = 1, npoints
        read(unit, *, iostat=status) electric_field(:,i)
        if (status /= 0) error stop "invalid example VTU electric field"
    end do
    if (.not.all(ieee_is_finite(electric_field))) &
        error stop "nonfinite example electric field"
    call expect(unit, '</DataArray>')
    call expect(unit, '</PointData>')
    call expect(unit, '</Piece>')
    call expect(unit, '</UnstructuredGrid>')
    call expect(unit, '</VTKFile>')
    close(unit)

    low_count = 0
    high_count = 0
    gap_count = 0
    do i = 1, npoints
        if (on_perimeter(xy(1,i), xy(2,i), -thickness, 0.0d0)) then
            if (potential(i) /= 0.0d0) error stop "incorrect lower potential"
            low_count = low_count+1
        end if
        if (on_perimeter(xy(1,i), xy(2,i), gap, gap+thickness)) then
            if (potential(i) /= 300.0d0) error stop "incorrect upper potential"
            high_count = high_count+1
        end if
        if (abs(xy(1,i)-length/2.0d0) < tol .and. &
            abs(xy(2,i)-gap/2.0d0) < tol) then
            gap_count = gap_count+1
            if (abs(electric_field(1,i)) > 1.0d-3*300.0d0/gap .or. &
                abs(electric_field(2,i)+300.0d0/gap) > &
                1.0d-3*300.0d0/gap .or. electric_field(3,i) /= 0.0d0) &
                error stop "incorrect gap electric field"
        end if
    end do
    if (low_count /= 212 .or. high_count /= 212) &
        error stop "incomplete electrode perimeter"
    if (gap_count /= 1) error stop "missing gap electric field"
contains
! ------------------------------------------------------------------------------
    logical function inside_metal(x, y)
        !! Tests whether a point is strictly inside either conductor.
        real(real64), intent(in) :: x
            !! Horizontal position in metres.
        real(real64), intent(in) :: y
            !! Vertical position in metres.
        inside_metal = x > tol .and. x < length-tol .and. &
            ((y > -thickness+tol .and. y < -tol) .or. &
             (y > gap+tol .and. y < gap+thickness-tol))
    end function

! ------------------------------------------------------------------------------
    logical function on_perimeter(x, y, bottom, top)
        !! Tests whether a point lies on a rectangular electrode boundary.
        real(real64), intent(in) :: x
            !! Horizontal position in metres.
        real(real64), intent(in) :: y
            !! Vertical position in metres.
        real(real64), intent(in) :: bottom
            !! Electrode bottom coordinate in metres.
        real(real64), intent(in) :: top
            !! Electrode top coordinate in metres.
        on_perimeter = x >= -tol .and. x <= length+tol .and. &
            y >= bottom-tol .and. y <= top+tol .and. &
            (abs(x) < tol .or. abs(x-length) < tol .or. &
             abs(y-bottom) < tol .or. abs(y-top) < tol)
    end function

! ------------------------------------------------------------------------------
    subroutine expect(unit, expected)
        !! Verifies the next XML record.
        integer, intent(in) :: unit
            !! Open VTU input unit.
        character(len=*), intent(in) :: expected
            !! Expected XML record, excluding indentation.
        character(len=256) :: line
        integer :: status
        read(unit, '(a)', iostat=status) line
        if (status /= 0) error stop "missing example VTU record"
        if (trim(adjustl(line)) /= expected) error stop "invalid example VTU"
    end subroutine
end program
