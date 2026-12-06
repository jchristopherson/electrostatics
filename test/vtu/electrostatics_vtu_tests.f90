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
program electrostatics_vtu_tests
    use iso_fortran_env, only : real64, int64
    use ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use electrostatics, only : finite_element_mesh, triangle3, triangle6, &
        quadrilateral4, quadrilateral9, vtu_writer
    implicit none
    real(real64) :: xy(3,9), potential(9), field(3,9)
    integer :: elements(9,2), i, j, m, cell_type, unit, ios, clock, attempt
    integer, parameter :: sizes(4) = [3,4,6,9]
    integer, parameter :: types(4) = [5,9,22,28]
    character(len=256) :: filename, mode, argument

    do i = 1, 9
        xy(:,i) = [real(i,real64)/7.0d0, -real(i,real64)/11.0d0, &
            real(i,real64)/13.0d0]
        potential(i) = real(i,real64)/17.0d0
        field(:,i) = [-real(i,real64), real(i,real64)/3.0d0, &
            real(i,real64)/5.0d0]
        elements(i,1) = i
        elements(i,2) = 10-i
    end do
    call get_command_argument(1, mode)
    select case (mode)
    case ("emit")
        call get_command_argument(2, filename)
        call get_command_argument(3, argument)
        read(argument, *, iostat=ios) m
        if (ios /= 0) error stop "invalid emit element size"
        if (.not.any(sizes == m)) error stop "unsupported emit element"
        call write_vtu(trim(filename), xy, elements(1:m,:), potential, field)
        stop 0
    case ("connectivity")
        elements(1,1) = 0
        call write_vtu(".", xy, elements(1:3,:), potential)
        stop 0
    case ("dimensions")
        call write_vtu(".", xy, elements(1:3,:), potential(1:8))
        stop 0
    case ("nonfinite")
        potential(1) = ieee_value(0.0d0, ieee_quiet_nan)
        call write_vtu(".", xy, elements(1:3,:), potential)
        stop 0
    case ("element")
        call write_vtu(".", xy, elements(1:5,:), potential)
        stop 0
    case ("coordinates")
        call write_vtu(".", xy(1:1,:), elements(1:3,:), potential)
        stop 0
    case ("empty")
        call write_vtu(".", xy, elements(1:3,1:0), potential)
        stop 0
    case ("fielddim")
        call write_vtu(".", xy, elements(1:3,:), potential, field(1:1,:))
        stop 0
    case ("fieldnonfinite")
        field(1,1) = ieee_value(0.0d0, ieee_quiet_nan)
        call write_vtu(".", xy, elements(1:3,:), potential, field)
        stop 0
    case ("io")
        call write_vtu(".", xy, elements(1:3,:), potential)
        stop 0
    end select

    ! Reserve a unique test file without overwriting an existing file.
    call system_clock(count=clock)
    do attempt = 1, 100
        write(filename, '("electrostatics_vtu_",i0,"_",i0,".vtu")') &
            clock, attempt
        open(newunit=unit, file=trim(filename), status="new", iostat=ios)
        if (ios == 0) exit
    end do
    if (ios /= 0) error stop "could not reserve VTU test file"
    close(unit)
    do j = 1, size(sizes)
        m = sizes(j)
        cell_type = types(j)
        if (m == 9) then
            call write_vtu(trim(filename), xy, elements(1:m,:), &
                potential, field)
            call verify_file(trim(filename), xy, elements(1:m,:), &
                potential, cell_type, field)
        else if (m == 4) then
            call write_vtu(trim(filename), xy(1:2,:), elements(1:m,:), &
                potential, field(1:2,:))
            call verify_file(trim(filename), xy(1:2,:), elements(1:m,:), &
                potential, cell_type, field(1:2,:))
        else
            call write_vtu(trim(filename), xy(1:2,:), &
                elements(1:m,:), potential)
            call verify_file(trim(filename), xy(1:2,:), &
                elements(1:m,:), potential, cell_type)
        end if
    end do
    open(newunit=unit, file=trim(filename), status="old", iostat=ios)
    if (ios /= 0) error stop "could not reopen VTU test file"
    close(unit, status="delete", iostat=ios)
    if (ios /= 0) error stop "could not remove VTU test file"
contains
! ------------------------------------------------------------------------------
    subroutine write_vtu(path, coords, cells, phi, field)
        !! Constructs a mesh and exercises the object-oriented VTU writer.
        character(len=*), intent(in) :: path
        real(real64), intent(in), dimension(:,:) :: coords
        integer, intent(in), dimension(:,:) :: cells
        real(real64), intent(in), dimension(:) :: phi
        real(real64), intent(in), optional, dimension(:,:) :: field
        type(finite_element_mesh) :: mesh
        type(triangle3) :: t3
        type(triangle6) :: t6
        type(quadrilateral4) :: q4
        type(quadrilateral9) :: q9
        type(vtu_writer) :: writer
        integer :: e
        call mesh%initialize(coords, size(cells,2))
        do e = 1, size(cells,2)
            select case (size(cells,1))
            case (3)
                call t3%initialize(cells(:,e))
                call mesh%assign_element(e, t3)
            case (4)
                call q4%initialize(cells(:,e))
                call mesh%assign_element(e, q4)
            case (6)
                call t6%initialize(cells(:,e))
                call mesh%assign_element(e, t6)
            case (9)
                call q9%initialize(cells(:,e))
                call mesh%assign_element(e, q9)
            case default
                error stop "unsupported VTU element"
            end select
        end do
        call writer%write(path, mesh, phi, field)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine verify_file(path, coords, cells, phi, expected_type, field)
        !! Checks the XML records and parses each emitted data array.
        character(len=*), intent(in) :: path
            !! VTU file to inspect.
        real(real64), intent(in), dimension(:,:) :: coords
            !! Original point coordinates.
        integer, intent(in), dimension(:,:) :: cells
            !! Original one-based element connectivity.
        real(real64), intent(in), dimension(:) :: phi
            !! Original nodal potentials.
        integer, intent(in) :: expected_type
            !! Expected VTK cell type.
        real(real64), intent(in), optional, dimension(:,:) :: field
            !! Expected nodal vectors, with two or three components.
        integer :: u, status, point, cell, kind
        integer :: connectivity(size(cells,1))
        integer(int64) :: offset
        real(real64) :: xyz(3), expected(3), value
        character(len=256) :: piece

        open(newunit=u, file=path, status="old", action="read", iostat=status)
        if (status /= 0) error stop "could not open output VTU"
        call expect_record(u, '<?xml version="1.0"?>')
        call expect_record(u, &
            '<VTKFile type="UnstructuredGrid" version="0.1"' // &
            ' byte_order="LittleEndian">')
        call expect_record(u, '<UnstructuredGrid>')
        write(piece, '(a,i0,a,i0,a)') '<Piece NumberOfPoints="', &
            size(coords,2), '" NumberOfCells="', size(cells,2), '">'
        call expect_record(u, trim(piece))
        call expect_record(u, '<Points>')
        call expect_record(u, &
            '<DataArray type="Float64" NumberOfComponents="3" format="ascii">')
        do point = 1, size(coords,2)
            read(u, *, iostat=status) xyz
            if (status /= 0) error stop "invalid VTU point"
            expected = 0.0d0
            expected(1:size(coords,1)) = coords(:,point)
            if (any(xyz /= expected)) error stop "incorrect VTU point"
        end do
        call expect_record(u, '</DataArray>')
        call expect_record(u, '</Points>')
        call expect_record(u, '<Cells>')
        call expect_record(u, &
            '<DataArray type="Int64" Name="connectivity" format="ascii">')
        do cell = 1, size(cells,2)
            read(u, *, iostat=status) connectivity
            if (status /= 0) error stop "invalid VTU connectivity record"
            if (any(connectivity /= cells(:,cell)-1)) &
                error stop "incorrect VTU connectivity"
        end do
        call expect_record(u, '</DataArray>')
        call expect_record(u, &
            '<DataArray type="Int64" Name="offsets" format="ascii">')
        do cell = 1, size(cells,2)
            read(u, *, iostat=status) offset
            if (status /= 0) error stop "invalid VTU offset"
            if (offset /= int(cell,int64)*int(size(cells,1),int64)) &
                error stop "incorrect VTU offset"
        end do
        call expect_record(u, '</DataArray>')
        call expect_record(u, &
            '<DataArray type="UInt8" Name="types" format="ascii">')
        do cell = 1, size(cells,2)
            read(u, *, iostat=status) kind
            if (status /= 0) error stop "invalid VTU cell type"
            if (kind /= expected_type) error stop "incorrect VTU cell type"
        end do
        call expect_record(u, '</DataArray>')
        call expect_record(u, '</Cells>')
        if (present(field)) then
            call expect_record(u, &
                '<PointData Scalars="potential" Vectors="electric_field">')
        else
            call expect_record(u, '<PointData Scalars="potential">')
        end if
        call expect_record(u, &
            '<DataArray type="Float64" Name="potential" format="ascii">')
        do point = 1, size(phi)
            read(u, *, iostat=status) value
            if (status /= 0) error stop "invalid VTU potential record"
            if (value /= phi(point)) error stop "incorrect VTU potential"
        end do
        call expect_record(u, '</DataArray>')
        if (present(field)) then
            call expect_record(u, &
                '<DataArray type="Float64" Name="electric_field"' // &
                ' NumberOfComponents="3" format="ascii">')
            do point = 1, size(phi)
                read(u, *, iostat=status) xyz
                if (status /= 0) error stop "invalid VTU field record"
                expected = 0.0d0
                expected(1:size(field,1)) = field(:,point)
                if (any(xyz /= expected)) error stop "incorrect VTU field"
            end do
            call expect_record(u, '</DataArray>')
        end if
        call expect_record(u, '</PointData>')
        call expect_record(u, '</Piece>')
        call expect_record(u, '</UnstructuredGrid>')
        call expect_record(u, '</VTKFile>')
        close(u)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine expect_record(unit, expected)
        !! Checks a required XML record, ignoring leading whitespace.
        integer, intent(in) :: unit
            !! Open input unit.
        character(len=*), intent(in) :: expected
            !! Expected complete record.
        character(len=256) :: line
        integer :: status

        read(unit, '(a)', iostat=status) line
        if (status /= 0) error stop "missing VTU XML record"
        if (trim(adjustl(line)) /= expected) error stop "incorrect VTU XML"
    end subroutine
end program
