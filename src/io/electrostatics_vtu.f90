! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module electrostatics_vtu
    !! ParaView-compatible XML unstructured-grid output.
    use iso_fortran_env, only : real64, int64
    use ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    public :: write_vtu

contains
! ------------------------------------------------------------------------------
    subroutine write_vtu(filename, xy, elements, potential)
        !! Writes an ASCII VTU file with nodal electric potential. Existing
        !! files are replaced. All cells must have the same supported type:
        !! Gmsh-ordered 3/6-node triangles or 4/9-node quadrilaterals.
        !! Input errors and I/O failures terminate with ERROR STOP; an I/O
        !! failure may leave a partially written file.
        character(len=*), intent(in) :: filename
            !! Output path, conventionally ending in .vtu.
        real(real64), intent(in), dimension(:,:) :: xy
            !! Finite coordinates in metres, shape (2 or 3, node count).
            !! Two-dimensional coordinates are written with zero z.
        integer, intent(in), dimension(:,:) :: elements
            !! One-based Gmsh-ordered connectivity, one cell per column.
        real(real64), intent(in), dimension(:) :: potential
            !! Finite nodal potential values in volts.
        integer :: n, m, ne, cell_type, unit, ios, i
        real(real64) :: z
        character(len=512) :: iomsg

        n = size(xy, 2)
        m = size(elements, 1)
        ne = size(elements, 2)
        if (len_trim(filename) == 0) error stop "empty VTU filename"
        if (size(xy, 1) /= 2 .and. size(xy, 1) /= 3) &
            error stop "invalid VTU coordinate dimensions"
        if (n == 0 .or. ne == 0) error stop "empty VTU mesh"
        if (size(potential) /= n) error stop "invalid VTU potential dimensions"
        if (.not.all(ieee_is_finite(xy))) error stop "invalid VTU coordinates"
        if (.not.all(ieee_is_finite(potential))) &
            error stop "invalid VTU potential"
        if (any(elements < 1) .or. any(elements > n)) &
            error stop "invalid VTU connectivity"

        ! Gmsh and VTK use the same local order for these four cell types.
        select case (m)
        case (3)
            cell_type = 5
        case (4)
            cell_type = 9
        case (6)
            cell_type = 22
        case (9)
            cell_type = 28
        case default
            error stop "unsupported VTU element"
        end select

        iomsg = ""
        open(newunit=unit, file=filename, status="replace", action="write", &
            form="formatted", decimal="point", iostat=ios, iomsg=iomsg)
        call check_io(ios, iomsg)
        call write_text(unit, '<?xml version="1.0"?>')
        call write_text(unit, &
            '<VTKFile type="UnstructuredGrid" version="0.1"' // &
            ' byte_order="LittleEndian">')
        call write_text(unit, '  <UnstructuredGrid>')
        write(unit, '(a,i0,a,i0,a)', iostat=ios, iomsg=iomsg) &
            '    <Piece NumberOfPoints="', n, '" NumberOfCells="', ne, '">'
        call check_io(ios, iomsg)
        call write_text(unit, '      <Points>')
        call write_text(unit, &
            '        <DataArray type="Float64" NumberOfComponents="3"' // &
            ' format="ascii">')
        do i = 1, n
            z = 0.0d0
            if (size(xy, 1) == 3) z = xy(3,i)
            write(unit, '(3(es24.16e3,1x))', iostat=ios, iomsg=iomsg) &
                xy(1,i), xy(2,i), z
            call check_io(ios, iomsg)
        end do
        call write_text(unit, '        </DataArray>')
        call write_text(unit, '      </Points>')
        call write_text(unit, '      <Cells>')
        call write_text(unit, &
            '        <DataArray type="Int64" Name="connectivity"' // &
            ' format="ascii">')
        do i = 1, ne
            ! VTK connectivity is zero-based, unlike the library's arrays.
            write(unit, '(*(i0,1x))', iostat=ios, iomsg=iomsg) &
                elements(:,i) - 1
            call check_io(ios, iomsg)
        end do
        call write_text(unit, '        </DataArray>')
        call write_text(unit, &
            '        <DataArray type="Int64" Name="offsets" format="ascii">')
        do i = 1, ne
            write(unit, '(i0)', iostat=ios, iomsg=iomsg) &
                int(m,int64)*int(i,int64)
            call check_io(ios, iomsg)
        end do
        call write_text(unit, '        </DataArray>')
        call write_text(unit, &
            '        <DataArray type="UInt8" Name="types" format="ascii">')
        do i = 1, ne
            write(unit, '(i0)', iostat=ios, iomsg=iomsg) cell_type
            call check_io(ios, iomsg)
        end do
        call write_text(unit, '        </DataArray>')
        call write_text(unit, '      </Cells>')
        call write_text(unit, '      <PointData Scalars="potential">')
        call write_text(unit, &
            '        <DataArray type="Float64" Name="potential"' // &
            ' format="ascii">')
        do i = 1, n
            write(unit, '(es24.16e3)', iostat=ios, iomsg=iomsg) potential(i)
            call check_io(ios, iomsg)
        end do
        call write_text(unit, '        </DataArray>')
        call write_text(unit, '      </PointData>')
        call write_text(unit, '    </Piece>')
        call write_text(unit, '  </UnstructuredGrid>')
        call write_text(unit, '</VTKFile>')
        close(unit, iostat=ios, iomsg=iomsg)
        call check_io(ios, iomsg)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine write_text(unit, text)
        !! Writes one XML record, terminating on I/O failure.
        integer, intent(in) :: unit
            !! Open output unit.
        character(len=*), intent(in) :: text
            !! XML record to write.
        integer :: ios
        character(len=512) :: iomsg

        iomsg = ""
        write(unit, '(a)', iostat=ios, iomsg=iomsg) text
        call check_io(ios, iomsg)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_io(status, message)
        !! Terminates with the I/O diagnostic if a file operation failed.
        integer, intent(in) :: status
            !! I/O status returned by the operation.
        character(len=*), intent(in) :: message
            !! I/O message returned by the operation on failure.

        if (status /= 0) error stop "VTU I/O failure: " // trim(message)
    end subroutine
end module
