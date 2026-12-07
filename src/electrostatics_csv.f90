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
module electrostatics_csv
    !! CSV export of nodal electrostatic solutions.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use electrostatics_mesh, only : finite_element_mesh
    use electrostatics_output, only : solution_writer
    implicit none
    private
    public :: csv_writer

    type, extends(solution_writer) :: csv_writer
        !! Writes a header and one row per mesh node; connectivity is omitted.
    contains
        procedure :: write => write_csv
    end type
contains
! ------------------------------------------------------------------------------
    subroutine write_csv(this, filename, mesh, potential, electric_field)
        !! Writes node, coordinates, potential and optional field columns.
        !! Coordinates are in metres, potential in volts, and field in V/m.
        !! Existing files
        !! are replaced. Invalid input or I/O errors cause ERROR STOP; a failed
        !! write may leave an incomplete file.
        class(csv_writer), intent(in) :: this
            !! CSV output format.
        character(len=*), intent(in) :: filename
            !! Destination path.
        type(finite_element_mesh), intent(in) :: mesh
            !! Fully populated finite-element mesh.
        real(real64), intent(in), dimension(:) :: potential
            !! Finite nodal potential values in volts.
        real(real64), intent(in), optional, dimension(:,:) :: electric_field
            !! Finite nodal field in V/m, shape (2 or 3, node count).
        integer :: n, i, unit, ios, nd, nv
        real(real64) :: values(7)
        character(len=:), allocatable :: header
        character(len=512) :: iomsg
        call mesh%validate()
        n = size(mesh%coordinates,2)
        nd = size(mesh%coordinates,1)
        if (len_trim(filename) == 0) error stop "empty CSV filename"
        if (size(potential) /= n) error stop "invalid CSV potential dimensions"
        if (.not.all(ieee_is_finite(potential))) &
            error stop "invalid CSV potential"
        if (present(electric_field)) then
            if ((size(electric_field,1) /= 2 .and. &
                size(electric_field,1) /= 3) .or. &
                size(electric_field,2) /= n) &
                error stop "invalid CSV field dimensions"
            if (.not.all(ieee_is_finite(electric_field))) &
                error stop "invalid CSV electric field"
        end if
        open(newunit=unit, file=filename, status="replace", action="write", &
            form="formatted", decimal="point", iostat=ios, iomsg=iomsg)
        call check_io(ios, iomsg)
        header = "node,x_m,y_m"
        if (nd == 3) header = header // ",z_m"
        header = header // ",potential_V"
        if (present(electric_field)) then
            header = header // ",Ex_V_per_m,Ey_V_per_m"
            if (size(electric_field,1) == 3) header = header // ",Ez_V_per_m"
        end if
        write(unit, '(a)', iostat=ios, iomsg=iomsg) header
        call check_io(ios, iomsg)
        do i = 1, n
            values(1:nd) = mesh%coordinates(:,i)
            values(nd+1) = potential(i)
            nv = nd+1
            if (present(electric_field)) then
                values(nv+1:nv+size(electric_field,1)) = electric_field(:,i)
                nv = nv+size(electric_field,1)
            end if
            write(unit, '(i0,*(",",es24.16e3))', iostat=ios, iomsg=iomsg) &
                i, values(1:nv)
            call check_io(ios, iomsg)
        end do
        close(unit, iostat=ios, iomsg=iomsg)
        call check_io(ios, iomsg)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_io(status, message)
        !! Terminates with the I/O diagnostic if a file operation failed.
        integer, intent(in) :: status
            !! I/O status.
        character(len=*), intent(in) :: message
            !! I/O diagnostic.
        if (status /= 0) error stop "CSV I/O failure: " // trim(message)
    end subroutine
end module
