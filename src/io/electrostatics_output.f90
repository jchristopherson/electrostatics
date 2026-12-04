! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module electrostatics_output
    !! Common interface for solution output formats.
    use iso_fortran_env, only : real64
    use electrostatics_mesh, only : finite_element_mesh
    implicit none
    private
    public :: solution_writer

    type, abstract :: solution_writer
        !! Writes a mesh, nodal potential and optional nodal electric field.
    contains
        procedure(write_solution), deferred :: write
    end type

    abstract interface
        subroutine write_solution(this, filename, mesh, potential, &
            electric_field)
            !! Writes solution data, replacing the requested output file.
            import solution_writer, finite_element_mesh, real64
            class(solution_writer), intent(in) :: this
                !! Output format.
            character(len=*), intent(in) :: filename
                !! Destination path.
            type(finite_element_mesh), intent(in) :: mesh
                !! Fully populated finite-element mesh.
            real(real64), intent(in), dimension(:) :: potential
                !! Nodal potentials in volts.
            real(real64), intent(in), optional, dimension(:,:) :: electric_field
                !! Nodal electric field in V/m, shape (2 or 3, node count).
        end subroutine
    end interface
end module
