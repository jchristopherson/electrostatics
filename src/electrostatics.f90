! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module electrostatics
    !! Public umbrella for the electrostatics library.
    use electrostatics_elements, only : element_matrices
    use electrostatics_static, only : solve_static, progress_callback
    implicit none
    private
    public :: element_matrices
    public :: solve_static
    public :: progress_callback
end module
