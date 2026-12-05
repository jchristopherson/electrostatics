! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module electrostatics
    !! Public umbrella for the electrostatics library.
    use electrostatics_boundary_types
    use electrostatics_element_types
    use electrostatics_fields
    use electrostatics_mesh
    use electrostatics_output
    use electrostatics_csv
    use electrostatics_vtu
    use electrostatics_gmsh
    use electrostatics_static
end module
