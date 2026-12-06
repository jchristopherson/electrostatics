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
