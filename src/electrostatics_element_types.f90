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
module electrostatics_element_types
    !! Extensible element contracts and two-dimensional Lagrange elements.
    use iso_fortran_env, only : real64
    use electrostatics_elements, only : element_matrices, element_electric_field
    implicit none
    private
    public :: finite_element
    public :: triangle3
    public :: triangle6
    public :: quadrilateral4
    public :: quadrilateral9

    type, abstract :: finite_element
        !! An element owns connectivity but not mesh coordinates or materials.
        private
        integer, allocatable, dimension(:) :: nodes
    contains
        procedure :: initialize => initialize_element
            !! Assign the element's mesh-node connectivity.
        procedure :: connectivity => element_connectivity
            !! Return connectivity in local operator and VTK order.
        procedure(element_count), deferred :: node_count
            !! Return the number of local nodes.
        procedure(element_count), deferred :: edge_count
            !! Return the number of local edges.
        procedure(element_count), deferred :: vtk_type
            !! Return the VTK cell type for the stored local node order.
        procedure(element_edge), deferred :: edge_nodes
            !! Return the global nodes of one local edge.
        procedure(element_operator), deferred :: matrices
            !! Evaluate the local stiffness and load.
        procedure(element_field), deferred :: field
            !! Evaluate the local nodal field and area.
    end type

    type, abstract, extends(finite_element) :: lagrange_element
        !! Shared integration for the built-in 2D Lagrange elements.
    contains
        procedure :: edge_count => lagrange_edge_count
        procedure :: edge_nodes => lagrange_edge_nodes
        procedure :: matrices => lagrange_matrices
        procedure :: field => lagrange_field
    end type

    type, extends(lagrange_element) :: triangle3
    contains
        procedure :: node_count => count3
        procedure :: vtk_type => vtk3
    end type
    type, extends(lagrange_element) :: triangle6
    contains
        procedure :: node_count => count6
        procedure :: vtk_type => vtk6
    end type
    type, extends(lagrange_element) :: quadrilateral4
    contains
        procedure :: node_count => count4
        procedure :: vtk_type => vtk4
    end type
    type, extends(lagrange_element) :: quadrilateral9
    contains
        procedure :: node_count => count9
        procedure :: vtk_type => vtk9
    end type

    abstract interface
        pure integer function element_count(this) result(n)
            !! Returns a fixed topological count or VTK cell type.
            import finite_element
            class(finite_element), intent(in) :: this
                !! Element to query.
        end function
        function element_edge(this, edge) result(nodes)
            !! Returns one edge's global node indices.
            import finite_element
            class(finite_element), intent(in) :: this
                !! Initialized element.
            integer, intent(in) :: edge
                !! One-based local edge index.
            integer, allocatable, dimension(:) :: nodes
                !! Endpoints followed by ordered interior interpolation nodes.
        end function
        subroutine element_operator(this, xy, permittivity, charge, &
            stiffness, load)
            !! Integrates the local stiffness and charge vector.
            import finite_element, real64
            class(finite_element), intent(in) :: this
                !! Initialized element.
            real(real64), intent(in), dimension(:,:) :: xy
                !! Coordinates in local node order, in metres.
            real(real64), intent(in) :: permittivity
                !! Absolute permittivity in F/m.
            real(real64), intent(in) :: charge
                !! Volume charge density in C/m**3.
            real(real64), intent(out), dimension(:,:) :: stiffness
                !! Local stiffness matrix.
            real(real64), intent(out), dimension(:) :: load
                !! Local charge vector.
        end subroutine
        subroutine element_field(this, xy, potential, field, area)
            !! Recovers the nodal electric field and element area.
            import finite_element, real64
            class(finite_element), intent(in) :: this
                !! Initialized element.
            real(real64), intent(in), dimension(:,:) :: xy
                !! Coordinates in local node order, in metres.
            real(real64), intent(in), dimension(:) :: potential
                !! Local nodal potentials in volts.
            real(real64), intent(out), dimension(:,:) :: field
                !! Local nodal electric field in V/m.
            real(real64), intent(out) :: area
                !! Element area in m**2.
        end subroutine
    end interface

contains
! ------------------------------------------------------------------------------
    subroutine initialize_element(this, nodes)
        !! Assigns distinct, positive one-based node indices; invalid input
        !! terminates with ERROR STOP.
        class(finite_element), intent(inout) :: this
            !! Element to initialize.
        integer, intent(in), dimension(:) :: nodes
            !! Connectivity in the element's local order.
        integer :: i, j
        if (size(nodes) /= this%node_count() .or. any(nodes < 1)) &
            error stop "invalid element connectivity"
        do i = 1, size(nodes)
            do j = i+1, size(nodes)
                if (nodes(i) == nodes(j)) &
                    error stop "repeated element node"
            end do
        end do
        this%nodes = nodes
    end subroutine

! ------------------------------------------------------------------------------
    function element_connectivity(this) result(nodes)
        !! Returns a copy of the initialized element connectivity.
        class(finite_element), intent(in) :: this
            !! Initialized element.
        integer, allocatable, dimension(:) :: nodes
            !! One-based mesh node indices.
        if (.not.allocated(this%nodes)) error stop "uninitialized element"
        nodes = this%nodes
    end function

! ------------------------------------------------------------------------------
    pure integer function lagrange_edge_count(this) result(n)
        !! Returns the number of edges of a built-in element.
        class(lagrange_element), intent(in) :: this
            !! Element to query.
        n = 4
        if (this%node_count() == 3 .or. this%node_count() == 6) n = 3
    end function

! ------------------------------------------------------------------------------
    function lagrange_edge_nodes(this, edge) result(nodes)
        !! Returns Gmsh-ordered edge connectivity; rejects invalid indices.
        class(lagrange_element), intent(in) :: this
            !! Initialized element.
        integer, intent(in) :: edge
            !! One-based local edge index.
        integer, allocatable, dimension(:) :: nodes
            !! Edge endpoints followed by its midpoint for quadratic edges.
        integer, allocatable, dimension(:) :: conn
        integer :: next, count
        count = this%edge_count()
        if (edge < 1 .or. edge > count) error stop "invalid element edge"
        conn = this%connectivity()
        next = mod(edge, count)+1
        if (this%node_count() == 3 .or. this%node_count() == 4) then
            nodes = [conn(edge), conn(next)]
        else
            nodes = [conn(edge), conn(next), conn(count+edge)]
        end if
    end function

! ------------------------------------------------------------------------------
    subroutine lagrange_matrices(this, xy, permittivity, charge, &
        stiffness, load)
        !! Integrates a built-in element; invalid inputs cause ERROR STOP.
        class(lagrange_element), intent(in) :: this
            !! Element whose type determines the local node count.
        real(real64), intent(in), dimension(:,:) :: xy
            !! Local 2D coordinates in metres.
        real(real64), intent(in) :: permittivity
            !! Absolute permittivity in F/m.
        real(real64), intent(in) :: charge
            !! Volume charge density in C/m**3.
        real(real64), intent(out), dimension(:,:) :: stiffness
            !! Local stiffness matrix.
        real(real64), intent(out), dimension(:) :: load
            !! Local charge vector.
        if (size(xy,2) /= this%node_count()) &
            error stop "invalid element coordinates"
        call element_matrices(xy, permittivity, charge, stiffness, load)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine lagrange_field(this, xy, potential, field, area)
        !! Evaluates the built-in element's field; errors cause ERROR STOP.
        class(lagrange_element), intent(in) :: this
            !! Element whose type determines the local node count.
        real(real64), intent(in), dimension(:,:) :: xy
            !! Local 2D coordinates in metres.
        real(real64), intent(in), dimension(:) :: potential
            !! Local potentials in volts.
        real(real64), intent(out), dimension(:,:) :: field
            !! Local nodal electric field in V/m.
        real(real64), intent(out) :: area
            !! Integrated area in m**2.
        if (size(xy,2) /= this%node_count()) &
            error stop "invalid element coordinates"
        call element_electric_field(xy, potential, field, area)
    end subroutine

! ------------------------------------------------------------------------------
    pure integer function count3(this) result(n)
        !! Returns the node count of a linear triangle.
        class(triangle3), intent(in) :: this
            !! Element to query.
        n = 3
    end function
! ------------------------------------------------------------------------------
    pure integer function count6(this) result(n)
        !! Returns the node count of a quadratic triangle.
        class(triangle6), intent(in) :: this
            !! Element to query.
        n = 6
    end function
! ------------------------------------------------------------------------------
    pure integer function count4(this) result(n)
        !! Returns the node count of a linear quadrilateral.
        class(quadrilateral4), intent(in) :: this
            !! Element to query.
        n = 4
    end function
! ------------------------------------------------------------------------------
    pure integer function count9(this) result(n)
        !! Returns the node count of a quadratic quadrilateral.
        class(quadrilateral9), intent(in) :: this
            !! Element to query.
        n = 9
    end function
! ------------------------------------------------------------------------------
    pure integer function vtk3(this) result(n)
        !! Returns the VTK linear-triangle cell type.
        class(triangle3), intent(in) :: this
            !! Element to query.
        n = 5
    end function
! ------------------------------------------------------------------------------
    pure integer function vtk6(this) result(n)
        !! Returns the VTK quadratic-triangle cell type.
        class(triangle6), intent(in) :: this
            !! Element to query.
        n = 22
    end function
! ------------------------------------------------------------------------------
    pure integer function vtk4(this) result(n)
        !! Returns the VTK linear-quadrilateral cell type.
        class(quadrilateral4), intent(in) :: this
            !! Element to query.
        n = 9
    end function
! ------------------------------------------------------------------------------
    pure integer function vtk9(this) result(n)
        !! Returns the VTK biquadratic-quadrilateral cell type.
        class(quadrilateral9), intent(in) :: this
            !! Element to query.
        n = 28
    end function
end module
