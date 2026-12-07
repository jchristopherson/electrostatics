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
module electrostatics_boundary_types
    !! Polymorphic boundary conditions independent of the mesh.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use electrostatics_mesh, only : finite_element_mesh
    use electrostatics_boundary, only : set_potential, add_surface_charge
    implicit none
    private
    public :: boundary_condition
    public :: boundary_condition_set
    public :: potential_condition
    public :: surface_charge_condition
    public :: normal_displacement_condition

    type, abstract :: boundary_condition
        !! A condition contributes prescribed values or boundary loads.
    contains
        procedure(apply_condition), deferred :: apply
    end type

    type :: condition_entry
        class(boundary_condition), allocatable :: condition
    end type

    type :: boundary_condition_set
        !! Owns independent copies of heterogeneous conditions.
        private
        type(condition_entry), allocatable, dimension(:) :: entries
    contains
        procedure :: add => add_condition
        procedure :: clear => clear_conditions
        procedure :: apply => apply_conditions
    end type

    type, extends(boundary_condition) :: potential_condition
        !! A constant potential on named or explicitly selected nodes.
        private
        integer, allocatable, dimension(:) :: nodes
        character(len=:), allocatable :: name
        real(real64) :: value = 0.0d0
    contains
        procedure :: on_nodes => potential_on_nodes
        procedure :: on_boundary => potential_on_boundary
        procedure :: apply => apply_potential
    end type

    type, abstract, extends(boundary_condition) :: edge_condition
        !! A constant weak-form boundary density on exterior edges.
        private
        integer, allocatable, dimension(:,:) :: edges
        character(len=:), allocatable :: name
        real(real64) :: value = 0.0d0
    contains
        procedure :: on_edges => condition_on_edges
        procedure :: on_boundary => condition_on_boundary
        procedure :: apply => apply_edge_condition
        procedure(condition_sign), deferred :: load_sign
    end type

    type, extends(edge_condition) :: surface_charge_condition
        !! A constant surface charge density in C/m**2.
    contains
        procedure :: load_sign => charge_sign
    end type

    type, extends(edge_condition) :: normal_displacement_condition
        !! A constant outward electric displacement flux in C/m**2.
    contains
        procedure :: load_sign => displacement_sign
    end type

    abstract interface
        subroutine apply_condition(this, mesh, fixed, prescribed, load)
            !! Applies one condition to the caller-owned boundary arrays.
            import boundary_condition, finite_element_mesh, real64
            class(boundary_condition), intent(in) :: this
                !! Condition to apply.
            type(finite_element_mesh), intent(in) :: mesh
                !! Mesh used to resolve selections.
            logical, intent(inout), dimension(:) :: fixed
                !! Prescribed-node flags.
            real(real64), intent(inout), dimension(:) :: prescribed
                !! Prescribed nodal potentials in volts.
            real(real64), intent(inout), dimension(:) :: load
                !! Accumulated nodal boundary loads in C/m.
        end subroutine
        pure real(real64) function condition_sign(this) result(sign)
            !! Returns the weak-form sign of an edge density.
            import edge_condition, real64
            class(edge_condition), intent(in) :: this
                !! Condition to query.
        end function
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine add_condition(this, condition)
        !! Appends an independent copy of a condition.
        class(boundary_condition_set), intent(inout) :: this
            !! Set to extend.
        class(boundary_condition), intent(in) :: condition
            !! Condition to copy.
        type(condition_entry), allocatable, dimension(:) :: tmp
        integer :: n
        n = 0
        if (allocated(this%entries)) n = size(this%entries)
        allocate(tmp(n+1))
        if (n > 0) tmp(1:n) = this%entries
        allocate(tmp(n+1)%condition, source=condition)
        call move_alloc(tmp, this%entries)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine clear_conditions(this)
        !! Removes all conditions from the set.
        class(boundary_condition_set), intent(inout) :: this
            !! Set to clear.
        if (allocated(this%entries)) deallocate(this%entries)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine apply_conditions(this, mesh, fixed, prescribed, load)
        !! Applies the conditions in insertion order. Conflicting potentials,
        !! invalid selections and invalid array dimensions cause ERROR STOP.
        class(boundary_condition_set), intent(in) :: this
            !! Condition set.
        type(finite_element_mesh), intent(in) :: mesh
            !! Mesh against which selections are resolved.
        logical, intent(inout), dimension(:) :: fixed
            !! Prescribed-node flags.
        real(real64), intent(inout), dimension(:) :: prescribed
            !! Prescribed potentials in volts.
        real(real64), intent(inout), dimension(:) :: load
            !! Accumulated boundary loads in C/m.
        integer :: i, n
        call mesh%validate()
        n = size(mesh%coordinates,2)
        if (size(fixed) /= n .or. size(prescribed) /= n .or. &
            size(load) /= n) error stop "invalid boundary dimensions"
        if (.not.allocated(this%entries)) return
        do i = 1, size(this%entries)
            call this%entries(i)%condition%apply(mesh, fixed, prescribed, load)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine potential_on_nodes(this, nodes, value)
        !! Configures a constant nodal potential; invalid values cause
        !! ERROR STOP. Node indices are checked against the mesh when applied.
        class(potential_condition), intent(inout) :: this
            !! Condition to configure.
        integer, intent(in), dimension(:) :: nodes
            !! One-based node indices.
        real(real64), intent(in) :: value
            !! Potential in volts.
        if (.not.ieee_is_finite(value)) error stop "invalid boundary potential"
        if (any(nodes < 1)) error stop "invalid boundary node"
        if (allocated(this%name)) deallocate(this%name)
        this%nodes = nodes
        this%value = value
    end subroutine

! ------------------------------------------------------------------------------
    subroutine potential_on_boundary(this, name, value)
        !! Configures a constant potential on a named mesh selection.
        !! Invalid names or values cause ERROR STOP.
        class(potential_condition), intent(inout) :: this
            !! Condition to configure.
        character(len=*), intent(in) :: name
            !! Case-sensitive mesh selection name.
        real(real64), intent(in) :: value
            !! Potential in volts.
        if (len_trim(name) == 0) error stop "empty boundary name"
        if (.not.ieee_is_finite(value)) error stop "invalid boundary potential"
        if (allocated(this%nodes)) deallocate(this%nodes)
        this%name = trim(name)
        this%value = value
    end subroutine

! ------------------------------------------------------------------------------
    subroutine apply_potential(this, mesh, fixed, prescribed, load)
        !! Resolves and applies the prescribed potential.
        class(potential_condition), intent(in) :: this
            !! Configured condition.
        type(finite_element_mesh), intent(in) :: mesh
            !! Mesh containing the selected nodes.
        logical, intent(inout), dimension(:) :: fixed
            !! Prescribed-node flags.
        real(real64), intent(inout), dimension(:) :: prescribed
            !! Prescribed nodal potentials in volts.
        real(real64), intent(inout), dimension(:) :: load
            !! Boundary loads, unchanged by this condition.
        integer, allocatable, dimension(:) :: nodes
        if (allocated(this%name)) then
            nodes = mesh%boundary_nodes(this%name)
        else if (allocated(this%nodes)) then
            nodes = this%nodes
        else
            error stop "uninitialized potential condition"
        end if
        call set_potential(nodes, this%value, fixed, prescribed)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine condition_on_edges(this, edges, value)
        !! Configures a constant density on explicit exterior edges. The mesh
        !! validates the selection when the condition is applied.
        class(edge_condition), intent(inout) :: this
            !! Condition to configure.
        integer, intent(in), dimension(:,:) :: edges
            !! One-based Gmsh-ordered edge connectivity.
        real(real64), intent(in) :: value
            !! Surface density or outward flux in C/m**2.
        if (.not.ieee_is_finite(value)) error stop "invalid boundary density"
        if (size(edges,1) /= 2 .and. size(edges,1) /= 3) &
            error stop "unsupported boundary edge"
        if (any(edges < 1)) error stop "invalid boundary node"
        if (allocated(this%name)) deallocate(this%name)
        this%edges = edges
        this%value = value
    end subroutine

! ------------------------------------------------------------------------------
    subroutine condition_on_boundary(this, name, value)
        !! Configures a constant density on a named exterior edge selection.
        class(edge_condition), intent(inout) :: this
            !! Condition to configure.
        character(len=*), intent(in) :: name
            !! Case-sensitive mesh selection name.
        real(real64), intent(in) :: value
            !! Surface density or outward flux in C/m**2.
        if (len_trim(name) == 0) error stop "empty boundary name"
        if (.not.ieee_is_finite(value)) error stop "invalid boundary density"
        if (allocated(this%edges)) deallocate(this%edges)
        this%name = trim(name)
        this%value = value
    end subroutine

! ------------------------------------------------------------------------------
    subroutine apply_edge_condition(this, mesh, fixed, prescribed, load)
        !! Resolves exterior edges and accumulates their consistent loads.
        class(edge_condition), intent(in) :: this
            !! Configured condition.
        type(finite_element_mesh), intent(in) :: mesh
            !! Mesh containing the selected edges.
        logical, intent(inout), dimension(:) :: fixed
            !! Prescribed-node flags, unchanged by this condition.
        real(real64), intent(inout), dimension(:) :: prescribed
            !! Prescribed potentials, unchanged by this condition.
        real(real64), intent(inout), dimension(:) :: load
            !! Accumulated boundary loads in C/m.
        integer, allocatable, dimension(:,:) :: edges
        real(real64), allocatable, dimension(:) :: density
        if (allocated(this%name)) then
            edges = mesh%boundary_edges(this%name)
        else if (allocated(this%edges)) then
            edges = this%edges
            call mesh%validate_edges(edges)
        else
            error stop "uninitialized edge condition"
        end if
        allocate(density(size(edges,2)), source=this%load_sign()*this%value)
        call add_surface_charge(mesh%coordinates, edges, density, load)
    end subroutine

! ------------------------------------------------------------------------------
    pure real(real64) function charge_sign(this) result(sign)
        !! Positive surface charge adds to the right-hand side.
        class(surface_charge_condition), intent(in) :: this
            !! Surface charge condition.
        sign = 1.0d0
    end function

! ------------------------------------------------------------------------------
    pure real(real64) function displacement_sign(this) result(sign)
        !! Positive outward displacement subtracts from the right-hand side.
        class(normal_displacement_condition), intent(in) :: this
            !! Outward displacement condition.
        sign = -1.0d0
    end function
end module
