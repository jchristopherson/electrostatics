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
module electrostatics_mesh
    !! Heterogeneous finite-element meshes and named boundary selections.
    use iso_fortran_env, only : real64, int64
    use ieee_arithmetic, only : ieee_is_finite
    use electrostatics_element_types, only : finite_element
    implicit none
    private
    public :: mesh_element
    public :: finite_element_mesh

    type :: mesh_element
        !! Owns one polymorphic element.
        class(finite_element), allocatable :: element
            !! Element with one-based node-table connectivity.
    end type

    type :: boundary_selection
        character(len=:), allocatable :: name
        integer, allocatable, dimension(:) :: nodes
        integer, allocatable, dimension(:,:) :: edges
    end type

    type :: edge_record
        integer, allocatable, dimension(:) :: nodes
        integer :: count = 0
    end type

    type :: finite_element_mesh
        !! Owns coordinates, elements and named selections, but no conditions.
        real(real64), allocatable, dimension(:,:) :: coordinates
            !! Nodal coordinates in metres, shape (2 or 3, node count).
        type(mesh_element), allocatable, dimension(:) :: elements
            !! Heterogeneous element collection in material-array order.
        type(boundary_selection), allocatable, private, dimension(:) :: &
            boundaries
    contains
        procedure :: initialize => initialize_mesh
        procedure :: assign_element
        procedure :: define_node_set
        procedure :: define_boundary
        procedure :: boundary_nodes
        procedure :: boundary_edges
        procedure :: validate_edges
        procedure :: validate => validate_mesh
    end type
contains
! ------------------------------------------------------------------------------
    subroutine initialize_mesh(this, coordinates, element_count)
        !! Initializes a mesh, clearing prior elements and selections.
        !! Invalid input causes ERROR STOP.
        class(finite_element_mesh), intent(inout) :: this
            !! Mesh to initialize.
        real(real64), intent(in), dimension(:,:) :: coordinates
            !! Finite coordinates in metres, shape (2 or 3, node count).
        integer, intent(in) :: element_count
            !! Positive number of element slots.
        if ((size(coordinates,1) /= 2 .and. size(coordinates,1) /= 3) .or. &
            size(coordinates,2) == 0 .or. &
            element_count <= 0) error stop "invalid mesh dimensions"
        if (.not.all(ieee_is_finite(coordinates))) &
            error stop "invalid mesh coordinates"
        this%coordinates = coordinates
        if (allocated(this%elements)) deallocate(this%elements)
        if (allocated(this%boundaries)) deallocate(this%boundaries)
        allocate(this%elements(element_count), this%boundaries(0))
    end subroutine

! ------------------------------------------------------------------------------
    subroutine assign_element(this, index, element)
        !! Copies an initialized element into a mesh slot. Invalid indices or
        !! connectivity cause ERROR STOP.
        class(finite_element_mesh), intent(inout) :: this
            !! Initialized mesh.
        integer, intent(in) :: index
            !! One-based element slot.
        class(finite_element), intent(in) :: element
            !! Element to copy.
        integer, allocatable, dimension(:) :: nodes
        if (.not.allocated(this%elements) .or. &
            .not.allocated(this%coordinates)) error stop "uninitialized mesh"
        if (index < 1 .or. index > size(this%elements)) &
            error stop "invalid mesh element index"
        nodes = element%connectivity()
        if (size(nodes) /= element%node_count() .or. &
            any(nodes < 1) .or. any(nodes > size(this%coordinates,2))) &
            error stop "invalid mesh connectivity"
        if (allocated(this%elements(index)%element)) &
            deallocate(this%elements(index)%element)
        allocate(this%elements(index)%element, source=element)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine validate_mesh(this)
        !! Checks the node table and each populated element; invalid input
        !! causes ERROR STOP.
        class(finite_element_mesh), intent(in) :: this
            !! Mesh to validate.
        integer, allocatable, dimension(:) :: nodes
        type(edge_record), allocatable, dimension(:) :: edge_index
        integer :: e, i, j
        if (.not.allocated(this%coordinates) .or. &
            .not.allocated(this%elements)) error stop "uninitialized mesh"
        if ((size(this%coordinates,1) /= 2 .and. &
            size(this%coordinates,1) /= 3) .or. &
            size(this%coordinates,2) == 0 .or. size(this%elements) == 0) &
            error stop "invalid mesh dimensions"
        if (.not.all(ieee_is_finite(this%coordinates))) &
            error stop "invalid mesh coordinates"
        do e = 1, size(this%elements)
            if (.not.allocated(this%elements(e)%element)) &
                error stop "unassigned mesh element"
            nodes = this%elements(e)%element%connectivity()
            if (size(nodes) /= this%elements(e)%element%node_count() .or. &
                size(nodes) == 0 .or. any(nodes < 1) .or. &
                any(nodes > size(this%coordinates,2))) &
                error stop "invalid mesh connectivity"
            do i = 1, size(nodes)
                do j = i+1, size(nodes)
                    if (nodes(i) == nodes(j)) &
                        error stop "repeated element node"
                end do
            end do
        end do
        call build_edge_index(this, edge_index)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine define_node_set(this, name, nodes)
        !! Creates or replaces a named node selection; it contains no edges.
        !! Invalid names or node indices cause ERROR STOP.
        class(finite_element_mesh), intent(inout) :: this
            !! Initialized mesh.
        character(len=*), intent(in) :: name
            !! Nonempty, case-sensitive selection name.
        integer, intent(in), dimension(:) :: nodes
            !! One-based mesh nodes.
        integer :: index
        if (.not.allocated(this%coordinates)) error stop "uninitialized mesh"
        if (len_trim(name) == 0) error stop "empty boundary name"
        if (any(nodes < 1) .or. any(nodes > size(this%coordinates,2))) &
            error stop "invalid boundary node"
        index = selection_slot(this, name)
        this%boundaries(index)%nodes = nodes
        if (allocated(this%boundaries(index)%edges)) &
            deallocate(this%boundaries(index)%edges)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine define_boundary(this, name, edges)
        !! Defines a named exterior edge selection and its node set. Edges
        !! must have a common interpolation order. Invalid input causes
        !! ERROR STOP.
        class(finite_element_mesh), intent(inout) :: this
            !! Fully populated mesh.
        character(len=*), intent(in) :: name
            !! Nonempty, case-sensitive selection name.
        integer, intent(in), dimension(:,:) :: edges
            !! Gmsh-ordered exterior edges, one per column.
        logical, allocatable, dimension(:) :: selected
        integer, allocatable, dimension(:) :: nodes
        integer :: index, i
        if (len_trim(name) == 0) error stop "empty boundary name"
        call this%validate_edges(edges)
        allocate(selected(size(this%coordinates,2)), source=.false.)
        do i = 1, size(edges,2)
            selected(edges(:,i)) = .true.
        end do
        nodes = pack([(i, i=1,size(selected))], selected)
        index = selection_slot(this, name)
        this%boundaries(index)%nodes = nodes
        this%boundaries(index)%edges = edges
    end subroutine

! ------------------------------------------------------------------------------
    function boundary_nodes(this, name) result(nodes)
        !! Returns a copy of the named node selection; unknown names cause
        !! ERROR STOP.
        class(finite_element_mesh), intent(in) :: this
            !! Mesh containing the selection.
        character(len=*), intent(in) :: name
            !! Case-sensitive selection name.
        integer, allocatable, dimension(:) :: nodes
            !! Selected one-based node indices.
        integer :: index
        index = find_selection(this, name)
        if (index == 0) error stop "unknown boundary"
        nodes = this%boundaries(index)%nodes
    end function

! ------------------------------------------------------------------------------
    function boundary_edges(this, name) result(edges)
        !! Returns a copy of a named edge selection; missing names or node-only
        !! selections cause ERROR STOP.
        class(finite_element_mesh), intent(in) :: this
            !! Mesh containing the selection.
        character(len=*), intent(in) :: name
            !! Case-sensitive selection name.
        integer, allocatable, dimension(:,:) :: edges
            !! Selected Gmsh-ordered exterior edges.
        integer :: index
        index = find_selection(this, name)
        if (index == 0) error stop "unknown boundary"
        if (.not.allocated(this%boundaries(index)%edges)) &
            error stop "boundary has no edges"
        edges = this%boundaries(index)%edges
        call this%validate_edges(edges)
    end function

! ------------------------------------------------------------------------------
    subroutine validate_edges(this, edges)
        !! Checks that each distinct edge belongs to exactly one element.
        !! Invalid, interior, duplicate or nonconforming edges cause ERROR STOP.
        class(finite_element_mesh), intent(in) :: this
            !! Fully populated mesh.
        integer, intent(in), dimension(:,:) :: edges
            !! Exterior 2- or 3-node edges in Gmsh order.
        type(edge_record), allocatable, dimension(:) :: edge_index
        integer, allocatable, dimension(:) :: canonical
        logical, allocatable, dimension(:) :: seen
        integer :: i, slot
        call this%validate()
        call build_edge_index(this, edge_index)
        allocate(seen(size(edge_index)), source=.false.)
        if (size(edges,1) /= 2 .and. size(edges,1) /= 3) &
            error stop "unsupported boundary edge"
        if (any(edges < 1) .or. any(edges > size(this%coordinates,2))) &
            error stop "invalid boundary node"
        do i = 1, size(edges,2)
            if (edges(1,i) == edges(2,i)) error stop "repeated boundary node"
            if (size(edges,1) == 3) then
                if (edges(3,i) == edges(1,i) .or. &
                    edges(3,i) == edges(2,i)) &
                    error stop "repeated boundary node"
            end if
            canonical = canonical_edge(edges(:,i))
            slot = find_edge(edge_index, canonical)
            if (seen(slot)) error stop "duplicate boundary edge"
            seen(slot) = .true.
            if (edge_index(slot)%count /= 1) &
                error stop "edge is not an exterior boundary"
            if (size(edge_index(slot)%nodes) /= size(canonical)) &
                error stop "nonconforming boundary edge"
            if (any(edge_index(slot)%nodes /= canonical)) &
                error stop "nonconforming boundary edge"
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine build_edge_index(this, table)
        !! Indexes element edges by endpoints and rejects mismatched shared
        !! interpolation nodes. The mesh's element slots must be validated.
        class(finite_element_mesh), intent(in) :: this
            !! Populated mesh.
        type(edge_record), allocatable, intent(out), dimension(:) :: table
            !! Open-addressed edge index.
        integer, allocatable, dimension(:) :: nodes, edge, canonical
        integer :: total, e, k, j, slot
        total = 0
        do e = 1, size(this%elements)
            k = this%elements(e)%element%edge_count()
            if (k < 0) error stop "invalid element edge count"
            total = total+k
        end do
        allocate(table(2*total+1))
        do e = 1, size(this%elements)
            nodes = this%elements(e)%element%connectivity()
            do k = 1, this%elements(e)%element%edge_count()
                edge = this%elements(e)%element%edge_nodes(k)
                if (size(edge) < 2) error stop "invalid element edge"
                if (edge(1) == edge(2)) error stop "invalid element edge"
                do j = 1, size(edge)
                    if (.not.any(nodes == edge(j))) &
                        error stop "invalid element edge"
                    if (any(edge(1:j-1) == edge(j))) &
                        error stop "invalid element edge"
                end do
                canonical = canonical_edge(edge)
                slot = find_edge(table, canonical)
                if (table(slot)%count == 0) then
                    table(slot)%nodes = canonical
                else
                    if (size(table(slot)%nodes) /= size(canonical)) &
                        error stop "nonconforming mesh edge"
                    if (any(table(slot)%nodes /= canonical)) &
                        error stop "nonconforming mesh edge"
                end if
                table(slot)%count = table(slot)%count+1
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    function canonical_edge(nodes) result(canonical)
        !! Orients an edge by ascending endpoints and reverses interior nodes.
        integer, intent(in), dimension(:) :: nodes
            !! Edge endpoints followed by ordered interior nodes.
        integer, allocatable, dimension(:) :: canonical
            !! Canonically oriented edge.
        canonical = nodes
        if (nodes(1) > nodes(2)) then
            canonical(1:2) = nodes([2,1])
            if (size(nodes) > 2) canonical(3:) = nodes(size(nodes):3:-1)
        end if
    end function

! ------------------------------------------------------------------------------
    integer function find_edge(table, nodes) result(slot)
        !! Finds the slot matching endpoints or the next unoccupied slot.
        type(edge_record), intent(in), dimension(:) :: table
            !! Open-addressed edge index with at least one free slot.
        integer, intent(in), dimension(:) :: nodes
            !! Canonically oriented edge.
        integer(int64) :: hash
        hash = int(nodes(1),int64)*73856093_int64 + &
            int(nodes(2),int64)*19349663_int64
        slot = int(modulo(hash,int(size(table),int64)))+1
        do while (table(slot)%count /= 0)
            if (all(table(slot)%nodes(1:2) == nodes(1:2))) return
            slot = mod(slot,size(table))+1
        end do
    end function

! ------------------------------------------------------------------------------
    integer function find_selection(this, name) result(index)
        !! Finds a named selection or returns zero.
        class(finite_element_mesh), intent(in) :: this
            !! Mesh to search.
        character(len=*), intent(in) :: name
            !! Selection name.
        integer :: i
        index = 0
        if (.not.allocated(this%boundaries)) return
        do i = 1, size(this%boundaries)
            if (this%boundaries(i)%name == trim(name)) then
                index = i
                return
            end if
        end do
    end function

! ------------------------------------------------------------------------------
    integer function selection_slot(this, name) result(index)
        !! Returns or creates the slot for a named selection.
        class(finite_element_mesh), intent(inout) :: this
            !! Initialized mesh.
        character(len=*), intent(in) :: name
            !! Selection name.
        type(boundary_selection), allocatable, dimension(:) :: tmp
        index = find_selection(this, name)
        if (index /= 0) return
        if (.not.allocated(this%boundaries)) error stop "uninitialized mesh"
        index = size(this%boundaries)+1
        allocate(tmp(index))
        tmp(1:index-1) = this%boundaries
        tmp(index)%name = trim(name)
        call move_alloc(tmp, this%boundaries)
    end function
end module
