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
module electrostatics_gmsh
    !! ASCII Gmsh mesh import for the supported 2D finite elements.
    use iso_fortran_env, only : real64
    use electrostatics_mesh, only : finite_element_mesh
    use electrostatics_element_types, only : finite_element, triangle3, &
        triangle6, quadrilateral4, quadrilateral9
    implicit none
    private
    public :: gmsh_file

    type :: physical_name
        integer :: dimension = -1
        integer :: tag = 0
        character(len=:), allocatable :: name
    end type

    type :: curve_entity
        integer :: tag = 0
        integer, allocatable :: physical_tags(:)
    end type

    type :: gmsh_record
        integer :: element_type = 0
        integer :: physical_tag = 0
        integer :: entity_tag = 0
        integer :: nodes(9) = 0
    end type

    type :: gmsh_file
        !! Owns parsed Gmsh contents and converts them to a library mesh.
        private
        type(physical_name), allocatable :: names(:)
        type(curve_entity), allocatable :: curves(:)
        type(gmsh_record), allocatable :: records(:)
        real(real64), allocatable :: coordinates(:,:)
        integer :: record_count = 0
        integer :: format = 0
    contains
        procedure :: read => read_gmsh_file
        procedure :: import_mesh => import_gmsh_mesh
    end type
contains
    subroutine read_gmsh_file(this, filename)
        !! Reads an ASCII MSH 2.x or 4.1 file containing triangle/quad
        !! elements. Named one-dimensional physical groups become boundaries.
        class(gmsh_file), intent(inout) :: this
        character(len=*), intent(in) :: filename
        type(physical_name), allocatable :: names(:)
        type(physical_name), allocatable :: name_buffer(:)
        type(curve_entity), allocatable :: curves(:)
        type(gmsh_record), allocatable :: records(:)
        integer, allocatable :: node_ids(:), node_order(:)
        real(real64), allocatable :: xyz(:,:)
        character(len=4096) :: line
        real(real64) :: version
        integer :: unit, status, file_type, data_size, format, nnode
        integer :: nrecord, nphysical, ncurves, i, j, index
        character(len=4096) :: name_line
        logical :: have_nodes, have_elements, found_format
        open(newunit=unit, file=trim(filename), status="old", &
            action="read", iostat=status)
        if (status /= 0) error stop "Gmsh I/O failure"

        found_format = .false.
        do
            read(unit, '(a)', iostat=status) line
            if (status /= 0) exit
            if (trim(adjustl(line)) == "$MeshFormat") then
                found_format = .true.
                exit
            end if
        end do
        if (.not.found_format) error stop "invalid Gmsh mesh format"
        read(unit, '(a)', iostat=status) line
        if (status /= 0) error stop "invalid Gmsh mesh format"
        read(line, *, iostat=status) version, file_type, data_size
        if (status /= 0 .or. file_type /= 0) &
            error stop "unsupported Gmsh file format"
        if (version >= 2.0d0 .and. version < 3.0d0) then
            format = 2
        else if (version >= 4.1d0 .and. version < 4.2d0) then
            format = 4
        else
            error stop "unsupported Gmsh version"
        end if
        read(unit, '(a)', iostat=status) line
        if (status /= 0 .or. trim(adjustl(line)) /= "$EndMeshFormat") &
            error stop "invalid Gmsh mesh format"

        allocate(names(0), curves(0))
        ncurves = 0
        have_nodes = .false.
        have_elements = .false.
        nrecord = 0
        do
            read(unit, '(a)', iostat=status) line
            if (status /= 0) exit
            select case (trim(adjustl(line)))
            case ("$PhysicalNames")
                read(unit, *, iostat=status) nphysical
                if (status /= 0 .or. nphysical < 0) &
                    error stop "invalid Gmsh physical names"
                allocate(name_buffer(nphysical))
                do i = 1, nphysical
                    read(unit, '(a)', iostat=status) line
                    if (status /= 0) error stop "invalid Gmsh physical names"
                    name_line = line
                    read(name_line, *, iostat=status) name_buffer(i)%dimension, &
                        name_buffer(i)%tag, line
                    if (status /= 0) error stop "invalid Gmsh physical names"
                    name_buffer(i)%name = trim(adjustl(line))
                end do
                call move_alloc(name_buffer, names)
            case ("$Entities")
                if (format /= 4) error stop "invalid Gmsh entities section"
                call read_entities(unit, curves, ncurves)
            case ("$Nodes")
                if (have_nodes) error stop "duplicate Gmsh nodes section"
                if (format == 2) then
                    read(unit, *, iostat=status) nnode
                    if (status /= 0 .or. nnode <= 0) &
                        error stop "invalid Gmsh nodes"
                    allocate(node_ids(nnode), xyz(3,nnode))
                    do i = 1, nnode
                        read(unit, '(a)', iostat=status) line
                        if (status /= 0) error stop "invalid Gmsh nodes"
                        read(line, *, iostat=status) node_ids(i), xyz(:,i)
                        if (status /= 0) error stop "invalid Gmsh nodes"
                    end do
                else
                    call read_nodes_v4(unit, node_ids, xyz, nnode)
                end if
                have_nodes = .true.
            case ("$Elements")
                if (have_elements) &
                    error stop "duplicate Gmsh elements section"
                if (format == 2) then
                    call read_elements_v2(unit, records, nrecord)
                else
                    call read_elements_v4(unit, records, nrecord)
                end if
                have_elements = .true.
            end select
        end do
        close(unit)
        if (.not.have_nodes .or. .not.have_elements) &
            error stop "incomplete Gmsh mesh"
        if (nrecord == 0) error stop "Gmsh mesh has no supported elements"

        allocate(node_order(nnode))
        node_order = [(i, i=1,nnode)]
        call sort_nodes(node_ids, node_order, 1, nnode)
        do i = 2, nnode
            if (node_ids(i) == node_ids(i-1)) &
                error stop "duplicate Gmsh node tag"
        end do
        if (any(node_ids < 1)) error stop "invalid Gmsh node tag"
        do i = 1, nrecord
            do j = 1, gmsh_node_count(records(i)%element_type)
                index = find_node(node_ids, node_order, records(i)%nodes(j))
                if (index == 0) error stop "unknown Gmsh node tag"
                records(i)%nodes(j) = node_order(index)
            end do
        end do
        this%coordinates = xyz
        this%records = records(1:nrecord)
        this%record_count = nrecord
        this%format = format
        this%names = names
        this%curves = curves
    end subroutine

    subroutine import_gmsh_mesh(this, mesh)
        !! Converts the parsed file into a finite-element mesh.
        class(gmsh_file), intent(in) :: this
        type(finite_element_mesh), intent(out) :: mesh
        integer :: i, element_index, element_count
        if (.not.allocated(this%coordinates) .or. &
            .not.allocated(this%records)) error stop "uninitialized Gmsh file"
        element_count = count_surface_records(this%records, this%record_count)
        if (all(this%coordinates(3,:) == 0.0d0)) then
            call mesh%initialize(this%coordinates(1:2,:), element_count)
        else
            call mesh%initialize(this%coordinates, element_count)
        end if
        element_index = 0
        do i = 1, this%record_count
            if (gmsh_element_dimension(this%records(i)%element_type) /= 2) cycle
            element_index = element_index+1
            call assign_gmsh_element(mesh, element_index, this%records(i))
        end do
        call define_physical_boundaries(mesh, this%names, this%curves, &
            this%records, this%record_count, this%format)
        call mesh%validate()
    end subroutine

    subroutine read_entities(unit, curves, ncurves)
        integer, intent(in) :: unit
        type(curve_entity), allocatable, intent(out) :: curves(:)
        integer, intent(out) :: ncurves
        character(len=4096) :: line
        real(real64) :: bounds(6), point(3)
        integer :: counts(4), status, dimension, tag, nphysical, i, j
        integer, allocatable :: physical(:)
        read(unit, *, iostat=status) counts
        if (status /= 0 .or. any(counts < 0)) &
            error stop "invalid Gmsh entities"
        ncurves = counts(2)
        allocate(curves(ncurves))
        do dimension = 0, 3
            do i = 1, counts(dimension+1)
                read(unit, '(a)', iostat=status) line
                if (status /= 0) error stop "invalid Gmsh entities"
                if (dimension == 0) then
                    read(line, *, iostat=status) tag, point, nphysical
                else
                    read(line, *, iostat=status) tag, bounds, nphysical
                end if
                if (status /= 0 .or. nphysical < 0) &
                    error stop "invalid Gmsh entities"
                allocate(physical(nphysical))
                if (dimension == 0) then
                    read(line, *, iostat=status) tag, point, nphysical, physical
                else
                    read(line, *, iostat=status) tag, bounds, nphysical, physical
                end if
                if (status /= 0) error stop "invalid Gmsh entities"
                if (dimension == 1) then
                    curves(i)%tag = tag
                    curves(i)%physical_tags = physical
                end if
                deallocate(physical)
            end do
        end do
    end subroutine

    subroutine read_nodes_v4(unit, node_ids, xyz, nnode)
        integer, intent(in) :: unit
        integer, allocatable, intent(out) :: node_ids(:)
        real(real64), allocatable, intent(out) :: xyz(:,:)
        integer, intent(out) :: nnode
        character(len=4096) :: line
        real(real64) :: coordinates(3)
        integer :: blocks, minimum_tag, maximum_tag, entity_dim
        integer :: entity_tag, parametric, block_nodes, status, i, j, k
        read(unit, *, iostat=status) blocks, nnode, minimum_tag, maximum_tag
        if (status /= 0 .or. blocks <= 0 .or. nnode <= 0) &
            error stop "invalid Gmsh nodes"
        allocate(node_ids(nnode), xyz(3,nnode))
        k = 0
        do i = 1, blocks
            read(unit, *, iostat=status) entity_dim, entity_tag, parametric, &
                block_nodes
            if (status /= 0 .or. entity_dim < 0 .or. entity_dim > 3 .or. &
                block_nodes < 0) error stop "invalid Gmsh nodes"
            do j = 1, block_nodes
                if (k >= nnode) error stop "invalid Gmsh nodes"
                k = k+1
                read(unit, '(a)', iostat=status) line
                if (status /= 0) error stop "invalid Gmsh nodes"
                read(line, *, iostat=status) node_ids(k)
                if (status /= 0) error stop "invalid Gmsh nodes"
            end do
            do j = 1, block_nodes
                read(unit, '(a)', iostat=status) line
                if (status /= 0) error stop "invalid Gmsh nodes"
                read(line, *, iostat=status) coordinates
                if (status /= 0) error stop "invalid Gmsh nodes"
                xyz(:,k-block_nodes+j) = coordinates
            end do
            if (parametric /= 0 .and. (entity_dim < 1 .or. entity_dim > 3)) &
                error stop "invalid Gmsh nodes"
        end do
        if (k /= nnode) error stop "invalid Gmsh nodes"
    end subroutine

    subroutine read_elements_v2(unit, records, nrecord)
        integer, intent(in) :: unit
        type(gmsh_record), allocatable, intent(out) :: records(:)
        integer, intent(out) :: nrecord
        character(len=4096) :: line
        integer, allocatable :: tags(:)
        integer :: total, status, element_id, element_type, tag_count
        integer :: node_count, dimension, i
        integer :: values(9)
        read(unit, *, iostat=status) total
        if (status /= 0 .or. total <= 0) error stop "invalid Gmsh elements"
        allocate(records(total))
        nrecord = 0
        do i = 1, total
            read(unit, '(a)', iostat=status) line
            if (status /= 0) error stop "invalid Gmsh elements"
            read(line, *, iostat=status) element_id, element_type, tag_count
            if (status /= 0 .or. tag_count < 0) &
                error stop "invalid Gmsh elements"
            dimension = gmsh_element_dimension(element_type)
            if (dimension < 0) error stop "unsupported Gmsh element type"
            if (dimension == 3) error stop "unsupported Gmsh volume element"
            if (dimension /= 1 .and. dimension /= 2) cycle
            node_count = gmsh_node_count(element_type)
            if (node_count == 0) then
                if (dimension == 1) &
                    error stop "unsupported Gmsh boundary element"
                error stop "unsupported Gmsh surface element"
            end if
            allocate(tags(tag_count))
            read(line, *, iostat=status) element_id, element_type, tag_count, &
                tags, values(1:node_count)
            if (status /= 0) error stop "invalid Gmsh elements"
            nrecord = nrecord+1
            records(nrecord)%element_type = element_type
            records(nrecord)%nodes(1:node_count) = values(1:node_count)
            if (tag_count > 0) records(nrecord)%physical_tag = tags(1)
            deallocate(tags)
        end do
    end subroutine

    subroutine read_elements_v4(unit, records, nrecord)
        integer, intent(in) :: unit
        type(gmsh_record), allocatable, intent(out) :: records(:)
        integer, intent(out) :: nrecord
        character(len=4096) :: line
        integer :: blocks, total, minimum_tag, maximum_tag, entity_dim
        integer :: entity_tag, element_type, block_elements, status
        integer :: element_id, node_count, dimension, i, j, k
        integer :: values(9)
        read(unit, *, iostat=status) blocks, total, minimum_tag, maximum_tag
        if (status /= 0 .or. blocks <= 0 .or. total <= 0) &
            error stop "invalid Gmsh elements"
        allocate(records(total))
        nrecord = 0
        k = 0
        do i = 1, blocks
            read(unit, *, iostat=status) entity_dim, entity_tag, element_type, &
                block_elements
            if (status /= 0 .or. block_elements < 0) &
                error stop "invalid Gmsh elements"
            dimension = gmsh_element_dimension(element_type)
            node_count = gmsh_node_count(element_type)
            if (dimension < 0) &
                error stop "unsupported Gmsh element type"
            if (entity_dim == 1) then
                if (dimension /= 1 .or. node_count == 0) &
                    error stop "unsupported Gmsh boundary element"
            else if (entity_dim == 2) then
                if (dimension /= 2 .or. node_count == 0) &
                    error stop "unsupported Gmsh surface element"
            else if (entity_dim == 3 .and. block_elements > 0) then
                error stop "unsupported Gmsh volume element"
            end if
            do j = 1, block_elements
                read(unit, '(a)', iostat=status) line
                if (status /= 0) error stop "invalid Gmsh elements"
                k = k+1
                if (k > total) error stop "invalid Gmsh elements"
                if (entity_dim /= 1 .and. entity_dim /= 2) cycle
                if (dimension /= entity_dim .or. node_count == 0) cycle
                read(line, *, iostat=status) element_id, values(1:node_count)
                if (status /= 0) error stop "invalid Gmsh elements"
                nrecord = nrecord+1
                records(nrecord)%element_type = element_type
                records(nrecord)%entity_tag = entity_tag
                records(nrecord)%nodes(1:node_count) = values(1:node_count)
            end do
        end do
        if (k /= total) error stop "invalid Gmsh elements"
    end subroutine

    subroutine define_physical_boundaries(mesh, names, curves, records, &
        nrecord, format)
        type(finite_element_mesh), intent(inout) :: mesh
        type(physical_name), intent(in) :: names(:)
        type(curve_entity), intent(in) :: curves(:)
        type(gmsh_record), intent(in) :: records(:)
        integer, intent(in) :: nrecord, format
        integer, allocatable :: edges(:,:)
        integer :: group, i, j, count, edge_nodes, prior
        do group = 1, size(names)
            if (names(group)%dimension /= 1) cycle
            do prior = 1, group-1
                if (names(prior)%dimension == 1 .and. &
                    names(prior)%name == names(group)%name) &
                    error stop "duplicate Gmsh physical name"
            end do
            count = 0
            do i = 1, nrecord
                if (gmsh_element_dimension(records(i)%element_type) /= 1) cycle
                if (.not.record_in_group(records(i), names(group)%tag, &
                    curves, format)) cycle
                count = count+1
            end do
            if (count == 0) cycle
            edge_nodes = 0
            do i = 1, nrecord
                if (gmsh_element_dimension(records(i)%element_type) /= 1) cycle
                if (.not.record_in_group(records(i), names(group)%tag, &
                    curves, format)) cycle
                if (edge_nodes == 0) then
                    edge_nodes = gmsh_node_count(records(i)%element_type)
                else if (edge_nodes /= gmsh_node_count(records(i)%element_type)) then
                    error stop "mixed-order Gmsh boundary group"
                end if
            end do
            allocate(edges(edge_nodes,count))
            j = 0
            do i = 1, nrecord
                if (gmsh_element_dimension(records(i)%element_type) /= 1) cycle
                if (.not.record_in_group(records(i), names(group)%tag, &
                    curves, format)) cycle
                j = j+1
                edges(:,j) = records(i)%nodes(1:edge_nodes)
            end do
            call mesh%define_boundary(names(group)%name, edges)
            deallocate(edges)
        end do
    end subroutine

    logical function record_in_group(record, physical_tag, curves, format)
        type(gmsh_record), intent(in) :: record
        integer, intent(in) :: physical_tag, format
        type(curve_entity), intent(in) :: curves(:)
        integer :: index
        record_in_group = .false.
        if (format == 2) then
            record_in_group = record%physical_tag == physical_tag
        else
            index = find_curve(curves, record%entity_tag)
            if (index /= 0) then
                record_in_group = any(curves(index)%physical_tags == physical_tag)
            end if
        end if
    end function

    integer function find_curve(curves, tag) result(index)
        type(curve_entity), intent(in) :: curves(:)
        integer, intent(in) :: tag
        integer :: i
        index = 0
        do i = 1, size(curves)
            if (curves(i)%tag == tag) then
                index = i
                return
            end if
        end do
    end function

    subroutine assign_gmsh_element(mesh, index, record)
        type(finite_element_mesh), intent(inout) :: mesh
        integer, intent(in) :: index
        type(gmsh_record), intent(in) :: record
        class(finite_element), allocatable :: element
        integer :: n
        n = gmsh_node_count(record%element_type)
        select case (record%element_type)
        case (2)
            allocate(triangle3 :: element)
        case (3)
            allocate(quadrilateral4 :: element)
        case (9)
            allocate(triangle6 :: element)
        case (10)
            allocate(quadrilateral9 :: element)
        case default
            error stop "unsupported Gmsh surface element"
        end select
        call element%initialize(record%nodes(1:n))
        call mesh%assign_element(index, element)
    end subroutine

    integer function count_surface_records(records, nrecord) result(count)
        type(gmsh_record), intent(in) :: records(:)
        integer, intent(in) :: nrecord
        integer :: i
        count = 0
        do i = 1, nrecord
            if (gmsh_element_dimension(records(i)%element_type) == 2) &
                count = count+1
        end do
        if (count == 0) error stop "Gmsh mesh has no supported elements"
    end function

    integer function gmsh_element_dimension(element_type) result(dimension)
        integer, intent(in) :: element_type
        select case (element_type)
        case (1, 8, 26:28)
            dimension = 1
        case (2, 3, 9, 10, 16, 20:25, 32:39)
            dimension = 2
        case (4:7, 11:14, 17:19, 29:31)
            dimension = 3
        case (15)
            dimension = 0
        case default
            dimension = -1
        end select
    end function

    integer function gmsh_node_count(element_type) result(count)
        integer, intent(in) :: element_type
        select case (element_type)
        case (1)
            count = 2
        case (2)
            count = 3
        case (9)
            count = 6
        case (3)
            count = 4
        case (10)
            count = 9
        case (8)
            count = 3
        case default
            count = 0
        end select
    end function

    recursive subroutine sort_nodes(ids, order, first, last)
        integer, intent(inout) :: ids(:), order(:)
        integer, intent(in) :: first, last
        integer :: left, right, pivot, temporary
        if (first >= last) return
        pivot = ids((first+last)/2)
        left = first
        right = last
        do
            do while (ids(left) < pivot)
                left = left+1
            end do
            do while (ids(right) > pivot)
                right = right-1
            end do
            if (left > right) exit
            temporary = ids(left)
            ids(left) = ids(right)
            ids(right) = temporary
            temporary = order(left)
            order(left) = order(right)
            order(right) = temporary
            left = left+1
            right = right-1
            if (left > right) exit
        end do
        if (first < right) call sort_nodes(ids, order, first, right)
        if (left < last) call sort_nodes(ids, order, left, last)
    end subroutine

    integer function find_node(sorted_ids, order, tag) result(index)
        integer, intent(in) :: sorted_ids(:), order(:), tag
        integer :: low, high, middle
        low = 1
        high = size(sorted_ids)
        index = 0
        do while (low <= high)
            middle = (low+high)/2
            if (sorted_ids(middle) == tag) then
                index = middle
                return
            else if (sorted_ids(middle) < tag) then
                low = middle+1
            else
                high = middle-1
            end if
        end do
    end function
end module
