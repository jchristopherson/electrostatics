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
        !! Receives the parsed contents. Previous contents are replaced on
        !! success; invalid input stops the program with error stop.
        character(len=*), intent(in) :: filename
        !! Path to an ASCII MSH 2.x or 4.1 file. The file must exist; binary
        !! files are rejected.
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

        ! $MeshFormat can follow other sections, so scan forward for it.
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
        ! file_type 0 is ASCII; binary files (1) are not supported.
        if (status /= 0 .or. file_type /= 0) &
            error stop "unsupported Gmsh file format"
        ! MSH 2.x and 4.1 have different section layouts, so the rest of the
        ! parser branches on format.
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

        ! Sections may appear in any order; each is handled by its own reader.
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
                    ! Fields are dimension, tag, then the name. The name may be
                    ! quoted and contain spaces, so it is read as the last field.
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

        ! Element records store node tags, but the mesh needs row indices into
        ! xyz. Sort the tags so each lookup is a binary search, and keep the
        ! original row of each tag in node_order.
        allocate(node_order(nnode))
        node_order = [(i, i=1,nnode)]
        call sort_nodes(node_ids, node_order, 1, nnode)
        ! Sorting makes duplicate tags adjacent, so one pass finds them.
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
        !! Parsed file previously populated by read. Coordinates and elements
        !! must be present; otherwise the routine stops with error stop.
        type(finite_element_mesh), intent(out) :: mesh
        !! Receives the surface elements and the named boundaries. Coordinates
        !! are reduced to x and y when every z value is zero. The mesh is
        !! validated before return.
        integer :: i, element_index, element_count
        if (.not.allocated(this%coordinates) .or. &
            .not.allocated(this%records)) error stop "uninitialized Gmsh file"
        element_count = count_surface_records(this%records, this%record_count)
        ! A zero z-column means a planar mesh, so only x and y are passed on.
        if (all(this%coordinates(3,:) == 0.0d0)) then
            call mesh%initialize(this%coordinates(1:2,:), element_count)
        else
            call mesh%initialize(this%coordinates, element_count)
        end if
        ! Mesh elements are numbered over surface records only.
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
        !! Reads the $Entities section of an MSH 4.1 file and keeps the tag and
        !! physical group tags of each curve. Point, surface, and volume entries
        !! are parsed and discarded. Malformed input stops with error stop.
        integer, intent(in) :: unit
        !! Unit open on the Gmsh file, positioned just after the $Entities
        !! keyword. Point, surface, and volume entries are read and discarded.
        type(curve_entity), allocatable, intent(out) :: curves(:)
        !! Curve entities in file order, each with its entity tag and physical
        !! group tags. Allocated on return to size ncurves.
        integer, intent(out) :: ncurves
        !! Number of curve entities declared in the section header.
        character(len=4096) :: line
        real(real64) :: bounds(6), point(3)
        integer :: counts(4), status, dimension, tag, nphysical, i, j
        integer, allocatable :: physical(:)
        ! counts holds the number of entities for points, curves, surfaces,
        ! and volumes, in that order.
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
                ! The line is read twice: the first pass finds how many physical
                ! tags follow, and the second reads them into an array of that size.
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
        !! Reads the $Nodes section of an MSH 4.1 file into node tags and
        !! coordinates. Stops with error stop when the block or node counts
        !! disagree with the header.
        integer, intent(in) :: unit
        !! Unit open on the Gmsh file, positioned just after the $Nodes
        !! keyword.
        integer, allocatable, intent(out) :: node_ids(:)
        !! Node tags in file order. Allocated on return to size nnode.
        real(real64), allocatable, intent(out) :: xyz(:,:)
        !! Node coordinates as (x, y, z), one column per node in the same
        !! order as node_ids. Allocated on return to size (3, nnode).
        integer, intent(out) :: nnode
        !! Total node count. Set from the section header and checked against
        !! the number of nodes actually read.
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
            ! Each block lists all its node tags first, then their coordinates.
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
                ! k is the running node count, so k-block_nodes+j is this node's column.
                xyz(:,k-block_nodes+j) = coordinates
            end do
            if (parametric /= 0 .and. (entity_dim < 1 .or. entity_dim > 3)) &
                error stop "invalid Gmsh nodes"
        end do
        if (k /= nnode) error stop "invalid Gmsh nodes"
    end subroutine

    subroutine read_elements_v2(unit, records, nrecord)
        !! Reads the $Elements section of an MSH 2.x file and keeps line and
        !! surface elements. Malformed input, volume elements, and unsupported
        !! element types stop with error stop.
        integer, intent(in) :: unit
        !! Unit open on the Gmsh file, positioned just after the $Elements
        !! keyword.
        type(gmsh_record), allocatable, intent(out) :: records(:)
        !! Supported line and surface elements in file order, holding node
        !! tags and the first physical tag. Allocated to the declared element
        !! count; only the first nrecord entries are valid.
        integer, intent(out) :: nrecord
        !! Number of entries of records that were filled. Point elements are
        !! skipped; volume elements stop with error stop.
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
            ! Points are skipped; only line and surface elements are kept.
            if (dimension /= 1 .and. dimension /= 2) cycle
            node_count = gmsh_node_count(element_type)
            if (node_count == 0) then
                if (dimension == 1) &
                    error stop "unsupported Gmsh boundary element"
                error stop "unsupported Gmsh surface element"
            end if
            ! The tag count varies per element; the first tag is the physical group.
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
        !! Reads the $Elements section of an MSH 4.1 file and keeps line and
        !! surface elements. Malformed input, volume elements, unsupported
        !! element types, or a total that disagrees with the header stop with
        !! error stop.
        integer, intent(in) :: unit
        !! Unit open on the Gmsh file, positioned just after the $Elements
        !! keyword.
        type(gmsh_record), allocatable, intent(out) :: records(:)
        !! Supported line and surface elements in file order, holding node
        !! tags and the entity tag. Allocated to the declared element count;
        !! only the first nrecord entries are valid.
        integer, intent(out) :: nrecord
        !! Number of entries of records that were filled. Elements on point
        !! entities are skipped; volume elements stop with error stop.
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
                ! Every element counts toward the total, including skipped ones.
                if (k > total) error stop "invalid Gmsh elements"
                if (entity_dim /= 1 .and. entity_dim /= 2) cycle
                if (dimension /= entity_dim .or. node_count == 0) cycle
                read(line, *, iostat=status) element_id, values(1:node_count)
                if (status /= 0) error stop "invalid Gmsh elements"
                nrecord = nrecord+1
                records(nrecord)%element_type = element_type
                ! MSH 4.1 elements carry no physical tag. The entity tag is kept
                ! and resolved through the curves table later.
                records(nrecord)%entity_tag = entity_tag
                records(nrecord)%nodes(1:node_count) = values(1:node_count)
            end do
        end do
        if (k /= total) error stop "invalid Gmsh elements"
    end subroutine

    subroutine define_physical_boundaries(mesh, names, curves, records, &
        nrecord, format)
        !! Defines one mesh boundary for each named one-dimensional physical
        !! group that has at least one edge. Duplicate boundary names and edge
        !! groups with mixed node counts stop with error stop.
        type(finite_element_mesh), intent(inout) :: mesh
        !! Mesh that receives one boundary per named one-dimensional physical
        !! group.
        type(physical_name), intent(in) :: names(:)
        !! Physical name table from the file. Only entries with dimension 1
        !! define boundaries; duplicate boundary names stop with error stop.
        type(curve_entity), intent(in) :: curves(:)
        !! Curve entities used to resolve physical tags for MSH 4.1 input.
        !! Not used for MSH 2.x input.
        type(gmsh_record), intent(in) :: records(:)
        !! Parsed element records. Only the first nrecord entries are scanned.
        integer, intent(in) :: nrecord
        !! Number of valid entries in records.
        integer, intent(in) :: format
        !! Gmsh format version: 2 for MSH 2.x, 4 for MSH 4.1.
        integer, allocatable :: edges(:,:)
        integer :: group, i, j, count, edge_nodes, prior
        do group = 1, size(names)
            if (names(group)%dimension /= 1) cycle
            do prior = 1, group-1
                if (names(prior)%dimension == 1 .and. &
                    names(prior)%name == names(group)%name) &
                    error stop "duplicate Gmsh physical name"
            end do
            ! Two passes: count matching edges to size the array, then fill it.
            count = 0
            do i = 1, nrecord
                if (gmsh_element_dimension(records(i)%element_type) /= 1) cycle
                if (.not.record_in_group(records(i), names(group)%tag, &
                    curves, format)) cycle
                count = count+1
            end do
            if (count == 0) cycle
            ! The group is stored as one array, so all its edges need the same
            ! node count.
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
        !! Returns .true. when a line element belongs to the physical group.
        !! MSH 2.x matches the element's physical tag directly. MSH 4.1 finds
        !! the element's curve by entity tag and checks that curve's physical
        !! tags. Returns .false. when the entity is not found.
        type(gmsh_record), intent(in) :: record
        !! Element record to test. Its physical tag (MSH 2.x) or entity tag
        !! (MSH 4.1) is used for the match.
        integer, intent(in) :: physical_tag
        !! Physical group tag to match.
        integer, intent(in) :: format
        !! Gmsh format version: 2 for MSH 2.x, 4 for MSH 4.1.
        type(curve_entity), intent(in) :: curves(:)
        !! Curve entities used to resolve the entity tag for MSH 4.1 input.
        !! Not used for MSH 2.x input.
        integer :: index
        record_in_group = .false.
        if (format == 2) then
            record_in_group = record%physical_tag == physical_tag
        else
            ! MSH 4.1: follow the entity tag to its curve, then check that
            ! curve's physical tags.
            index = find_curve(curves, record%entity_tag)
            if (index /= 0) then
                record_in_group = any(curves(index)%physical_tags == physical_tag)
            end if
        end if
    end function

    integer function find_curve(curves, tag) result(index)
        !! Returns the position of the curve entity whose tag matches, or 0 if
        !! no entry matches.
        type(curve_entity), intent(in) :: curves(:)
        !! Curve entities to search.
        integer, intent(in) :: tag
        !! Entity tag to locate. The result is its position in curves, or 0
        !! when no entry matches.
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
        !! Creates the library element for a surface Gmsh record and stores it
        !! at the given position in the mesh. Unsupported surface types stop
        !! with error stop.
        type(finite_element_mesh), intent(inout) :: mesh
        !! Mesh that receives the element. Must already be initialized with
        !! its nodes and element count.
        integer, intent(in) :: index
        !! Element position in mesh, from 1 to the mesh element count.
        type(gmsh_record), intent(in) :: record
        !! Surface element with node indices already mapped to mesh nodes.
        !! Unsupported element types stop with error stop.
        class(finite_element), allocatable :: element
        integer :: n
        n = gmsh_node_count(record%element_type)
        ! Map Gmsh codes to library types: 2 and 9 are triangles, 3 and 10 are
        ! quadrilaterals.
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
        !! Counts the two-dimensional elements among the first nrecord records.
        !! Stops with error stop when there are none.
        type(gmsh_record), intent(in) :: records(:)
        !! Parsed element records to scan.
        integer, intent(in) :: nrecord
        !! Number of valid entries in records. The routine stops with error
        !! stop when no surface elements are found.
        integer :: i
        count = 0
        do i = 1, nrecord
            if (gmsh_element_dimension(records(i)%element_type) == 2) &
                count = count+1
        end do
        if (count == 0) error stop "Gmsh mesh has no supported elements"
    end function

    integer function gmsh_element_dimension(element_type) result(dimension)
        !! Returns the topological dimension of a Gmsh element type: 0 for a
        !! point, 1 for a line, 2 for a surface, 3 for a volume, or -1 for an
        !! unrecognized code.
        integer, intent(in) :: element_type
        !! Gmsh element type code (MSH numbering). The result is 0 for points,
        !! 1 for lines, 2 for surfaces, 3 for volumes, or -1 for unknown codes.
        ! Codes follow Gmsh's MSH numbering, grouped by topological dimension.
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
        !! Returns the number of nodes in a supported line or surface element
        !! type, or 0 for all other types.
        integer, intent(in) :: element_type
        !! Gmsh element type code (MSH numbering). The result is the node count
        !! for supported line and surface types, or 0 for all other codes.
        ! Node counts for the supported line and surface types; others return 0.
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
        !! Sorts ids(first:last) in ascending order with a recursive quicksort.
        !! The same swaps are applied to order so the two arrays stay paired.
        integer, intent(inout) :: ids(:)
        !! Node tags to sort in ascending order. Reordered in place.
        integer, intent(inout) :: order(:)
        !! Companion array moved alongside ids, so each entry still identifies
        !! the original position of its tag. Must be the same size as ids.
        integer, intent(in) :: first
        !! First index of the inclusive range to sort.
        integer, intent(in) :: last
        !! Last index of the inclusive range to sort.
        integer :: left, right, pivot, temporary
        if (first >= last) return
        ! Hoare partition: move values below the pivot to the left and values
        ! above it to the right, then recurse on each side.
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
        !! Binary-searches sorted_ids for tag and returns its position, or 0 if
        !! the tag is absent.
        integer, intent(in) :: sorted_ids(:)
        !! Node tags sorted in ascending order, as produced by sort_nodes.
        integer, intent(in) :: order(:)
        !! Not referenced by the search. The caller maps the returned position
        !! through this array.
        integer, intent(in) :: tag
        !! Node tag to locate. The result is its position in sorted_ids, or 0
        !! when no entry matches.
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
