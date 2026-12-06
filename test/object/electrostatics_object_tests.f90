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
module custom_element_test
    use iso_fortran_env, only : real64
    use electrostatics, only : triangle3
    implicit none
    type, extends(triangle3) :: doubled_triangle
    contains
        procedure :: matrices => doubled_matrices
    end type
contains
    subroutine doubled_matrices(this, xy, permittivity, charge, stiffness, load)
        class(doubled_triangle), intent(in) :: this
        real(real64), intent(in) :: xy(:,:)
        real(real64), intent(in) :: permittivity
        real(real64), intent(in) :: charge
        real(real64), intent(out) :: stiffness(:,:)
        real(real64), intent(out) :: load(:)
        call this%triangle3%matrices(xy, permittivity, charge, stiffness, load)
        stiffness = 2.0d0*stiffness
    end subroutine
end module

program electrostatics_object_tests
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use electrostatics, only : finite_element_mesh, quadrilateral4, &
        quadrilateral9, triangle3, triangle6, &
        boundary_condition_set, potential_condition, &
        surface_charge_condition, normal_displacement_condition, &
        solve_static, recover_electric_field, solution_writer, vtu_writer, &
        csv_writer
    use custom_element_test, only : doubled_triangle
    implicit none
    type(finite_element_mesh) :: mesh
    type(quadrilateral4) :: quad
    type(triangle3) :: triangle
    type(triangle6) :: quadratic
    type(doubled_triangle) :: custom
    type(boundary_condition_set) :: conditions
    type(potential_condition) :: potential_bc
    type(surface_charge_condition) :: charge_bc
    type(normal_displacement_condition) :: displacement_bc
    class(solution_writer), allocatable :: writer
    real(real64) :: xy(2,6), phi(6), baseline(6), field(2,6)
    real(real64) :: k(3,3), k0(3,3), f(3)
    real(real64) :: v(5)
    integer :: edges(2,1), unit, status, i, node, clock, attempt
    integer :: vals(4)
    integer, allocatable :: selected(:)
    character(len=256) :: mode, path, line
    logical :: exists

    xy = reshape([0.0d0,0.0d0, 1.0d0,0.0d0, 2.0d0,0.0d0, &
        0.0d0,1.0d0, 1.0d0,1.0d0, 2.0d0,1.0d0], [2,6])
    call mesh%initialize(xy, 3)
    call quad%initialize([1,2,5,4])
    call triangle%initialize([2,3,6])
    call mesh%assign_element(1, quad)
    call mesh%assign_element(2, triangle)
    call triangle%initialize([2,6,5])
    call mesh%assign_element(3, triangle)
    edges(:,1) = [3,6]
    call get_command_argument(1, mode)
    select case (mode)
    case ("interior")
        call mesh%define_boundary("invalid", reshape([2,5], [2,1]))
        error stop "interior edge accepted"
    case ("duplicate")
        call mesh%define_boundary("invalid", reshape([3,6,6,3], [2,2]))
        error stop "duplicate edge accepted"
    case ("missing")
        selected = mesh%boundary_nodes("missing")
        error stop "missing selection accepted"
    case ("unassigned")
        call mesh%initialize(xy, 1)
        call mesh%validate()
        error stop "unassigned element accepted"
    case ("nonconforming")
        call quadratic%initialize([2,3,6,1,4,5])
        call mesh%assign_element(2, quadratic)
        call mesh%validate()
        error stop "nonconforming mesh accepted"
    case ("csv-dimensions")
        allocate(csv_writer :: writer)
        phi = 0.0d0
        call writer%write(".", mesh, phi, field(1:1,:))
        error stop "invalid CSV dimensions accepted"
    case ("csv-nonfinite")
        allocate(csv_writer :: writer)
        phi = 0.0d0
        phi(1) = ieee_value(0.0d0, ieee_quiet_nan)
        call writer%write(".", mesh, phi)
        error stop "nonfinite CSV data accepted"
    case ("csv-io")
        allocate(csv_writer :: writer)
        phi = 0.0d0
        call writer%write(".", mesh, phi)
        error stop "invalid CSV path accepted"
    case ("conflict")
        call potential_bc%on_nodes([1], 0.0d0)
        call conditions%add(potential_bc)
        call potential_bc%on_nodes([1], 1.0d0)
        call conditions%add(potential_bc)
        call solve_static(mesh, [1.0d0,1.0d0,1.0d0], &
            [0.0d0,0.0d0,0.0d0], conditions, phi)
        error stop "conflicting conditions accepted"
    case ("node-only-flux")
        call mesh%define_node_set("left", [1,4])
        call potential_bc%on_nodes([1,4], 0.0d0)
        call conditions%add(potential_bc)
        call charge_bc%on_boundary("left", 1.0d0)
        call conditions%add(charge_bc)
        call solve_static(mesh, [1.0d0,1.0d0,1.0d0], &
            [0.0d0,0.0d0,0.0d0], conditions, phi)
        error stop "node-only edge selection accepted"
    end select
    call mesh%define_boundary("right", edges)
    selected = mesh%boundary_nodes("right")
    call check(size(selected) == 2, "boundary node count")
    call check(all(selected == [3,6]), "boundary node selection")
    call mesh%define_node_set("left", [1,4])
    call potential_bc%on_boundary("left", 0.0d0)
    call conditions%add(potential_bc)
    call potential_bc%on_nodes([1], 99.0d0)
    call charge_bc%on_boundary("right", 1.0d0)
    call conditions%add(charge_bc)
    call solve_static(mesh, [1.0d0,1.0d0,1.0d0], &
        [0.0d0,0.0d0,0.0d0], conditions, phi)
    call check(maxval(abs(phi-xy(1,:))) < 1.0d-10, "mixed flux solve")
    call recover_electric_field(mesh, phi, field)
    call check(maxval(abs(field(1,:)+1.0d0)) < 1.0d-10 .and. &
        maxval(abs(field(2,:))) < 1.0d-10, "mixed recovered field")
    if (mode == "emit") then
        call get_command_argument(2, path)
        inquire(file=trim(path), exist=exists)
        if (len_trim(path) == 0 .or. exists) &
            error stop "invalid test output path"
        allocate(vtu_writer :: writer)
        call writer%write(trim(path), mesh, phi, field)
        stop 0
    end if

    ! Reuse the same mesh with direct selections and opposite flux convention.
    call conditions%clear()
    call potential_bc%on_nodes([1,4], 0.0d0)
    call conditions%add(potential_bc)
    call displacement_bc%on_edges(edges, -1.0d0)
    call conditions%add(displacement_bc)
    call solve_static(mesh, [1.0d0,1.0d0,1.0d0], &
        [0.0d0,0.0d0,0.0d0], conditions, phi)
    call check(maxval(abs(phi-xy(1,:))) < 1.0d-10, "direct flux solve")

    ! A user-defined extension remains polymorphic when copied into the mesh.
    call custom%initialize([2,3,6])
    call mesh%assign_element(2, custom)
    call triangle%initialize([2,3,6])
    call triangle%matrices(xy(:,[2,3,6]), 1.0d0, 0.0d0, k0, f)
    call mesh%elements(2)%element%matrices( &
        xy(:,[2,3,6]), 1.0d0, 0.0d0, k, f)
    call check(maxval(abs(k-2.0d0*k0)) < 1.0d-12, "custom dispatch")
    baseline = phi
    call solve_static(mesh, [1.0d0,1.0d0,1.0d0], &
        [0.0d0,0.0d0,0.0d0], conditions, phi)
    call check(maxval(abs(phi-baseline)) > 1.0d-3, "custom solver dispatch")
    call recover_electric_field(mesh, phi, field)

    ! Reserve a unique output path; no preexisting file is overwritten.
    call system_clock(count=clock)
    do attempt = 1, 100
        write(path, '("object_output_",i0,"_",i0)') clock, attempt
        open(newunit=unit, file=trim(path), status="new", iostat=status)
        if (status == 0) exit
    end do
    if (status /= 0) error stop "could not reserve object output"
    close(unit)
    allocate(vtu_writer :: writer)
    call writer%write(trim(path), mesh, phi, field)
    open(newunit=unit, file=trim(path), status="old", action="read")
    call find_record(unit, 'Name="offsets"')
    read(unit, *) vals(1:3)
    call check(all(vals(1:3) == [4,7,10]), "mixed VTU offsets")
    call find_record(unit, 'Name="types"')
    read(unit, *) vals(1:3)
    call check(all(vals(1:3) == [9,5,5]), "mixed VTU types")
    close(unit)
    deallocate(writer)
    allocate(csv_writer :: writer)
    call writer%write(trim(path), mesh, phi, field)
    open(newunit=unit, file=trim(path), status="old", action="read")
    read(unit, '(a)') line
    call check(trim(line) == &
        "node,x_m,y_m,potential_V,Ex_V_per_m,Ey_V_per_m", "CSV header")
    do i = 1, 6
        read(unit, *, iostat=status) node, v
        call check(status == 0, "CSV row")
        call check(node == i, "CSV node number")
        call check(maxval(abs(v(1:2)-xy(:,i))) < 1.0d-12 .and. &
            abs(v(3)-phi(i)) < 1.0d-12 .and. &
            maxval(abs(v(4:5)-field(:,i))) < 1.0d-12, "CSV values")
    end do
    close(unit)
    call writer%write(trim(path), mesh, phi)
    open(newunit=unit, file=trim(path), status="old", action="read")
    read(unit, '(a)') line
    call check(trim(line) == "node,x_m,y_m,potential_V", "scalar CSV header")
    close(unit)
    call test_3d_csv(trim(path))
    open(newunit=unit, file=trim(path), status="old", iostat=status)
    if (status /= 0) error stop "could not reopen object output"
    close(unit, status="delete", iostat=status)
    if (status /= 0) error stop "could not remove object output"
    call quadratic_mixed_patch()
contains
    subroutine test_3d_csv(filename)
        !! Verifies embedded coordinates and a three-component field.
        character(len=*), intent(in) :: filename
        type(finite_element_mesh) :: embedded
        type(csv_writer) :: output
        real(real64) :: field3(3,6), coords3(3,6), values(7)
        integer :: u, ios, n
        character(len=256) :: header
        embedded = mesh
        coords3(1:2,:) = xy
        coords3(3,:) = 3.0d0
        embedded%coordinates = coords3
        field3(1:2,:) = field
        field3(3,:) = 4.0d0
        call output%write(filename, embedded, phi, field3)
        open(newunit=u, file=filename, status="old", action="read")
        read(u, '(a)') header
        call check(trim(header) == &
            "node,x_m,y_m,z_m,potential_V,Ex_V_per_m,Ey_V_per_m,Ez_V_per_m", &
            "3D CSV header")
        read(u, *, iostat=ios) n, values
        call check(ios == 0 .and. n == 1, "3D CSV row")
        call check(all(values(1:3) == coords3(:,1)) .and. &
            values(4) == phi(1) .and. all(values(5:7) == field3(:,1)), &
            "3D CSV values")
        close(u)
    end subroutine

    subroutine quadratic_mixed_patch()
        !! Verifies a quadratic solution across quadrilateral/triangle edges.
        type(finite_element_mesh) :: m
        type(quadrilateral9) :: q
        type(triangle6) :: t
        type(boundary_condition_set) :: bc
        type(potential_condition) :: p
        real(real64) :: coords(2,15), expected(15), result(15), efield(2,15)
        integer :: i
        integer, parameter :: boundary(12) = [1,2,3,4,5,6,7,9,10,12,13,15]
        coords = reshape([ &
            0.0d0,0.0d0, 1.0d0,0.0d0, 2.0d0,0.0d0, &
            0.0d0,1.0d0, 1.0d0,1.0d0, 2.0d0,1.0d0, &
            0.5d0,0.0d0, 1.0d0,0.5d0, 0.5d0,1.0d0, &
            0.0d0,0.5d0, 0.5d0,0.5d0, 1.5d0,0.0d0, &
            2.0d0,0.5d0, 1.5d0,0.5d0, 1.5d0,1.0d0], [2,15])
        expected = coords(1,:)**2 + coords(2,:)**2
        call m%initialize(coords, 3)
        call q%initialize([1,2,5,4,7,8,9,10,11])
        call m%assign_element(1, q)
        call t%initialize([2,3,6,12,13,14])
        call m%assign_element(2, t)
        call t%initialize([2,6,5,14,15,8])
        call m%assign_element(3, t)
        do i = 1, size(boundary)
            call p%on_nodes([boundary(i)], expected(boundary(i)))
            call bc%add(p)
        end do
        call solve_static(m, [1.0d0,1.0d0,1.0d0], &
            [-4.0d0,-4.0d0,-4.0d0], bc, result)
        call check(maxval(abs(result-expected)) < 1.0d-10, &
            "mixed quadratic solution")
        call recover_electric_field(m, result, efield)
        call check(maxval(abs(efield+2.0d0*coords)) < 1.0d-10, &
            "mixed quadratic field")
    end subroutine

    subroutine check(ok, message)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: message
        if (.not.ok) then
            print *, "FAILED: ", message
            error stop 1
        end if
    end subroutine
    subroutine find_record(u, text)
        integer, intent(in) :: u
        character(len=*), intent(in) :: text
        character(len=256) :: record
        integer :: ios
        do
            read(u, '(a)', iostat=ios) record
            if (ios /= 0) error stop "missing VTU array"
            if (index(record, text) /= 0) return
        end do
    end subroutine
end program
