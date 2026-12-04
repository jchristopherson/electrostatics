! Copyright 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module electrostatics_static_test_support
    use iso_fortran_env, only : real64
    use electrostatics, only : finite_element_mesh, triangle3, triangle6, &
        quadrilateral4, quadrilateral9, boundary_condition, &
        boundary_condition_set, potential_condition, &
        object_solve => solve_static, object_field => recover_electric_field, &
        progress_callback
    implicit none
    private
    public :: solve_static
    public :: recover_electric_field

    type, extends(boundary_condition) :: test_nodal_load
        real(real64), allocatable :: values(:)
    contains
        procedure :: apply => apply_test_load
    end type
contains
    function make_mesh(xy, elements) result(mesh)
        real(real64), intent(in) :: xy(:,:)
        integer, intent(in) :: elements(:,:)
        type(finite_element_mesh) :: mesh
        type(triangle3) :: t3
        type(triangle6) :: t6
        type(quadrilateral4) :: q4
        type(quadrilateral9) :: q9
        integer :: e
        call mesh%initialize(xy, size(elements,2))
        do e = 1, size(elements,2)
            select case (size(elements,1))
            case (3)
                call t3%initialize(elements(:,e))
                call mesh%assign_element(e, t3)
            case (4)
                call q4%initialize(elements(:,e))
                call mesh%assign_element(e, q4)
            case (6)
                call t6%initialize(elements(:,e))
                call mesh%assign_element(e, t6)
            case (9)
                call q9%initialize(elements(:,e))
                call mesh%assign_element(e, q9)
            case default
                error stop "unsupported test element"
            end select
        end do
    end function

    subroutine solve_static(xy, elements, permittivity, charge, fixed, &
        prescribed, potential, progress, boundary_load)
        real(real64), intent(in) :: xy(:,:), permittivity(:), charge(:)
        integer, intent(in) :: elements(:,:)
        logical, intent(in) :: fixed(:)
        real(real64), intent(in) :: prescribed(:)
        real(real64), intent(out) :: potential(:)
        procedure(progress_callback), optional :: progress
        real(real64), intent(in), optional :: boundary_load(:)
        type(finite_element_mesh) :: mesh
        type(boundary_condition_set) :: conditions
        type(potential_condition) :: condition
        type(test_nodal_load) :: nodal_load
        integer :: i
        if (present(boundary_load)) then
            if (size(boundary_load) /= size(fixed)) &
                error stop "invalid boundary load dimensions"
            nodal_load%values = boundary_load
            call conditions%add(nodal_load)
        end if
        mesh = make_mesh(xy, elements)
        do i = 1, size(fixed)
            if (.not.fixed(i)) cycle
            call condition%on_nodes([i], prescribed(i))
            call conditions%add(condition)
        end do
        call object_solve(mesh, permittivity, charge, conditions, potential, &
            progress)
    end subroutine

    subroutine apply_test_load(this, mesh, fixed, prescribed, load)
        class(test_nodal_load), intent(in) :: this
        type(finite_element_mesh), intent(in) :: mesh
        logical, intent(inout) :: fixed(:)
        real(real64), intent(inout) :: prescribed(:), load(:)
        load = load + this%values
    end subroutine

    subroutine recover_electric_field(xy, elements, potential, field)
        real(real64), intent(in) :: xy(:,:), potential(:)
        integer, intent(in) :: elements(:,:)
        real(real64), intent(out) :: field(:,:)
        type(finite_element_mesh) :: mesh
        mesh = make_mesh(xy, elements)
        call object_field(mesh, potential, field)
    end subroutine
end module

program electrostatics_static_tests
    use iso_fortran_env, only : real64
    use electrostatics_elements, only : element_matrices, element_electric_field
    use electrostatics_boundary, only : set_potential, add_surface_charge, &
        add_normal_displacement
    use electrostatics_static_test_support, only : solve_static, &
        recover_electric_field
    implicit none
    real(real64) :: xy(2,9), phi(9), expected(9), eps(4), rho(4)
    real(real64) :: k(9,9), f(9), tri(2,3), kt(3,3), ft(3)
    real(real64) :: layer_xy(2,6), layer_phi(6), layer_bc(6), skew(2,9)
    real(real64) :: many_eps(257), many_rho(257)
    real(real64) :: boundary(9), reversed(9), arc_length
    real(real64) :: field(2,9), local_field(2,9), area, local_phi(9)
    real(real64) :: two_xy(2,4), two_phi(4), two_field(2,4)
    logical :: fixed(9)
    logical :: layer_fixed(6)
    integer :: tri3(3,4), tri6(6,2), quad4(4,4), quad9(9,1)
    integer :: layers(4,2)
    integer :: many_elements(9,257)
    integer :: edges2(2,2), edges3(3,1)
    integer :: two_triangles(3,2)
    integer :: i, events
    character(len=32) :: mode
    real(real64), parameter :: tolerance = 1.0d-9

    ! Error modes run separately so CTest can verify the diagnostic and exit.
    call get_command_argument(1, mode)
    tri(:,1) = [0.0d0, 0.0d0]
    tri(:,2) = [1.0d0, 0.0d0]
    tri(:,3) = [0.0d0, 1.0d0]
    if (mode == "inverted") then
        call element_matrices(tri(:,[1,3,2]), 1.0d0, &
            0.0d0, kt, ft)
        stop 0
    end if
    if (mode == "bad-permittivity") then
        call element_matrices(tri, -1.0d0, 0.0d0, kt, ft)
        stop 0
    end if

    ! Compare the linear triangle against its closed-form matrix and load.
    call element_matrices(tri, 2.0d0, 6.0d0, kt, ft)
    call check(maxval(abs(kt - reshape([ &
        2.0d0, -1.0d0, -1.0d0, &
       -1.0d0,  1.0d0,  0.0d0, &
       -1.0d0,  0.0d0,  1.0d0], [3,3]))) < tolerance, &
       "triangle stiffness")
    call check(maxval(abs(ft - 1.0d0)) < tolerance, "triangle load")

    ! A shared unit-square node set supports all four element patch tests.
    xy(:,1) = [0.0d0, 0.0d0]
    xy(:,2) = [1.0d0, 0.0d0]
    xy(:,3) = [1.0d0, 1.0d0]
    xy(:,4) = [0.0d0, 1.0d0]
    xy(:,5) = [0.5d0, 0.0d0]
    xy(:,6) = [1.0d0, 0.5d0]
    xy(:,7) = [0.5d0, 1.0d0]
    xy(:,8) = [0.0d0, 0.5d0]
    xy(:,9) = [0.5d0, 0.5d0]
    tri3(:,1) = [1,2,9]
    tri3(:,2) = [2,3,9]
    tri3(:,3) = [3,4,9]
    tri3(:,4) = [4,1,9]
    tri6 = reshape([1,2,3,5,6,9, 1,3,4,9,7,8], [6,2])
    quad4 = reshape([1,5,9,8, 5,2,6,9, &
        9,6,3,7, 8,9,7,4], [4,4])
    quad9(:,1) = [1,2,3,4,5,6,7,8,9]

    ! Constant potentials have zero stiffness; integrated load is rho * area.
    call element_matrices(xy(:,quad9(:,1)), 1.0d0, &
        2.0d0, k, f)
    call check(abs(sum(f)-2.0d0) < tolerance, "quad9 total charge")
    call check(maxval(abs(sum(k,dim=2))) < tolerance, "quad9 constant mode")
    call check(maxval(abs(k-transpose(k))) < tolerance, "quad9 symmetry")
    call element_matrices(xy(:,tri6(:,1)), 1.0d0, &
        2.0d0, k(1:6,1:6), f(1:6))
    call check(abs(sum(f(1:6))-1.0d0) < tolerance, "tri6 total charge")
    call check(maxval(abs(sum(k(1:6,1:6),dim=2))) < tolerance, &
        "tri6 constant mode")

    ! A quadratic potential has an exactly representable linear field.
    local_phi = xy(1,:)**2 + xy(2,:)**2
    call element_electric_field(xy(:,quad9(:,1)), local_phi, local_field, area)
    call check(abs(area-1.0d0) < tolerance, "quadratic element area")
    call check(maxval(abs(local_field + 2.0d0*xy)) < tolerance, &
        "quad9 quadratic electric field")
    call element_electric_field(xy(:,tri6(:,1)), local_phi(tri6(:,1)), &
        local_field(:,1:6), area)
    call check(abs(area-0.5d0) < tolerance, "triangle element area")
    call check(maxval(abs(local_field(:,1:6) + 2.0d0*xy(:,tri6(:,1)))) &
        < tolerance, "tri6 quadratic electric field")
    local_phi = 2.0d0*xy(1,:) + 3.0d0*xy(2,:) + 20.0d0
    call recover_electric_field(xy, quad4, local_phi, field)
    call check(maxval(abs(field(1,:)+2.0d0)) < tolerance .and. &
        maxval(abs(field(2,:)+3.0d0)) < tolerance, "quad4 electric field")
    call recover_electric_field(xy, tri6, local_phi, field)
    call check(maxval(abs(field(1,:)+2.0d0)) < tolerance .and. &
        maxval(abs(field(2,:)+3.0d0)) < tolerance, "tri6 electric field")
    call recover_electric_field(xy, quad9, local_phi, field)
    call check(maxval(abs(field(1,:)+2.0d0)) < tolerance .and. &
        maxval(abs(field(2,:)+3.0d0)) < tolerance, "quad9 electric field")

    ! Adjacent linear triangles have unequal areas and different gradients.
    two_xy = reshape([0.0d0,0.0d0, 1.0d0,0.0d0, &
        1.0d0,1.0d0, 0.0d0,2.0d0], [2,4])
    two_triangles = reshape([1,2,3, 1,3,4], [3,2])
    two_phi = [0.0d0,0.0d0,1.0d0,0.0d0]
    call recover_electric_field(two_xy, two_triangles, two_phi, two_field)
    call check(maxval(abs(two_field(:,1)-[-2.0d0/3.0d0,-1.0d0/3.0d0])) &
        < tolerance, "area-weighted field")
    call check(maxval(abs(two_field(:,2)-[0.0d0,-1.0d0])) < tolerance, &
        "unshared triangle field")
    if (mode == "isolated-field-node") then
        call recover_electric_field(xy, tri3, local_phi, field)
        stop 0
    end if

    ! Linear solutions must be reproduced, including on an affine skew mesh.
    eps = 8.8541878128d-12
    rho = 0.0d0
    fixed = .true.
    fixed(9) = .false.
    do i = 1, 9
        expected(i) = 1.0d0 + xy(1,i) + 2.0d0*xy(2,i)
    end do
    if (mode == "unanchored") then
        fixed = .false.
        fixed(5) = .true.
        call solve_static(xy, tri3, eps, rho, fixed, expected, phi)
        stop 0
    end if
    events = 0
    call solve_static(xy, tri3, eps, rho, fixed, expected, phi, progress)
    call check(abs(phi(9)-expected(9)) < tolerance, "triangle patch")
    call check(events == 6, "progress events")
    call solve_static(xy, quad4, eps, rho, fixed, expected, phi)
    call check(maxval(abs(phi-expected)) < tolerance, "quad4 patch")
    skew(1,:) = 2.0d0*xy(1,:) + 0.4d0*xy(2,:)
    skew(2,:) = 0.3d0*xy(1,:) + 1.5d0*xy(2,:)
    expected = 1.0d0 + skew(1,:) + 2.0d0*skew(2,:)
    call solve_static(skew, quad4, eps, rho, fixed, expected, phi)
    call check(maxval(abs(phi-expected)) < tolerance, "skewed quad4 patch")
    call solve_static(skew, tri3, eps, rho, fixed, expected, phi)
    call check(abs(phi(9)-expected(9)) < tolerance, "skewed triangle patch")

    ! phi = x**2 + y**2 gives rho = -4 * epsilon.
    do i = 1, 9
        expected(i) = xy(1,i)**2 + xy(2,i)**2
    end do
    rho = -4.0d0 * eps
    call solve_static(xy, tri6, eps(1:2), rho(1:2), &
        fixed, expected, phi)
    call check(maxval(abs(phi-expected)) < tolerance, "tri6 quadratic patch")
    call solve_static(xy, quad9, eps(1:1), rho(1:1), &
        fixed, expected, phi)
    call check(maxval(abs(phi-expected)) < tolerance, "quad9 quadratic patch")
    ! Repeating an element crosses the progress batch boundary without
    ! changing the solution of this uniformly scaled system.
    many_eps = eps(1)
    many_rho = rho(1)
    do i = 1, 257
        many_elements(:,i) = quad9(:,1)
    end do
    events = 0
    call solve_static(xy, many_elements, many_eps, many_rho, &
        fixed, expected, phi, progress)
    call check(maxval(abs(phi-expected)) < tolerance, "parallel assembly")
    call check(events == 8, "intermediate progress events")

    ! Continuity of normal displacement gives phi = 2/3 at the interface
    ! between equal-width layers with permittivities in the ratio 1:2.
    layer_xy = reshape([0.0d0,0.0d0, &
        0.5d0,0.0d0, 1.0d0,0.0d0, &
        0.0d0,1.0d0, 0.5d0,1.0d0, &
        1.0d0,1.0d0], [2,6])
    layers = reshape([1,2,5,4, 2,3,6,5], [4,2])
    layer_fixed = [.true., .false., .true., .true., .false., .true.]
    layer_bc = [0.0d0, 0.0d0, 1.0d0, &
        0.0d0, 0.0d0, 1.0d0]
    call solve_static(layer_xy, layers, &
        [2.0d0*eps(1),4.0d0*eps(1)], &
        [0.0d0,0.0d0], layer_fixed, layer_bc, layer_phi)
    call check(maxval(abs(layer_phi([2,5])-2.0d0/3.0d0)) &
        < tolerance, "material interface")
    layer_bc = 0.0d0
    call solve_static(layer_xy, layers, eps(1:2), &
        [0.0d0,0.0d0], layer_fixed, layer_bc, layer_phi)
    call check(all(layer_phi == 0.0d0), "zero right-hand side")

    fixed = .true.
    call solve_static(xy, quad9, eps(1:1), rho(1:1), &
        fixed, expected, phi)
    call check(all(phi == expected), "fully prescribed solution")

    ! A unit square with phi=0 on the left and inward D=epsilon on the
    ! right has the exact solution phi=x; top and bottom have zero flux.
    fixed = .false.
    expected = 0.0d0
    call set_potential([1,4,8], 0.0d0, fixed, expected)
    call set_potential([1], 0.0d0, fixed, expected)
    edges2 = reshape([2,6, 6,3], [2,2])
    edges3(:,1) = [2,3,6]
    boundary = 0.0d0
    if (mode == "conflicting-potential") then
        call set_potential([1], 1.0d0, fixed, expected)
        stop 0
    end if
    if (mode == "bad-boundary-node") then
        edges3(1,1) = 10
        call add_surface_charge(xy, edges3, eps(1:1), boundary)
        stop 0
    end if
    if (mode == "singular-boundary") then
        xy(:,6) = xy(:,2)
        call add_surface_charge(xy, edges2(:,1:1), eps(1:1), boundary)
        stop 0
    end if
    if (mode == "bad-boundary-load") then
        call solve_static(xy, quad9, eps(1:1), [0.0d0], fixed, expected, &
            phi, boundary_load=boundary(1:1))
        stop 0
    end if
    call add_surface_charge(xy, edges2, eps(1:2), boundary)
    call check(maxval(abs(boundary([2,3,6])/eps(1) - &
        [0.25d0,0.25d0,0.5d0])) < tolerance, "linear edge load")
    call add_surface_charge(xy, edges2, eps(1:2), boundary)
    call check(abs(sum(boundary)/eps(1)-2.0d0) < tolerance, &
        "additive boundary loads")
    boundary = boundary / 2.0d0
    boundary(1) = eps(1)
    call solve_static(xy, quad4, eps, [0.0d0,0.0d0,0.0d0,0.0d0], &
        fixed, expected, phi, boundary_load=boundary)
    call check(maxval(abs(phi-xy(1,:))) < tolerance, "linear flux patch")

    boundary = 0.0d0
    call add_surface_charge(xy, edges3, eps(1:1), boundary)
    call check(maxval(abs(boundary([2,3,6])/eps(1) - &
        [1.0d0/6.0d0,1.0d0/6.0d0,2.0d0/3.0d0])) < tolerance, &
        "quadratic edge load")
    call solve_static(xy, quad9, eps(1:1), [0.0d0], fixed, expected, &
        phi, boundary_load=boundary)
    call check(maxval(abs(phi-xy(1,:))) < tolerance, "quadratic flux patch")
    call solve_static(xy, tri6, eps(1:2), [0.0d0,0.0d0], fixed, expected, &
        phi, boundary_load=boundary)
    call check(maxval(abs(phi-xy(1,:))) < tolerance, "triangle flux patch")
    boundary = 0.0d0
    call add_normal_displacement(xy, edges3, eps(1:1), boundary)
    call solve_static(xy, quad9, eps(1:1), [0.0d0], fixed, expected, &
        phi, boundary_load=boundary)
    call check(maxval(abs(phi+xy(1,:))) < tolerance, "outward flux sign")

    ! Compare a curved quadratic edge with its analytical arc length.
    skew = xy
    skew(1,6) = 1.1d0
    boundary = 0.0d0
    reversed = 0.0d0
    call add_surface_charge(skew, edges3, [1.0d0], boundary)
    call add_surface_charge(skew, reshape([3,2,6], [3,1]), &
        [1.0d0], reversed)
    arc_length = 0.5d0*(sqrt(1.0d0+0.4d0**2) + asinh(0.4d0)/0.4d0)
    call check(abs(sum(boundary)-arc_length) < 2.0d-7, "curved edge length")
    call check(maxval(abs(boundary-reversed)) < tolerance, &
        "edge orientation independence")
contains
! ------------------------------------------------------------------------------
    subroutine check(condition, message)
        !! Stops the test run if the condition is false.
        logical, intent(in) :: condition
            !! Assertion condition.
        character(len=*), intent(in) :: message
            !! Description of the assertion.
        if (.not.condition) then
            print *, "FAILED: ", message
            error stop 1
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine progress(stage, completed, total)
        !! Verifies stage progress and counts callback invocations.
        character(len=*), intent(in) :: stage
            !! Solver stage.
        integer, intent(in) :: completed
            !! Completed units.
        integer, intent(in) :: total
            !! Total units.
        call check(stage == "elements" .or. stage == "assembly" .or. &
            stage == "solve", "progress stage")
        call check(total > 0 .and. completed >= 0 .and. completed <= total, &
            "progress bounds")
        events = events + 1
    end subroutine
end program
