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
module electrostatics_elements
    !! Two-dimensional isoparametric electrostatic element integration.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    public :: element_matrices
    public :: element_electric_field

contains
! ------------------------------------------------------------------------------
    subroutine element_matrices(xy, permittivity, charge, stiffness, load)
        !! Integrates an isoparametric 2D element for
        !! -div(permittivity * grad(potential)) = charge.
        !! Supports Gmsh-ordered 3/6-node triangles and 4/9-node quadrilaterals.
        !! The element must have a positive, nonsingular Jacobian at every
        !! integration point. Invalid inputs terminate with ERROR STOP.
        real(real64), intent(in), dimension(:,:) :: xy
            !! Node coordinates in metres, shape (2, number of nodes).
        real(real64), intent(in) :: permittivity
            !! Constant absolute permittivity in F/m, finite and positive.
        real(real64), intent(in) :: charge
            !! Constant volume charge density in C/m**3.
        real(real64), intent(out), dimension(:,:) :: stiffness
            !! Element matrix, shape (number of nodes, number of nodes).
        real(real64), intent(out), dimension(:) :: load
            !! Element charge vector, length number of nodes.
        ! Four-point Gauss-Legendre rule on [-1,1].
        real(real64), parameter :: p(4) = [ &
            -0.8611363115940526d0, -0.3399810435848563d0, &
             0.3399810435848563d0,  0.8611363115940526d0 ]
        real(real64), parameter :: w(4) = [ &
            0.3478548451374539d0, 0.6521451548625461d0, &
            0.6521451548625461d0, 0.3478548451374539d0 ]
        real(real64) :: n(9), dn(2,9), grad(2,9), jac(2,2)
        real(real64) :: r, s, det, weight, scale
        integer :: m, i, j, a, b

        m = size(xy, 2)
        if (size(xy, 1) /= 2) error stop "coordinates must be 2D"
        if (m /= 3 .and. m /= 6 .and. m /= 4 .and. m /= 9) &
            error stop "unsupported element"
        if (size(stiffness, 1) /= m .or. size(stiffness, 2) /= m) &
            error stop "invalid stiffness dimensions"
        if (size(load) /= m) error stop "invalid load dimension"
        if (.not.all(ieee_is_finite(xy))) error stop "invalid coordinates"
        if (.not.ieee_is_finite(permittivity)) &
            error stop "invalid permittivity"
        if (permittivity <= 0.0d0) error stop "invalid permittivity"
        if (.not.ieee_is_finite(charge)) error stop "invalid charge"

        stiffness = 0.0d0
        load = 0.0d0
        do i = 1, 4
            do j = 1, 4
                if (m == 3 .or. m == 6) then
                    ! Map the square to the reference triangle with the
                    ! Duffy transform; (1-r)/4 is its Jacobian determinant.
                    r = (p(i) + 1.0d0) / 2.0d0
                    s = (1.0d0 - r) * &
                        (p(j) + 1.0d0) / 2.0d0
                    weight = w(i) * w(j) * (1.0d0 - r) / 4.0d0
                else
                    r = p(i)
                    s = p(j)
                    weight = w(i) * w(j)
                end if
                call shape_functions(m, r, s, n, dn)
                ! J maps reference coordinate increments to physical space;
                ! physical shape gradients are J**(-T) times reference ones.
                ! Shape derivatives sum to zero; subtracting the first node
                ! avoids cancellation under large coordinate or potential offsets.
                jac = matmul(xy(:,2:m)-spread(xy(:,1),2,m-1), &
                    transpose(dn(:,2:m)))
                det = jac(1,1) * jac(2,2) - jac(1,2) * jac(2,1)
                scale = maxval(abs(jac))
                if (.not.ieee_is_finite(det)) error stop "invalid Jacobian"
                ! Scale the singularity threshold with the element size.
                if (det <= 100.0d0 * epsilon(det) * scale**2) &
                    error stop "inverted or singular element"
                do a = 1, m
                    grad(1,a) = (jac(2,2) * dn(1,a) - &
                        jac(2,1) * dn(2,a)) / det
                    grad(2,a) = (-jac(1,2) * dn(1,a) + &
                        jac(1,1) * dn(2,a)) / det
                end do
                weight = weight * det
                ! Integrate the weak-form stiffness and charge terms.
                do a = 1, m
                    load(a) = load(a) + weight * charge * n(a)
                    do b = 1, m
                        stiffness(a,b) = stiffness(a,b) + weight * &
                            permittivity * dot_product(grad(:,a), grad(:,b))
                    end do
                end do
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine element_electric_field(xy, potential, field, area)
        !! Evaluates E = -grad(potential) at the element's interpolation
        !! nodes and integrates its area. Supports the same elements as
        !! element_matrices. Invalid inputs or a nonpositive Jacobian at an
        !! integration point or interpolation node cause ERROR STOP.
        real(real64), intent(in), dimension(:,:) :: xy
            !! Finite coordinates in metres, shape (2, number of nodes).
        real(real64), intent(in), dimension(:) :: potential
            !! Finite nodal potential in volts.
        real(real64), intent(out), dimension(:,:) :: field
            !! Nodal element electric fields in V/m, shape (2, node count).
        real(real64), intent(out) :: area
            !! Element area in m**2 from the element quadrature.
        real(real64), parameter :: tr(6) = [0.0d0,1.0d0,0.0d0, &
            0.5d0,0.5d0,0.0d0]
        real(real64), parameter :: ts(6) = [0.0d0,0.0d0,1.0d0, &
            0.0d0,0.5d0,0.5d0]
        real(real64), parameter :: qr(9) = [-1.0d0,1.0d0,1.0d0,-1.0d0, &
            0.0d0,1.0d0,0.0d0,-1.0d0,0.0d0]
        real(real64), parameter :: qs(9) = [-1.0d0,-1.0d0,1.0d0,1.0d0, &
            -1.0d0,0.0d0,1.0d0,0.0d0,0.0d0]
        real(real64) :: stiffness(9,9), load(9), n(9), dn(2,9)
        real(real64) :: jac(2,2), derivative(2), det, scale, r, s
        integer :: m, a

        m = size(xy, 2)
        if (size(xy, 1) /= 2) error stop "coordinates must be 2D"
        if (m /= 3 .and. m /= 4 .and. m /= 6 .and. m /= 9) &
            error stop "unsupported element"
        if (size(potential) /= m .or. size(field, 1) /= 2 .or. &
            size(field, 2) /= m) error stop "invalid element field dimensions"
        if (.not.all(ieee_is_finite(potential))) &
            error stop "invalid element potential"

        ! Reuse the element quadrature for area and geometry validation.
        call element_matrices(xy, 1.0d0, 1.0d0, &
            stiffness(1:m,1:m), load(1:m))
        area = sum(load(1:m))
        if (.not.ieee_is_finite(area)) error stop "invalid element area"
        if (area <= 0.0d0) error stop "invalid element area"
        do a = 1, m
            if (m == 3 .or. m == 6) then
                r = tr(a)
                s = ts(a)
            else
                r = qr(a)
                s = qs(a)
            end if
            call shape_functions(m, r, s, n, dn)
            jac = matmul(xy, transpose(dn(:,1:m)))
            det = jac(1,1)*jac(2,2)-jac(1,2)*jac(2,1)
            scale = maxval(abs(jac))
            if (.not.ieee_is_finite(det)) error stop "invalid Jacobian"
            if (det <= 100.0d0*epsilon(det)*scale**2) &
                error stop "inverted or singular element"
            derivative = matmul(dn(:,2:m), potential(2:m)-potential(1))
            field(1,a) = -(jac(2,2)*derivative(1)- &
                jac(2,1)*derivative(2))/det
            field(2,a) = -(-jac(1,2)*derivative(1)+ &
                jac(1,1)*derivative(2))/det
        end do
        if (.not.all(ieee_is_finite(field))) &
            error stop "invalid element electric field"
    end subroutine

! ------------------------------------------------------------------------------
    pure subroutine shape_functions(m, r, s, n, dn)
        !! Evaluates Gmsh-ordered shape functions and reference derivatives.
        integer, intent(in) :: m
            !! Number of nodes: 3, 4, 6, or 9.
        real(real64), intent(in) :: r
            !! First reference coordinate.
        real(real64), intent(in) :: s
            !! Second reference coordinate.
        real(real64), intent(out) :: n(9)
            !! Shape function values; unused entries are zero.
        real(real64), intent(out) :: dn(2,9)
            !! Reference derivatives; unused entries are zero.
        real(real64) :: l(3), dl(2,3), lr(3), ls(3), dr(3), ds(3)
        integer :: a, k, q
        ! Tensor-product basis indices follow Gmsh's corner, edge, center
        ! ordering; triangle edges are (1,2), (2,3), and (3,1).
        integer, parameter :: ir(9) = [1, 2, 2, 1, 3, 2, 3, 1, 3]
        integer, parameter :: is(9) = [1, 1, 2, 2, 1, 3, 2, 3, 3]
        integer, parameter :: edge1(3) = [1, 2, 3]
        integer, parameter :: edge2(3) = [2, 3, 1]

        n = 0.0d0
        dn = 0.0d0
        if (m == 3 .or. m == 6) then
            ! Barycentric coordinates give linear vertex functions and
            ! quadratic vertex/edge functions on the reference triangle.
            l = [1.0d0-r-s, r, s]
            dl(:,1) = [-1.0d0, -1.0d0]
            dl(:,2) = [1.0d0, 0.0d0]
            dl(:,3) = [0.0d0, 1.0d0]
            if (m == 3) then
                n(1:3) = l
                dn(:,1:3) = dl
            else
                do a = 1, 3
                    n(a) = l(a) * (2.0d0*l(a)-1.0d0)
                    dn(:,a) = (4.0d0*l(a)-1.0d0) * dl(:,a)
                    k = edge1(a)
                    q = edge2(a)
                    n(a+3) = 4.0d0*l(k)*l(q)
                    dn(:,a+3) = 4.0d0 * &
                        (dl(:,k)*l(q) + l(k)*dl(:,q))
                end do
            end if
        else
            ! Quadrilateral bases are products of one-dimensional Lagrange
            ! polynomials at the endpoints and, for nine nodes, the midpoint.
            if (m == 4) then
                lr = [(1.0d0-r)/2.0d0, &
                    (1.0d0+r)/2.0d0, 0.0d0]
                ls = [(1.0d0-s)/2.0d0, &
                    (1.0d0+s)/2.0d0, 0.0d0]
                dr = [-0.5d0, 0.5d0, 0.0d0]
                ds = dr
            else
                lr = [r*(r-1.0d0)/2.0d0, &
                    r*(r+1.0d0)/2.0d0, 1.0d0-r*r]
                ls = [s*(s-1.0d0)/2.0d0, &
                    s*(s+1.0d0)/2.0d0, 1.0d0-s*s]
                dr = [r-0.5d0, r+0.5d0, -2.0d0*r]
                ds = [s-0.5d0, s+0.5d0, -2.0d0*s]
            end if
            do a = 1, m
                n(a) = lr(ir(a))*ls(is(a))
                dn(1,a) = dr(ir(a))*ls(is(a))
                dn(2,a) = lr(ir(a))*ds(is(a))
            end do
        end if
    end subroutine

! ------------------------------------------------------------------------------
end module
