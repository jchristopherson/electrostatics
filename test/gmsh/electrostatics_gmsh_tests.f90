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
program electrostatics_gmsh_tests
    use electrostatics, only : finite_element_mesh, gmsh_file
    implicit none
    type(gmsh_file) :: input
    type(finite_element_mesh) :: mesh
    integer, allocatable :: nodes(:), edges(:,:)
    character(len=64) :: filename

    filename = "electrostatics_gmsh_22_test.msh"
    call write_msh22(filename)
    call input%read(trim(filename))
    call input%import_mesh(mesh)
    call check(size(mesh%coordinates,1) == 2, "MSH 2.2 coordinates")
    call check(size(mesh%elements) == 2, "MSH 2.2 cells")
    nodes = mesh%elements(1)%element%connectivity()
    call check(all(nodes == [1,2,3]), "MSH 2.2 connectivity")
    nodes = mesh%boundary_nodes("left")
    call check(all(nodes == [1,4]), "MSH 2.2 physical group nodes")
    edges = mesh%boundary_edges("left")
    call check(size(edges,1) == 2 .and. size(edges,2) == 1, &
        "MSH 2.2 physical group edges")
    call remove_file(filename)

    filename = "electrostatics_gmsh_41_test.msh"
    call write_msh41(filename)
    call input%read(trim(filename))
    call input%import_mesh(mesh)
    call check(size(mesh%coordinates,1) == 2, "MSH 4.1 coordinates")
    call check(size(mesh%elements) == 2, "MSH 4.1 cells")
    nodes = mesh%elements(2)%element%connectivity()
    call check(all(nodes == [1,3,4]), "MSH 4.1 connectivity")
    nodes = mesh%boundary_nodes("left")
    call check(all(nodes == [1,4]), "MSH 4.1 physical group nodes")
    edges = mesh%boundary_edges("left")
    call check(size(edges,1) == 2 .and. size(edges,2) == 1, &
        "MSH 4.1 physical group edges")
    call remove_file(filename)

    filename = "electrostatics_gmsh_quadratic_test.msh"
    call write_quadratic_msh22(filename)
    call input%read(trim(filename))
    call input%import_mesh(mesh)
    call check(size(mesh%elements) == 2, "quadratic element count")
    nodes = mesh%elements(1)%element%connectivity()
    call check(all(nodes == [1,2,3,4,5,6]), "triangle6 connectivity")
    nodes = mesh%elements(2)%element%connectivity()
    call check(all(nodes == [7,8,9,10,11,12,13,14,15]), &
        "quadrilateral9 connectivity")
    call remove_file(filename)
contains
    subroutine write_msh22(path)
        character(len=*), intent(in) :: path
        integer :: unit
        open(newunit=unit, file=path, status="replace", action="write")
        write(unit, '(a)') "$MeshFormat"
        write(unit, '(a)') "2.2 0 8"
        write(unit, '(a)') "$EndMeshFormat"
        write(unit, '(a)') "$PhysicalNames"
        write(unit, '(a)') "5"
        write(unit, '(a)') '1 11 "bottom"'
        write(unit, '(a)') '1 12 "right"'
        write(unit, '(a)') '1 13 "top"'
        write(unit, '(a)') '1 14 "left"'
        write(unit, '(a)') '2 1 "domain"'
        write(unit, '(a)') "$EndPhysicalNames"
        write(unit, '(a)') "$Nodes"
        write(unit, '(a)') "4"
        write(unit, '(a)') "10 0 0 0"
        write(unit, '(a)') "20 1 0 0"
        write(unit, '(a)') "30 1 1 0"
        write(unit, '(a)') "40 0 1 0"
        write(unit, '(a)') "$EndNodes"
        write(unit, '(a)') "$Elements"
        write(unit, '(a)') "6"
        write(unit, '(a)') "1 1 2 11 1 10 20"
        write(unit, '(a)') "2 1 2 12 2 20 30"
        write(unit, '(a)') "3 1 2 13 3 30 40"
        write(unit, '(a)') "4 1 2 14 4 40 10"
        write(unit, '(a)') "5 2 2 1 1 10 20 30"
        write(unit, '(a)') "6 2 2 1 1 10 30 40"
        write(unit, '(a)') "$EndElements"
        close(unit)
    end subroutine

    subroutine write_msh41(path)
        character(len=*), intent(in) :: path
        integer :: unit
        open(newunit=unit, file=path, status="replace", action="write")
        write(unit, '(a)') "$MeshFormat"
        write(unit, '(a)') "4.1 0 8"
        write(unit, '(a)') "$EndMeshFormat"
        write(unit, '(a)') "$PhysicalNames"
        write(unit, '(a)') "5"
        write(unit, '(a)') '1 11 "bottom"'
        write(unit, '(a)') '1 12 "right"'
        write(unit, '(a)') '1 13 "top"'
        write(unit, '(a)') '1 14 "left"'
        write(unit, '(a)') '2 1 "domain"'
        write(unit, '(a)') "$EndPhysicalNames"
        write(unit, '(a)') "$Entities"
        write(unit, '(a)') "4 4 1 0"
        write(unit, '(a)') "1 0 0 0 0"
        write(unit, '(a)') "2 1 0 0 0"
        write(unit, '(a)') "3 1 1 0 0"
        write(unit, '(a)') "4 0 1 0 0"
        write(unit, '(a)') "1 0 0 0 1 0 0 1 11 2 1 2"
        write(unit, '(a)') "2 1 0 0 1 1 0 1 12 2 2 3"
        write(unit, '(a)') "3 0 1 0 1 1 0 1 13 2 3 4"
        write(unit, '(a)') "4 0 0 0 0 1 0 1 14 2 4 1"
        write(unit, '(a)') "1 0 0 0 1 1 0 1 1 4 1 2 3 4"
        write(unit, '(a)') "$EndEntities"
        write(unit, '(a)') "$Nodes"
        write(unit, '(a)') "1 4 10 40"
        write(unit, '(a)') "2 1 0 4"
        write(unit, '(a)') "10"
        write(unit, '(a)') "20"
        write(unit, '(a)') "30"
        write(unit, '(a)') "40"
        write(unit, '(a)') "0 0 0"
        write(unit, '(a)') "1 0 0"
        write(unit, '(a)') "1 1 0"
        write(unit, '(a)') "0 1 0"
        write(unit, '(a)') "$EndNodes"
        write(unit, '(a)') "$Elements"
        write(unit, '(a)') "5 6 1 6"
        write(unit, '(a)') "1 1 1 1"
        write(unit, '(a)') "1 10 20"
        write(unit, '(a)') "1 2 1 1"
        write(unit, '(a)') "2 20 30"
        write(unit, '(a)') "1 3 1 1"
        write(unit, '(a)') "3 30 40"
        write(unit, '(a)') "1 4 1 1"
        write(unit, '(a)') "4 40 10"
        write(unit, '(a)') "2 1 2 2"
        write(unit, '(a)') "5 10 20 30"
        write(unit, '(a)') "6 10 30 40"
        write(unit, '(a)') "$EndElements"
        close(unit)
    end subroutine

    subroutine write_quadratic_msh22(path)
        character(len=*), intent(in) :: path
        integer :: unit
        open(newunit=unit, file=path, status="replace", action="write")
        write(unit, '(a)') "$MeshFormat"
        write(unit, '(a)') "2.2 0 8"
        write(unit, '(a)') "$EndMeshFormat"
        write(unit, '(a)') "$Nodes"
        write(unit, '(a)') "15"
        write(unit, '(a)') "101 0 0 0"
        write(unit, '(a)') "103 1 0 0"
        write(unit, '(a)') "107 0 1 0"
        write(unit, '(a)') "109 0.5 0 0"
        write(unit, '(a)') "111 0.5 0.5 0"
        write(unit, '(a)') "113 0 0.5 0"
        write(unit, '(a)') "201 2 0 0"
        write(unit, '(a)') "203 3 0 0"
        write(unit, '(a)') "207 3 1 0"
        write(unit, '(a)') "209 2 1 0"
        write(unit, '(a)') "211 2.5 0 0"
        write(unit, '(a)') "213 3 0.5 0"
        write(unit, '(a)') "215 2.5 1 0"
        write(unit, '(a)') "217 2 0.5 0"
        write(unit, '(a)') "219 2.5 0.5 0"
        write(unit, '(a)') "$EndNodes"
        write(unit, '(a)') "$Elements"
        write(unit, '(a)') "2"
        write(unit, '(a)') "1 9 0 101 103 107 109 111 113"
        write(unit, '(a)') "2 10 0 201 203 207 209 211 213 215 217 219"
        write(unit, '(a)') "$EndElements"
        close(unit)
    end subroutine

    subroutine remove_file(path)
        character(len=*), intent(in) :: path
        integer :: unit
        open(newunit=unit, file=path, status="old")
        close(unit, status="delete")
    end subroutine

    subroutine check(condition, message)
        logical, intent(in) :: condition
        character(len=*), intent(in) :: message
        if (.not.condition) then
            write(*, '(a)') trim(message)
            error stop 1
        end if
    end subroutine
end program
