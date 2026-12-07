!------------------------------------------------------------------------------!
! This file is part of HiSPEET: High-order Spectral Element Techniques         !
!                                                                              !
! Copyright (C) 2026 by the HiSPEET authors and the                            !
! Chair of Fluid Mechanics, TU Dresden, 01062 Dresden, Germany                 !
!                                                                              !
! HiSPEET is free software: you can redistribute it and/or modify              !
! it under the terms of the GNU General Public License as published by         !
! the Free Software Foundation, either version 3 of the License, or            !
! (at your option) any later version.                                          !
!                                                                              !
! HiSPEET is distributed in the hope that it will be useful,                   !
! but WITHOUT ANY WARRANTY; without even the implied warranty of               !
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.                         !
! See the GNU General Public License for more details.                         !
!                                                                              !
! You should have received a copy of the GNU General Public License            !
! along with HiSPEET. If not, see <http://www.gnu.org/licenses/>.              !
!------------------------------------------------------------------------------!

!> summary:  Fine-to-coarse restriction test MLSDC
!> author:   Erik Pfister
!> date:     2024/11/11
!===============================================================================

program Restriction_Test
  use HP__Refinement_Operator__1D

  implicit none

    integer :: pt_c, pt_f, i, j
    character(len=2) :: nodes
    type(HP_RefinementOptions_1D)  :: iop_cf
    type(HP_RefinementOperator_1D) :: iop_cf_o
    real(8), allocatable           :: C_c(:,:), C_f(:,:)
    real(8), allocatable           :: RC_f(:,:), C_cR(:,:)

    ! initialization .........................................................

    pt_c = 2 !M=3
    pt_f = 3 !M=4
    nodes = 'RR'
    if (command_argument_count() > 0) call get_command_argument(1, nodes)
    if (nodes /= 'RR' .and. nodes /= 'L' .and. nodes /= 'E') &
        error stop 'Supported nodes: RR, L, E'

    iop_cf = HP_RefinementOptions_1D( &
               nodes = nodes,        &
               po_c  = pt_c,          &
               po_f  = pt_f,          &
               mode  = 1              )

    iop_cf_o = HP_RefinementOperator_1D( iop_cf )

    ! Initialization of C matrix as a lower triangular matrix with ones
    allocate(C_c(0:pt_c, 0:pt_c))
    C_c = 0.0
    do i = 0, pt_c
        do j = 0, i
            C_c(i, j) = 1.0
        end do
    end do
    allocate(C_f(0:pt_f, 0:pt_f))
    C_f = 0.0
    do i = 0, pt_f
        do j = 0, i
            C_f(i, j) = 1.0
        end do
    end do

    ! multiplication .........................................................
    allocate(RC_f(0:pt_c, 0:pt_f))
    allocate(C_cR(0:pt_c, 0:pt_f))

!    RC_f = 0.0
!    do k = 0, pt_f
!      do j = 0, pt_c
!        do i = 0, pt_f
!          RC_f(j, k) = RC_f(j, k) + iop_cf_o % A(i, j, 1) * C_f(i, k)
!        end do
!      end do
!    end do
    RC_f = matmul(transpose(iop_cf_o % A(:,:,1)), C_f(:,:))

!    C_cR = 0.0
!    do k = 0, pt_f
!      do j = 0, pt_c
!        do i = 0, pt_c
!          C_cR(j, k) = C_cR(j, k) + C_c(j, i) * iop_cf_o % A(k, i, 1)
!       end do
!      end do
!    end do
    C_cR = matmul(C_c(:,:), transpose(iop_cf_o % A(:,:,1)))

    ! print the result matrix ................................................
    print*, 'Nodes: ', nodes
    print*, "C_l"
    do i = 0, pt_c
        print*,( C_c(i,j), j = 0, pt_c)
    end do
    
    print*, "R_l"
    do j = 0, pt_c
        print*, (iop_cf_o % A(i, j, 1), i = 0, pt_f)
    end do

    print *, "Result of C_l * R_l:"
    do i = 0, pt_c
        print *, (C_cR(i, j), j = 0, pt_f)
    end do

    print*, " ----------------------------------------------------------------- "

    print*, "R_l"
    do j = 0, pt_c
        print*, (iop_cf_o % A(i, j, 1), i = 0, pt_f)
    end do

    print*, "C_{l+1}"
    do i = 0, pt_f
        print*,( C_f(i,j), j = 0, pt_f)
    end do

    print *, "Result of R_l * C_{l+1}:"
    do i = 0, pt_c
        print *, (RC_f(i, j), j = 0, pt_f)
    end do

    print *, 'Max absolute difference:', maxval(abs(C_cR - RC_f))
    if (maxval(abs(C_cR - RC_f)) < 1.0d-12) &
        error stop 'Expected noncommuting restriction and accumulation'

end program Restriction_Test
