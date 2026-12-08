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

!> summary:  MLSDC V-cycle for 1D conservation laws
!> author:   Erik Pfister-Hoffmann, Joerg Stiller, Matti Schulze
!> date:     2023/11/30
!===============================================================================

module CL__MLSDC__V_Cycle__1D

  use Kind_Parameters
  use CL__MLSDC__1D
  use CL__MLSDC__Variable__1D
  implicit none
  private

  type :: level_block
    real(RNP), allocatable :: u(:,:,:)
  end type level_block

  public :: CL_MLSDC_V_Cycle_1D, level_block

contains

  !-----------------------------------------------------------------------------
  !> Execution of one MLSDC V-cycle
  !> Variable names:
  !> P before a variable name indicates a projected variable
  !> R before a variable name indicates a restricted variable
  !> I before a variable name indicates an interpolated variable
  !> Index f indicates the finer grid of the iteration
  !> Index c indicates the coarser grid of the iteration

  subroutine CL_MLSDC_V_Cycle_1D(mlsdc, t, dt, n_s1, n_s2, n_coarse, n_cycle &
                                , u, u_x, post_smooth, fmgl, err_embedded    &
                                , coarse_reset                               )
    class(CL_MLSDC_1D), intent(in) :: mlsdc
    real(RNP), intent(in) :: t        !< start time
    real(RNP), intent(in) :: dt       !< thickness of time slab
    integer,   intent(in) :: n_s1     !< number of pre-smoothing sweeps
    integer,   intent(in) :: n_s2     !< number of post-smoothing sweeps
    integer,   intent(in) :: n_coarse !< number of sweeps for coarse solution
    integer,   intent(in) :: n_cycle  !< number of cycles to perform
    class(CL_MLSDC_Variable_1D), intent(inout) :: u    !< approximate solution
    class(CL_MLSDC_Variable_1D), intent(in)    :: u_x  !< exact solution
    logical,                     intent(in)    :: post_smooth
    integer, optional,           intent(in)    :: fmgl !< FMG top level
    type(level_block), allocatable, intent(out), optional :: err_embedded(:)
      !! embedded error
    logical, optional, intent(in) :: coarse_reset
      !! use projected fine solution as coarse initial iterate [.true.]

    ! internal variables .......................................................

    type(CL_MLSDC_Variable_1D), allocatable, save :: g   ! FAS RHS
    type(CL_MLSDC_Variable_1D), allocatable, save :: r   ! residual
    type(CL_MLSDC_Variable_1D), allocatable, save :: v   ! auxiliary

    logical,   allocatable, save :: mask(:)
    integer :: c, l, l_top, i, j, nc
    integer :: ne_c, ne_f
    integer :: po, ne, mt, nt
    logical :: reset_coarse

    ! initialization ...........................................................

    reset_coarse = .true.
    if (present(coarse_reset)) reset_coarse = coarse_reset

    ! identify top level
    do l_top = 1, size(mlsdc % level)
      if (mlsdc % level(l_top) % is_top) exit
    end do

    if (present(err_embedded)) then
      allocate(err_embedded(l_top))
      do l = 1, l_top
        po = ubound(u % level(l) % val, 1)
        ne = ubound(u % level(l) % val, 2)
        nc = ubound(u % level(l) % val, 3)
        allocate(err_embedded(l) % u(0:po,1:ne,1:nc), source = 0.0_RNP)
      end do
    end if

    g   = CL_MLSDC_Variable_1D(mlsdc)
    r   = CL_MLSDC_Variable_1D(mlsdc)
    v   = CL_MLSDC_Variable_1D(mlsdc)

    ! Top level if FMG start
    if (present(fmgl)) then
      l_top = fmgl
    end if

    do c = 1, n_cycle

      ! fine to coarse .........................................................

      ! set FAS RHS to zero for top level
      g % level(l_top) % val = 0.

      do l = l_top, 2, -1
        associate( r_f  => r % level(l  ) % val &
                 , Rr_f => r % level(l-1) % val &
                 , g_f  => g % level(l  ) % val &
                 , g_c  => g % level(l-1) % val &
                 , Pu_f => v % level(l-1) % val &
                 , u_f  => u % level(l  ) % val &
                 , u_c  => u % level(l-1) % val )

          ! pre-smoothing
          call mlsdc % level(l) % ApplyCorrector(dt, t, g_f, u_f, n_s1)

          ! get residual on fine grid
          ! set r_f and Rr_f to zero to avoid errors for local refinement
          r_f  = 0
          Rr_f = 0
          ! r_f = g_f - L(u_f)
          call mlsdc % level(l) % GetResidual(dt, t, g_f, u_f, r_f)
          ! restrict residual to coarse level
          call mlsdc % level(l-1) % Restrict_FC(r_f, Rr_f)

          ! Preserve inactive/frozen entries; Project_FC updates active ones only.
          Pu_f = u_c
          call mlsdc % level(l) % Project_FC(u_f, Pu_f)

          ! where regular refinement condition
          ! g_c = L(Pu_f)
          call mlsdc % level(l-1) % ApplyOperator(dt, t, Pu_f, g_c, .false.)

          ! compute FAS RHS g (= f^ for Brandt)
          ! Gl. 8.5b in Multigrid techniques (1984, Achi Brandt)
          ! g_c = F(Pu_f)) + R(g_f - F(u_f))
          g_c = g_c + Rr_f

          ! Adopt the projected fine iterate while retaining inactive entries.
          if (reset_coarse) u_c = Pu_f

        end associate
      end do

      ! coarse solution ........................................................

      associate( g_c => g % level(1) % val &
               , u_c => u % level(1) % val )

        call mlsdc % level(1) % ApplyCorrector(dt, t, g_c, u_c, n_coarse)

      end associate

      ! coarse to fine .........................................................

      do l = 2, l_top
        associate( g          => g % level(l  ) % val &
                 , v_cr       => r % level(l-1) % val &
                 , Iv_cr      => r % level(l  ) % val &
                 , Pu_f       => v % level(l-1) % val &
                 , u_f        => u % level(l  ) % val &
                 , u_c        => u % level(l-1) % val &
                 , activity   => mlsdc % level(l)   % cl_operator % activity  &
                 , refinement => mlsdc % level(l-1) % cl_operator % refinement)

          ne_c = ubound(u_c, 2)
          ne_f = ubound(u_f, 2)
          nc   = ubound(u_f, 3)
          
          ! activity mask
          allocate(mask(ne_c), source = refinement > 0)

          ! where regular refinement condition
          ! calculate correction v_cr
          do i = 1, ne_c
            if (mask(i)) then
              v_cr(:,i,:,:,:) = u_c(:,i,:,:,:) - Pu_f(:,i,:,:,:)
            else
              v_cr(:,i,:,:,:) = u_c(:,i,:,:,:)
            end if
          end do

          deallocate(mask)
          ! interpolate to finer grid
          call mlsdc % level(l-1) % Interpolate_CF( v_cr, Iv_cr &
                            , complete=.false. )

          allocate(mask(ne_f), source = activity > 0)
          ! apply the interpolated coarse-grid correction
          do i = 1, ne_f
            if (mask(i)) then
              u_f(:,i,:,:,:) = u_f(:,i,:,:,:) + Iv_cr(:,i,:,:,:)
            else
              u_f(:,i,:,:,:) = Iv_cr(:,i,:,:,:)
            end if
          end do

          ! reconstruct omitted initial nodes
          ! TODO: move into Interpolate_CF
          deallocate(mask)
          allocate(mask(ne_c), source = refinement > 0)
          do i = 1, ne_c
            if (.not. mask(i)) then
              do j = 1, nc
                select case(mlsdc % level(l-1) % iop_cf_x % mode)
                case(0)
                  u_f(:,i,j,0,1) = u_c(:,i,j,0,1)
                case(1)
                  u_f(:,i,j,0,1) = matmul( &
                      mlsdc % level(l-1) % iop_cf_x % A(:,:,1) &
                    , u_c(:,i,j,0,1))
                case(2)
                  u_f(:,2*i-1,j,0,1) = matmul( &
                      mlsdc % level(l-1) % iop_cf_x % A(:,:,1) &
                    , u_c(:,i,j,0,1))
                  u_f(:,2*i,j,0,1) = matmul( &
                      mlsdc % level(l-1) % iop_cf_x % A(:,:,2) &
                    , u_c(:,i,j,0,1))
                end select
              end do
            end if
          end do

          if (l /= l_top .or. &
              l == l_top .and. c == n_cycle .and. post_smooth) then
            ! g has to be zero on finest level
            call mlsdc % level(l) % ApplyCorrector(dt, t, g, u_f, n_s2)
          end if

          deallocate(mask)
        end associate
      end do

      if (present(err_embedded) .and. n_cycle > 1) then
        ! estimate the error from the last two cycles
        if (c == n_cycle - 1) then
          do l = 1, l_top
            mt = ubound(u % level(l) % val, 4)
            nt = ubound(u % level(l) % val, 5)
            err_embedded(l) % u = u % level(l) % val(:,:,:,mt,nt)
          end do
        elseif (c == n_cycle) then
          do l = 1, l_top
            mt = ubound(u%level(l)%val, 4)
            nt = ubound(u%level(l)%val, 5)

            err_embedded(l) % u = u % level(l) % val(:,:,:,mt,nt) &
                                - err_embedded(l) % u
          end do
        end if
      end if

    ! finalization .............................................................

    end do

    deallocate(g, r, v)

  end subroutine CL_MLSDC_V_Cycle_1D

end module CL__MLSDC__V_Cycle__1D
