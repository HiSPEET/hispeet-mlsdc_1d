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

!> summary:  Module to evaluate adaptivity
!> author:   Matti Schulze, Erik Pfister-Hoffmann
!> date:     2025/01/22
!>
!> Evaluates elementwise refinement markers and handles newly spawned and
!> coarsened elements.
!>
!> Component 1 is used as the sensor variable for error estimation.
!> (Scalar CL: solution, CNS and Euler: density)
!> Spawn flags for level l+1 are stored on level l.
!===============================================================================

module CL__MLSDC__Check_Adaptivity
  use Kind_Parameters
  use Constants
  use CL__MLSDC__1D
  use CL__MLSDC__Level__1D
  use CL__MLSDC__Variable__1D
  use CL__MLSDC__V_Cycle__1D
  use CL__Time_Integrator__1D
  use CL__SDC__Method__1D
  use CL__Problem__1D
  use Error_Estimator
  use Standard_Element_Operators__1D

  implicit none
  private

  type, public :: CheckAdaptivity
  contains
    procedure :: Check_Adaptivity
  end type CheckAdaptivity

  type :: VL_inv_cache
    real(RNP), allocatable :: arr(:,:)
  end type VL_inv_cache

  type(VL_inv_cache), allocatable :: VL_inv(:,:) ! level, direction
  logical :: initialized = .false.

contains

  !-----------------------------------------------------------------------------
  !> Updates element refinement and activity markers

  subroutine Check_Adaptivity( this, mlsdc, mlsdc_opt, refine, coarsen &
                             , N, decay, dt_slab, u_h, u_x          &
                             , error_est_switch, err_embedded      &
                             , initial_selection )
    class(CheckAdaptivity),     intent(inout) :: this      !< adaptivity handler
    type(CL_MLSDC_1D),          intent(inout) :: mlsdc     !< MLSDC levels
    type(CL_MLSDC_Options_1D),  intent(inout) :: mlsdc_opt !< MLSDC options
    type(CL_MLSDC_Variable_1D), intent(inout) :: u_h       !< approximation
    type(CL_MLSDC_Variable_1D), intent(inout) :: u_x       !< exact solution

    real(RNP), intent(in) :: dt_slab          !< time slab width
    real(RNP), intent(in) :: refine           !< refinement threshold
    real(RNP), intent(in) :: coarsen          !< coarsening threshold
    integer,   intent(in) :: N                !< fitted tail modes
    integer,   intent(in) :: decay            !< 1 exponential, 2 algebraic
    integer,   intent(in) :: error_est_switch !< error indicator
      !! 1: exact error, 2: proposed estimator, 3: Henderson.

    logical, optional, intent(in) :: initial_selection !< reset markers [F]
      !! Use the refinement threshold for a fresh selection.

    type(level_block), allocatable, intent(in) :: err_embedded(:) !< cycle error
      !! Change between the last two V-cycles, by level.

    ! error estimator
    type(ErrorEstimator) :: err_est

    ! standard element operator
    type(StandardElementOperators_1D) :: seop

    real(RNP) :: err, err_2, err_2_s, err_2_t, err_2_emb
    real(RNP) :: temp_err, tref, tcoar, err_max
    integer   :: c, e, i, j, k, l
    integer   :: l_top, ne, po, pt, mt, nt, nc
    real(RNP), allocatable :: u_le_t(:,:), u_le_s(:)

    do l_top = 1, size(mlsdc % level)
      if (mlsdc % level(l_top) % is_top) exit
    end do

    ! A fresh selection uses the refinement threshold without losing activity history.
    if (present(initial_selection)) then
      if (initial_selection) then
        do l = 1, l_top - 1
          mlsdc % level(l) % cl_operator % refinement = -1
        end do
      end if
    end if

    !--------------------------------------------------------------------------
    ! initialize VL_inv for error estimator

    if (.not. initialized .and. (error_est_switch == 2 .or. &
                                 error_est_switch == 3)) then
      allocate(VL_inv(l_top-1,2)) ! (:,1) space, (:,2) time
      do l = 1, l_top - 1
        associate(nodes => mlsdc % level(l) % cl_sdc % nodes)
          po = ubound(u_h%level(l)%val, 1)
          pt = mlsdc % level(l) % p_time

          ! spatial
          allocate(VL_inv(l,1)%arr(0:po,0:po))
          seop = StandardElementOperators_1D(po, 'L')
          call seop % Get_Inverse_Legendre_VDM(VL_inv(l,1)%arr)

          ! temporal
          allocate(VL_inv(l,2)%arr(0:pt,0:pt))
          seop = StandardElementOperators_1D(pt, nodes)
          call seop % Get_Inverse_Legendre_VDM(VL_inv(l,2)%arr)
        end associate
      end do
      initialized = .true.
    end if

    !--------------------------------------------------------------------------
    ! loop over the levels

    do l = 1, l_top - 1
      associate( refinement => mlsdc   % level(l)   % cl_operator % refinement &
               , activity   => mlsdc   % level(l)   % cl_operator % activity   &
               , spawned    => mlsdc   % level(l)   % cl_operator % spawned    &
               , Me         => mlsdc   % level(l)   % cl_operator % Me         &
               , w_q        => mlsdc   % level(l)   % cl_sdc      % w          &
               , nodes      => mlsdc   % level(l)   % cl_sdc      % nodes      &
               , dx         => mlsdc   % level(l)   % cl_operator % dx         &
               , ux         => u_x     % level(l)   % val                      &
               , uh         => u_h     % level(l)   % val                      )

        po = ubound(u_h%level(l)%val, 1)
        ne = ubound(u_h%level(l)%val, 2)
        nc = ubound(u_h%level(l)%val, 3)
        mt = ubound(u_h%level(l)%val, 4)
        pt = mlsdc % level(l) % p_time
        nt = ubound(u_h%level(l)%val, 5)


        ! for now:
        ! appoint 1 sensor variable for error estimation
        !         --> for scalar problems: the solution
        !         --> for CNS: 1 component (e.g. density == 1)
        c = 1

        do i = 1, ne

          if (activity(i) < 1) cycle

          !--------------------------------------------------------------------
          ! error indicators

          ! exact error, switch 1

          if (error_est_switch == 1) then
            err_2 = 0
            do j = 0, po
              err = uh(j,i,c,mt,nt) - ux(j,i,c,mt,nt)
              err_2 = err_2 + Me(j) * err**2
            end do
            err_2 = sqrt(err_2)

          ! error estimator, switch 2

          elseif (error_est_switch == 2) then
            ! spatial
            err_2_s = 0
            call err_est % Error_Est_1D( uh(:,i,c,mt,nt), N, decay, .true. &
                                       , .false., nodes, VL_inv(l,1)%arr   )
            err_2_s = sqrt(dx/2) * err_est%err_est

            ! temporal Mavriplis truncation
            err_2_t = 0
            do j = 0, po
              if (nodes == 'RR') then
                call err_est % Error_Est_1D( uh(j,i,c,1:mt,nt), N, decay &
                                           , .false., .true., nodes      &
                                           , VL_inv(l,2)%arr             )
              else
                call err_est % Error_Est_1D( uh(j,i,c,0:pt,nt), N, decay &
                                           , .false., .true., nodes      &
                                           , VL_inv(l,2)%arr             )
              end if
              err_2_t = err_2_t + Me(j) * (err_est%err_est)**2
            end do
            err_2_t = sqrt(err_2_t)

            ! embedded error
            err_2_emb = 0
            do j = 0, po
              err_2_emb = err_2_emb + Me(j) * (err_embedded(l)%u(j,i,c))**2
            end do
            err_2_emb = sqrt(err_2_emb)

            err_2_t   = max(err_2_t, err_2_emb)

            ! total error estimate
            err_2 = err_2_s + err_2_t

          ! Henderson, switch 3

          elseif (error_est_switch == 3) then
            allocate(u_le_s(0:po), source = ZERO)
            allocate(u_le_t(0:po,0:pt), source = ZERO)
            u_le_s(:) = matmul(VL_inv(l,1)%arr, uh(:,i,c,mt,nt))
            do j = 0, po
              if (nodes == 'RR') then
                u_le_t(j,:) = matmul(VL_inv(l,2)%arr, uh(j,i,c,1:mt,nt))
              else
                u_le_t(j,:) = matmul(VL_inv(l,2)%arr, uh(j,i,c,0:pt,nt))
              end if
            end do
            err_2_s = abs(u_le_s(po))
            err_2_t = maxval(abs(u_le_t(:,pt)))
            err_2   = sqrt(err_2_s**2 + err_2_t**2)
            deallocate(u_le_s, u_le_t)
          else
            error stop 'Invalid error_est_switch'
          end if
          ! set markers

          if (err_2 >= refine) then
            if (refinement(i) < 1) then
              refinement(i)   = 1
            end if
          end if

          if (err_2 <= coarsen) then
            refinement(i) = -1
            ! propagate through higher levels
            e = 0
            do k = l + 1, l_top - 1
              if (mlsdc_opt % n_space(k) /= mlsdc_opt % n_space(k-1)) then
                e = e + 1
              end if
              do j = 0, 2**e - 1
                mlsdc % level(k) % cl_operator % refinement(2**e*i-j) = -1
              end do
            end do
          end if

        end do

      end associate

      associate( refinement => mlsdc % level(l)   % cl_operator % refinement &
               , activity   => mlsdc % level(l+1) % cl_operator % activity   &
               , spawned    => mlsdc % level(l)   % cl_operator % spawned    &
               , bc         => mlsdc % level(l)   % cl_problem  % bc         )

        ! set refinement on coarse level
        ! interior elements
        do i = 2, ne - 1
          refinement(i) = refine_value(i, i-1, i+1, refinement)
        end do

        ! boundary elements
        if (bc(1) == 'P') then
          refinement( 1) = refine_value( 1,   ne, 2, refinement)
          refinement(ne) = refine_value(ne, ne-1, 1, refinement)
        else
          ! use the boundary element itself in place of the exterior neighbor
          refinement( 1) = refine_value( 1,    1,  2, refinement)
          refinement(ne) = refine_value(ne, ne-1, ne, refinement)
        end if

        ! Mark real births before replacing the previous fine-element activity.
        do i = 1, ne
          if (mlsdc_opt % n_space(l+1) == mlsdc_opt % n_space(l)) then
            spawned(i) = merge(1, 0, refinement(i) > 0 .and. activity(i) < 1)
            activity(i) = refinement(i)
          else
            spawned(2*i  ) = merge(1, 0, refinement(i) > 0 .and. activity(2*i  ) < 1)
            spawned(2*i-1) = merge(1, 0, refinement(i) > 0 .and. activity(2*i-1) < 1)
            activity(2*i  ) = refinement(i)
            activity(2*i-1) = refinement(i)
          end if
        end do


      end associate
    end do

  end subroutine Check_Adaptivity

  pure function refine_value(i, left, right, refinement) result(val)
    integer, intent(in) :: i, left, right
    integer, intent(in) :: refinement(:)
    integer :: val
    if (refinement(i) /= 1) then
      if (refinement(left) == 1 .or. refinement(right) == 1) then
        val = 0
      else
        val = -1
      end if
    else
      val = refinement(i) ! leave unchanged if already 1
    end if
  end function refine_value

end module CL__MLSDC__Check_Adaptivity
