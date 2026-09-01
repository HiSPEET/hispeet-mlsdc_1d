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

!> summary:  Cascade and FMG start procedures for SDC multigrid solver
!> author:   Erik Pfister
!> date:     2026/05/20
!===============================================================================

submodule (ML__INS__SDC__3D) MP_MG_SDC_Start
  use CF__Spacetime_Interpolation__3D
  use Constants
  use INS__Flow_Characteristics__3D

  implicit none

contains

  !-----------------------------------------------------------------------------
  !> Print velocity divergence at every temporal node during the FMG start.

  subroutine PrintStartDivergence(this, u, l, t, dt, stage)
    class(ML_INS_SDC_Method_3D), intent(in) :: this
    class(SpacetimeVariable_3D), intent(in) :: u
    integer, intent(in) :: l
    real(RNP), intent(in) :: t, dt
    character(len=*), intent(in) :: stage

    type(INS_FlowCharacteristics_3D), save :: flow_char
    real(RNP), allocatable :: t_col(:)
    integer :: i

    if (.not. this % transfer_divergence_diagnostics) return

    allocate(t_col(0:u % po_t))
    t_col = this % ml_op_u % sdc(l) % CollocationPoints(t, dt)

    do i = 0, u % po_t
      call flow_char % Evaluate( ins_op = this % ins_op(l)    &
                               , t      = t_col(i)            &
                               , u      = u % var(i,1) % val )
      if (this % ins_op(l) % mesh % part == 0) then
        !$omp master
        write(*,'(A,1X,A,1X,A,I0,1X,A,I0,1X,A,ES24.16)') &
          '#START_DIV#', trim(stage), 'level=', l, 'node=', i, &
          'div_v=', flow_char % div_v
        !$omp end master
      end if
    end do

    deallocate(t_col)

  end subroutine PrintStartDivergence

  !-----------------------------------------------------------------------------
  !> Cascade and FMG start for the MLSDC solver

  module subroutine MG_Start( this, t, dt, mu_sdc, nu_sdc &
                            , bv_x_sdc, bv_u_sdc, f_s_sdc &
                            , u0, u_sdc, n_cyc, n_coarse, n_pre )

    class(ML_INS_SDC_Method_3D), intent(in) :: this

    real(RNP), intent(in) :: t
      !< start time

    real(RNP), intent(in) :: dt
      !< full time-step size

    class(ML_SpacetimeVariable_3D), intent(inout) :: mu_sdc
      !< bulk viscosity

    class(ML_SpacetimeVariable_3D), intent(inout) :: nu_sdc
      !< shear viscosity

    class(ML_SpacetimeBoundaryVariable_3D), intent(in) :: bv_x_sdc
      !< x boundary values

    class(ML_SpacetimeBoundaryVariable_3D), intent(in) :: bv_u_sdc
      !< u boundary values

    class(ML_SpacetimeVariable_3D), intent(in) :: f_s_sdc
      !< source RHS

    class(ML_MeshVariable_3D), intent(in) :: u0
      !< initial values

    class(ML_SpacetimeVariable_3D), intent(inout) :: u_sdc
      !< solution

    integer, optional, intent(in) :: n_cyc
      !< number of V-cycles before advancing to next level [0]

    integer, optional, intent(in) :: n_coarse
      !< number of coarse sweeps

    integer, optional, intent(in) :: n_pre
      !< number of pre-smoothing sweeps

    ! internal variables ......................................................

    type(ML_SpacetimeVariable_3D), allocatable, save :: g_sdc
      !< FAS RHS

    integer :: i, l, l_top

    if (allocated(g_sdc)) then
      if (size(g_sdc % level) /= size(u_sdc % level)) then
        deallocate(g_sdc)
      end if
    end if

    if (.not. allocated(g_sdc)) then
      allocate(g_sdc)
      call g_sdc % Init( this % ml_op_u, nc = this % problem % nc )
    end if

    l_top = size(u_sdc % level)

    ! initialize FAS RHS ....................................................

    do l = 1, l_top
      do i = 0, this % ml_op_u % po_t(l)
        g_sdc % level(l) % var(i,1) % val = ZERO
      end do
    end do

    ! level 1 ...............................................................

    ! Predictor .............................................................

    call PrintStartDivergence( this, u_sdc % level(1), 1, t, dt &
                             , 'coarse_before_predictor'   )

    call this % SDC_Predictor( l        = 1                    &
                             , t        = t                    &
                             , dt       = dt                   &
                             , u0       = u0       % level(1)  &
                             , u_sdc    = u_sdc    % level(1)  )

    call PrintStartDivergence( this, u_sdc % level(1), 1, t, dt &
                             , 'coarse_after_predictor'    )

    ! Corrector .............................................................

    call this % SDC_Corrector( l        = 1                    &
                             , t        = t                    &
                             , dt       = dt                   &
                             , bv_x_sdc = bv_x_sdc % level(1) % var &
                             , bv_u_sdc = bv_u_sdc % level(1) % var &
                             , u_sdc    = u_sdc    % level(1)  &
                             , u0       = u0       % level(1)  &
                             , f_s_sdc  = f_s_sdc  % level(1)  &
                             , n_sweep  = 1                    &
                             , mu_sdc   = mu_sdc   % level(1)  &
                             , nu_sdc   = nu_sdc   % level(1)  &
                             , g_sdc    = g_sdc    % level(1)  )

    call PrintStartDivergence( this, u_sdc % level(1), 1, t, dt &
                             , 'coarse_after_corrector'    )

    if (l_top == 1) return

    ! interpolate to level 2 ................................................

    call PrintStartDivergence( this, u_sdc % level(1), 1, t, dt &
                             , 'coarse_before_cf'          )

    call CF_SpacetimeInterpolation_3D( this % ml_op_u     &
                                     , 1                  &
                                     , u_sdc % level(1)   &
                                     , u_sdc % level(2) )

    ! For node sets containing the left endpoint, m=0 is the prescribed
    ! physical initial value and must not be replaced by coarse interpolation.
    if (this % ml_op_u % sdc(2) % nodes /= 'RR') then
      u_sdc % level(2) % var(0,1) % val = u0 % level(2) % val
    end if

    call PrintStartDivergence( this, u_sdc % level(2), 2, t, dt &
                             , 'fine_after_cf'             )

    ! coarse-to-fine FMG ....................................................

    do l = 2, l_top-1

      call this % MG_V_Cycle( t        = t        &
                            , dt       = dt       &
                            , mu_sdc   = mu_sdc   &
                            , nu_sdc   = nu_sdc   &
                            , bv_x_sdc = bv_x_sdc &
                            , bv_u_sdc = bv_u_sdc &
                            , f_s_sdc  = f_s_sdc  &
                            , u0       = u0       &
                            , u_sdc    = u_sdc    &
                            , n_cyc    = n_cyc    &
                            , n_coarse = n_coarse &
                            , n_pre    = n_pre    &
                            , l_top    = l        )

      call CF_SpacetimeInterpolation_3D( this % ml_op_u     &
                                       , l                  &
                                       , u_sdc % level(l  ) &
                                       , u_sdc % level(l+1) )

      if (this % ml_op_u % sdc(l+1) % nodes /= 'RR') then
        u_sdc % level(l+1) % var(0,1) % val = u0 % level(l+1) % val
      end if

    end do

  end subroutine MG_Start

  !=============================================================================

end submodule MP_MG_SDC_Start
